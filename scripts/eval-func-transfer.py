#!/usr/bin/env python3
"""Evaluate the functional annotation transfer on a proteome with known annotation.

  1. refseq-annot-table.awk on a donor's RefSeq GFF gives the known symbol and
     product for each protein.
  2. merge-func-annot.py --protein_list, with that donor as the query and the
     other donors as evidence, gives the transferred annotation.
  3. This script compares the two.

Reported:
  - Gene symbols, per gene, for genes that have a RefSeq symbol. Symbols
    assigned to genes that RefSeq leaves as 'LOC...' are counted separately,
    not as errors.
  - Product names, per protein, as exact matches and as word overlap, since
    product names with the same meaning are often worded differently.
  - Mix-ups between teleost paralogs (symbols ending in 'a'/'b'), separately.
  - Error rates by identity, coverage and miss type. These are descriptive:
    the transfer thresholds were set beforehand and are not tuned on them.
"""

# ==============================================================================
#                                   MODULES
# ==============================================================================
import argparse
import importlib.util
import os
import re
import sys
from collections import Counter, defaultdict


# ==============================================================================
#                                  CONSTANTS
# ==============================================================================
# Words that say nothing about which protein this is, so they are ignored when
# two product names are compared
STOPWORDS = {"protein", "isoform", "like", "putative", "probable", "family",
             "member", "subunit", "type", "domain", "containing", "the", "of",
             "and", "a", "b", "chain", "precursor", "partial", "uncharacterized"}

# A teleost paralog pair: the same base symbol with a trailing 'a'/'b', which is
# how ZFIN distinguishes the two copies left by the teleost duplication
PARALOG_SUFFIX = re.compile(r"^(.*?)([ab]|[ab]\d+)$")

NO_NAME = "hypothetical protein"


# ==============================================================================
#                                  FUNCTIONS
# ==============================================================================
def load_merge_module(path):
    """Import merge-func-annot.py, so the same cleaners are used on both sides.

    The truth has to go through exactly the cleaning our own names went through,
    or the comparison measures the cleaner instead of the transfer.
    """
    if not os.path.isfile(path):
        sys.exit(f"ERROR: cannot find {path} - it should sit next to this script")
    spec = importlib.util.spec_from_file_location("merge_func_annot", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_tsv(path, required=()):
    """Read a TSV with a header line into a list of dicts."""
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        missing = [c for c in required if c not in header]
        if missing:
            sys.exit(f"ERROR: {path} has no column(s) {','.join(missing)}. "
                     f"Found: {','.join(header)}")
        for line in fh:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            fields += [""] * (len(header) - len(fields))
            rows.append(dict(zip(header, fields)))
    if not rows:
        sys.exit(f"ERROR: no data rows in {path}")
    return rows


def words(name):
    """The informative words of a product name, lowercased."""
    tokens = re.split(r"[^A-Za-z0-9]+", name.lower())
    return {t for t in tokens if t and t not in STOPWORDS and len(t) > 1}


def jaccard(a, b):
    if not a or not b:
        return 0.0
    return len(a & b) / len(a | b)


def bin_floor(value):
    """The 10-point bin a percentage falls in, with 100 in the top bin.

    int(value // 10) * 10 puts an exact 100.0 in a bin of its own, which then
    prints as '100-110%' and reads as a data error rather than as the handful of
    identical hits it is.
    """
    return min(int(value // 10) * 10, 90)


def donor_labels(tx_rows):
    """Donor labels in the transfer table, taken from its '<label>_tier' columns."""
    return sorted(c[:-len("_tier")] for c in tx_rows[0] if c.endswith("_tier"))


def hit_behind_symbol(genes, tx_rows):
    """The donor hit each gene's symbol actually came from.

    merge-func-annot.py lets the best-supported transcript speak for the gene,
    choosing on (symbol_rank, -symbol_score): the donor first, then that donor's
    bitscore. Neither column is written out, but the gene's own symbol_source
    pins the rank, so the transcript with the highest bitscore for that donor is
    the one whose hit became the symbol. Any other transcript of the gene - the
    last one in file order, say - bins the gene on an alignment that had nothing
    to do with the call.
    """
    best = {}
    for row in tx_rows:
        gene = row["gene"]
        source = genes.get(gene, {}).get("symbol_source", "")
        if not source or ":" not in source or row.get("symbol_source") != source:
            continue
        label = source.split(":")[0]
        hit = read_hit(row, label)
        if hit["pident"] is None:
            continue
        if gene not in best or hit["bitscore"] > best[gene]["bitscore"]:
            best[gene] = hit
    return best


def read_hit(row, label):
    """One donor's alignment numbers off a transcript row."""
    def number(field):
        try:
            return float(row.get(f"{label}_{field}") or "")
        except ValueError:
            return None
    return {"donor": label, "tier": row.get(f"{label}_tier", ""),
            "bitscore": number("bitscore") or 0.0, "pident": number("pident"),
            "qcov": number("qcov"), "scov": number("scov"),
            "symbol": row.get(f"{label}_symbol", "")}


def coverage_of(hit):
    """The coverage the >= 70%-of-both rule actually turns on: the smaller side."""
    both = [hit["qcov"], hit["scov"]]
    return min(both) if all(v is not None for v in both) else None


def paralog_suffix(symbol):
    """The trailing copy marker of a symbol, or '-' when it has none."""
    match = PARALOG_SUFFIX.match(symbol)
    return match.group(2) if match else "-"


def paralog_base(symbol):
    match = PARALOG_SUFFIX.match(symbol)
    return match.group(1) if match else symbol


def same_paralog_family(one, two):
    """True when two symbols are the a/b copies of the same gene."""
    if one == two:
        return False
    bases = [paralog_base(one), paralog_base(two)]
    return bases[0] == bases[1] and bases[0] != ""


def score_symbols(truth_gene, genes, tx_rows, merge, args):
    """Compare our gene symbols with the donor's own, per gene."""
    stats = Counter()
    rows = []
    hits = hit_behind_symbol(genes, tx_rows)
    by_pident = defaultdict(Counter)
    by_cov = defaultdict(Counter)
    suffixes = Counter()
    for gene, rec in genes.items():
        truth = truth_gene.get(gene)
        if truth is None:
            stats["gene_not_in_truth"] += 1
            continue
        ours = rec["symbol"]
        theirs = truth["symbol"] if truth["symbol_type"] == "named" else ""
        # RefSeq's own placeholders ('zgc:123', 'si:dkey-1a2') are names in the
        # file but not names in the sense we are transferring
        if theirs and merge.is_placeholder_symbol(theirs):
            theirs = ""
            stats["truth_symbol_is_placeholder"] += 1

        if theirs:
            stats["truth_named"] += 1
        else:
            stats["truth_unnamed"] += 1
        if ours:
            stats["we_assigned"] += 1

        if ours and theirs:
            if ours.lower() == theirs.lower():
                verdict = "match" if ours == theirs else "match_case_only"
            elif same_paralog_family(ours.lower(), theirs.lower()):
                verdict = "paralog_variant"
            else:
                verdict = "mismatch"
        elif ours and not theirs:
            verdict = "named_where_truth_unnamed"
            # What the donor puts there instead decides how to read this: an
            # unnamed RefSeq locus is a gene nobody has named, a clone-derived
            # 'zgc:' symbol is a name RefSeq has and we chose not to transfer
            stats["unnamed_truth_is_loc" if truth["symbol_type"] != "named"
                  else "unnamed_truth_is_clone_placeholder"] += 1
        elif theirs and not ours:
            verdict = "missed"
        else:
            verdict = "both_unnamed"
        stats[verdict] += 1

        if verdict in ("match", "match_case_only", "paralog_variant", "mismatch"):
            stats["scoreable"] += 1
            hit = hits.get(gene)
            if hit is not None:
                by_pident[bin_floor(hit["pident"])][verdict] += 1
                by_pident[bin_floor(hit["pident"])]["n"] += 1
                cov = coverage_of(hit)
                if cov is not None:
                    by_cov[bin_floor(cov)][verdict] += 1
                    by_cov[bin_floor(cov)]["n"] += 1
        if verdict == "paralog_variant":
            # Which suffixes were swapped, since 'a' vs 'b' is the duplication
            # this category is about and 'a4' vs 'a5' is two family members
            suffixes[tuple(paralog_suffix(x.lower()) for x in (ours, theirs))] += 1
        if verdict in ("mismatch", "paralog_variant", "named_where_truth_unnamed"):
            rows.append((gene, ours, truth["symbol"], truth["symbol_type"],
                         verdict, rec.get("symbol_source", "")))
    return stats, rows, by_pident, by_cov, suffixes


def diagnose_misses(truth_gene, genes, tx_rows, merge, donors, args):
    """For every nameable gene we left unnamed, what stopped the symbol.

    Recall is the other half of the measurement and the half a precision number
    cannot see: a rule that names nothing is perfectly precise. For each miss
    this finds the best symbol-bearing donor hit the gene had, records which of
    the § 3 conditions it failed, and - because the truth table is right here -
    whether the symbol it was carrying would have been the right one.

    This is a description of what the floors cost, not a search for better ones.
    A floor moved to wherever this table says the errors start is a floor fitted
    to this table.
    """
    by_gene = defaultdict(list)
    for row in tx_rows:
        by_gene[row["gene"]].append(row)

    stats = Counter()
    reasons = defaultdict(Counter)
    for gene, rec in genes.items():
        truth = truth_gene.get(gene)
        if truth is None or truth["symbol_type"] != "named":
            continue
        theirs = truth["symbol"]
        if not theirs or merge.is_placeholder_symbol(theirs) or rec["symbol"]:
            continue
        stats["missed"] += 1
        if rec.get("symbol_status") == "dropped_collision":
            stats["dropped_collision"] += 1
            continue
        # The best hit that was carrying a transferable symbol at all
        candidates = []
        for row in by_gene.get(gene, []):
            for label in donors:
                hit = read_hit(row, label)
                if hit["pident"] is None:
                    continue
                if not hit["symbol"]:
                    continue
                if merge.is_placeholder_symbol(hit["symbol"]):
                    continue
                candidates.append(hit)
        if not candidates:
            any_hit = any(read_hit(row, label)["pident"] is not None
                          for row in by_gene.get(gene, []) for label in donors)
            stats["no_transferable_symbol" if any_hit else "no_hit_at_all"] += 1
            continue
        best = max(candidates, key=lambda h: h["bitscore"])
        failed = []
        if best["tier"] != "RBH":
            failed.append("not reciprocal")
        if best["pident"] < args.min_pident:
            failed.append(f"identity < {args.min_pident:g}%")
        cov = coverage_of(best)
        if cov is not None and cov < args.min_cov:
            failed.append(f"coverage < {args.min_cov:g}%")
        label = " + ".join(failed) if failed else "no floor explains it"
        ours = best["symbol"].lower()
        if ours == theirs.lower():
            verdict = "right"
        elif same_paralog_family(ours, theirs.lower()):
            verdict = "paralog"
        else:
            verdict = "wrong"
        reasons[label][verdict] += 1
        reasons[label]["n"] += 1
    return stats, reasons


def score_products(truth_prot, tx_rows, merge, args):
    """Compare our product names with the donor's own, per protein."""
    stats = Counter()
    bins = Counter()
    tiers = Counter()
    tail_tiers = Counter()
    rows = []
    for row in tx_rows:
        protein = row["transcript"]
        truth = truth_prot.get(protein)
        if truth is None:
            stats["protein_not_in_truth"] += 1
            continue
        ours = row["product"]
        theirs = merge.clean_product(truth["product"]) or ""
        we_named = bool(ours) and ours != NO_NAME
        they_named = bool(theirs)
        # 95% named says nothing on its own: a reciprocal hit to a curated donor
        # and an InterPro domain name are both 'named' and are not equal evidence
        tiers[(row.get("product_source") or "none").split(":")[0]] += 1
        if we_named:
            stats["we_named"] += 1
        if they_named:
            stats["truth_named"] += 1

        if not they_named:
            stats["named_where_truth_unnamed" if we_named
                  else "both_unnamed"] += 1
            continue
        if not we_named:
            stats["missed"] += 1
            continue

        if ours.lower() == theirs.lower():
            stats["exact"] += 1
            bins["1.0 (exact)"] += 1
            continue
        overlap = jaccard(words(ours), words(theirs))
        if overlap >= 0.8:
            bins["0.8-1.0"] += 1
            stats["close"] += 1
        elif overlap >= 0.5:
            bins["0.5-0.8"] += 1
            stats["similar"] += 1
        elif overlap > 0:
            bins["0.0-0.5"] += 1
            stats["related"] += 1
        else:
            bins["0.0 (no shared word)"] += 1
            stats["different"] += 1
            tail_tiers[(row.get("product_source") or "none").split(":")[0]] += 1
            rows.append((protein, ours, theirs, row.get("product_source", "")))
    return stats, bins, tiers, tail_tiers, rows


def pct(part, whole):
    return 100.0 * part / whole if whole else 0.0


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--truth", required=True, metavar="FILE",
                        help="Donor annotation table from refseq-annot-table.awk")
    parser.add_argument("--tx", required=True, metavar="FILE",
                        help="Per-transcript table from merge-func-annot.py")
    parser.add_argument("--genes", required=True, metavar="FILE",
                        help="Per-gene table from merge-func-annot.py")
    parser.add_argument("--merge_script", metavar="FILE",
                        default=os.path.join(os.path.dirname(
                            os.path.abspath(__file__)), "merge-func-annot.py"),
                        help="Path to merge-func-annot.py, whose cleaners are "
                             "reused here [default: next to this script]")
    parser.add_argument("--min_pident", type=float, default=50.0, metavar="FLOAT",
                        help="Identity floor the merge used for a symbol, for the "
                             "breakdown of what the floors cost [default: 50]")
    parser.add_argument("--min_cov", type=float, default=70.0, metavar="FLOAT",
                        help="Coverage floor (of both proteins) the merge used for "
                             "a symbol [default: 70]")
    parser.add_argument("--symbol_donors", metavar="STR",
                        help="Comma-separated donors allowed to name a gene "
                             "[default: those seen in symbol_source]")
    parser.add_argument("--out_symbol_tsv", metavar="FILE",
                        help="Write every disagreeing symbol to this file")
    parser.add_argument("--out_product_tsv", metavar="FILE",
                        help="Write every product with no word in common to this file")
    parser.add_argument("--out_report", metavar="FILE", help="Text report")
    args = parser.parse_args()

    merge = load_merge_module(args.merge_script)

    # ---- the truth, per protein and per gene
    truth_rows = read_tsv(args.truth, required=("protein_id", "geneid", "symbol",
                                                "symbol_type", "product"))
    truth_prot = {r["protein_id"]: r for r in truth_rows}
    truth_gene = {}
    for row in truth_rows:
        truth_gene.setdefault(row["geneid"], row)

    # ---- our transfer
    tx_rows = read_tsv(args.tx, required=("transcript", "gene", "product",
                                          "product_source", "symbol_source"))
    gene_rows = read_tsv(args.genes, required=("gene", "symbol", "symbol_source",
                                              "symbol_status"))
    genes = {r["gene"]: r for r in gene_rows}

    shared = len(set(genes) & set(truth_gene))
    if shared == 0:
        sys.exit("ERROR: no gene ID is shared between the truth table and the "
                 "transfer. The protein list given to merge-func-annot.py must "
                 "use the donor's own gene IDs in its second column.")

    if args.symbol_donors:
        donors = [d for d in args.symbol_donors.split(",") if d]
    else:
        donors = sorted({r["symbol_source"].split(":")[0] for r in gene_rows
                         if ":" in r["symbol_source"]})
    unknown = [d for d in donors if d not in donor_labels(tx_rows)]
    if unknown:
        sys.exit(f"ERROR: no columns for donor(s) {','.join(unknown)} in {args.tx}")

    sym_stats, sym_rows, by_pident, by_cov, suffixes = score_symbols(
        truth_gene, genes, tx_rows, merge, args)
    miss_stats, miss_reasons = diagnose_misses(truth_gene, genes, tx_rows, merge,
                                               donors, args)
    prod_stats, prod_bins, prod_tiers, prod_tail_tiers, prod_rows = score_products(
        truth_prot, tx_rows, merge, args)

    # ---- report
    lines = []
    add = lines.append
    add("FUNCTIONAL-TRANSFER EVALUATION")
    add("=" * 78)
    add(f"Truth table:      {args.truth}")
    add(f"Transfer:         {args.tx}")
    add(f"Genes in both:    {shared}")
    add("")

    add("GENE SYMBOLS (per gene)")
    add("-" * 78)
    named = sym_stats["truth_named"]
    assigned = sym_stats["we_assigned"]
    correct = sym_stats["match"] + sym_stats["match_case_only"]
    add(f"Genes the donor itself names:            {named:>8}")
    add(f"  ... of those, we assigned a symbol:    "
        f"{named - sym_stats['missed']:>8} "
        f"({pct(named - sym_stats['missed'], named):.1f}% recall of nameable genes)")
    scoreable = sym_stats["scoreable"]
    unconfirmable = sym_stats["named_where_truth_unnamed"]
    add(f"Genes we assigned a symbol to:           {assigned:>8}")
    add(f"  ... on a gene the donor names, so scoreable: {scoreable:>3}")
    add(f"    exactly right:                       {sym_stats['match']:>8} "
        f"({pct(sym_stats['match'], scoreable):.1f}% of the scoreable)")
    add(f"    right but different case:            {sym_stats['match_case_only']:>8}")
    add(f"    the other copy of a duplicated gene: {sym_stats['paralog_variant']:>8}")
    add(f"    wrong:                               {sym_stats['mismatch']:>8} "
        f"({pct(sym_stats['mismatch'], scoreable):.1f}% of the scoreable)")
    add(f"  ... on a gene the donor leaves unnamed: {unconfirmable:>7}")
    add(f"    the donor's own symbol is an unnamed locus (LOC): "
        f"{sym_stats['unnamed_truth_is_loc']:>5}")
    add(f"    the donor has a clone-derived placeholder (zgc:, si:, wu:): "
        f"{sym_stats['unnamed_truth_is_clone_placeholder']:>4}")
    add(f"Genes the donor does not name either:    {sym_stats['truth_unnamed']:>8}")
    add(f"  of which the donor's 'symbol' is a placeholder "
        f"(zgc:, si:dkey-, LOC): {sym_stats['truth_symbol_is_placeholder']}")
    add(f"Genes in the transfer but not in the truth table: "
        f"{sym_stats['gene_not_in_truth']}")
    add("")
    add(f"Precision is over the {scoreable} scoreable genes. The other {unconfirmable} are")
    add("names on genes the donor never named, which this table can neither confirm")
    add("nor refute - they are not errors and are not divided in below.")
    strict = pct(correct, scoreable)
    lenient = pct(correct + sym_stats["paralog_variant"], scoreable)
    add(f"  strict precision (a paralog counts as wrong): {strict:>6.1f}%")
    add(f"  ... counting the a/b copy as right:           {lenient:>6.1f}%")
    add(f"  share of everything we asserted that the donor confirms: "
        f"{pct(correct, assigned):.1f}%")
    add("")
    if suffixes:
        clean = sum(v for k, v in suffixes.items() if set(k) == {"a", "b"})
        add(f"Of the {sym_stats['paralog_variant']} a/b calls, {clean} swap a bare "
            f"'a' for a bare 'b'. The rest pair a")
        add("suffixed symbol with an unsuffixed one, or two numbered copies "
            "('slc47a4' vs")
        add("'slc47a5'), where 'the other copy' is a judgement rather than a fact:")
        for key, count in suffixes.most_common():
            if set(key) == {"a", "b"}:
                continue
            add(f"  {key[0] + ' / ' + key[1]:<14} {count:>6}")
        add("")

    def accuracy_table(header, table, what):
        add(header)
        add("-" * 78)
        add("A description of the error rate, not a threshold search.")
        add(f"  {what:<12} {'n':>7} {'right':>8} {'paralog':>8} {'wrong':>8}")
        for lower in sorted(table):
            rec = table[lower]
            right = rec["match"] + rec["match_case_only"]
            add(f"  {str(lower) + '-' + str(lower + 10) + '%':<12} {rec['n']:>7} "
                f"{pct(right, rec['n']):>7.1f}% {pct(rec['paralog_variant'], rec['n']):>7.1f}% "
                f"{pct(rec['mismatch'], rec['n']):>7.1f}%")
        add("")

    if by_pident:
        accuracy_table("SYMBOL ACCURACY BY IDENTITY OF THE HIT IT CAME FROM",
                       by_pident, "identity")
    if by_cov:
        accuracy_table("SYMBOL ACCURACY BY COVERAGE OF THE HIT IT CAME FROM",
                       by_cov, "coverage")
        add(f"Coverage here is the smaller of the two proteins' coverage, since "
            f"the rule is")
        add(f">= {args.min_cov:g}% of both. Every symbol that was asserted "
            f"therefore clears that floor;")
        add("what the floor excluded is in the next section, not this one.")
        add("")

    if miss_stats["missed"]:
        add("WHY THE NAMEABLE GENES WE LEFT UNNAMED WERE LEFT UNNAMED")
        add("-" * 78)
        add(f"Recall is the half a precision number cannot see. Of the "
            f"{miss_stats['missed']} genes the")
        add("donor names and we did not, with the symbol the blocked hit was "
            "carrying scored")
        add("against the donor's, so the cost of each condition is visible "
            "rather than assumed:")
        add(f"  {'blocked by':<46} {'n':>6} {'right':>7} {'paralog':>8} {'wrong':>7}")
        for label in sorted(miss_reasons, key=lambda k: -miss_reasons[k]["n"]):
            rec = miss_reasons[label]
            add(f"  {label:<46} {rec['n']:>6} {pct(rec['right'], rec['n']):>6.0f}% "
                f"{pct(rec['paralog'], rec['n']):>7.0f}% {pct(rec['wrong'], rec['n']):>6.0f}%")
        for key, label in (("no_hit_at_all", "no hit to any symbol donor"),
                           ("no_transferable_symbol",
                            "a hit, but the donor protein has no usable symbol"),
                           ("dropped_collision",
                            "a symbol, dropped because another gene claimed it")):
            if miss_stats[key]:
                add(f"  {label:<46} {miss_stats[key]:>6}")
        add("")
        add(f"Floors as given: identity >= {args.min_pident:g}%, coverage >= "
            f"{args.min_cov:g}% of both, reciprocal.")
        add("Read this as what the rules cost, not as where to put them: a floor "
            "moved to")
        add("wherever this table says the errors begin is a floor fitted to this "
            "table.")
        add("")

    add("PRODUCT NAMES (per protein)")
    add("-" * 78)
    truth_named = prod_stats["truth_named"]
    scored = sum(prod_bins.values())
    missed_label = "  ... we left as " + repr(NO_NAME) + ":"
    add(f"{'Proteins the donor itself names:':<42}{truth_named:>8}")
    add(f"{'  ... we named too:':<42}{scored:>8} ({pct(scored, truth_named):.1f}%)")
    add(f"{missed_label:<42}{prod_stats['missed']:>8} "
        f"({pct(prod_stats['missed'], truth_named):.1f}%)")
    add(f"{'Proteins we named where the donor did not:':<42}{prod_stats['named_where_truth_unnamed']:>8}")
    add(f"{'Proteins neither of us names:':<42}{prod_stats['both_unnamed']:>8}")
    add("")
    add("Word overlap with the donor's name, over the proteins both name:")
    for label in ("1.0 (exact)", "0.8-1.0", "0.5-0.8", "0.0-0.5",
                  "0.0 (no shared word)"):
        count = prod_bins.get(label, 0)
        add(f"  {label:<24} {count:>8} ({pct(count, scored):.1f}%)")
    add("")
    add("Where our product names came from, over all proteins - 'we named it' "
        "covers a")
    add("reciprocal hit to a curated donor and a bare domain name alike, and "
        "those are")
    add("not the same claim:")
    total_tx = sum(prod_tiers.values())
    for label, count in prod_tiers.most_common():
        add(f"  {label:<24} {count:>8} ({pct(count, total_tx):.1f}%)")
    add("")
    tail = prod_bins.get("0.0 (no shared word)", 0)
    if tail:
        add(f"Names with no word in common are the ones worth reading. Where "
            f"those {tail} came")
        add("from, since a domain-based fallback name is expected to land there "
            "and a wrong")
        add("transfer also does:")
        for label, count in prod_tail_tiers.most_common():
            add(f"  {label:<24} {count:>8} ({pct(count, tail):.1f}% of the tail, "
                f"{pct(count, prod_tiers.get(label, 0)):.1f}% of that tier)")
        add("")

    text = "\n".join(lines)
    print(text)
    if args.out_report:
        with open(args.out_report, "w") as out:
            out.write(text + "\n")
        print(f"(this report is also in {args.out_report})")

    if args.out_symbol_tsv:
        with open(args.out_symbol_tsv, "w") as out:
            out.write("gene\tour_symbol\ttruth_symbol\ttruth_symbol_type\t"
                      "verdict\tsymbol_source\n")
            for row in sorted(sym_rows):
                out.write("\t".join(row) + "\n")
        print(f"Wrote {len(sym_rows)} disagreeing symbols to {args.out_symbol_tsv}")
    if args.out_product_tsv:
        with open(args.out_product_tsv, "w") as out:
            out.write("protein\tour_product\ttruth_product\tproduct_source\n")
            for row in sorted(prod_rows):
                out.write("\t".join(row) + "\n")
        print(f"Wrote {len(prod_rows)} products with no shared word to "
              f"{args.out_product_tsv}")


if __name__ == "__main__":
    main()
