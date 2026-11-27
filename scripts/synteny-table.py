#!/usr/bin/env python3
"""Compare the contigs of our assembly with the chromosomes of a related genome.

Counts gene anchors (reciprocal best hits) for each combination of our contig
and reference chromosome, using the gene positions in both GFF3 files. Only the
'RBH' tier is used, since one-way best hits often pick the wrong copy of a
duplicated gene.

In the output:
  - The share of a contig's anchors on its top chromosome. Near 100% means the
    contig matches a single chromosome; lower values indicate a fusion, a
    misassembly or a rearrangement.
  - Whether the mapping is one-to-one. A chromosome matched by two contigs is
    split in our assembly; a contig matching two chromosomes joins them.

A one-to-one match does not show that a contig is a complete chromosome.
"""

# ==============================================================================
#                                   MODULES
# ==============================================================================
import argparse
import re
import sys
from collections import Counter, defaultdict


# ==============================================================================
#                                   FUNCTIONS
# ==============================================================================
def tx_to_seq(gff):
    """Map each mRNA ID in our GFF3 to the sequence it sits on."""
    out = {}
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9 or f[2] != "mRNA":
                continue
            m = re.search(r"ID=([^;\s]+)", f[8])
            if m:
                out[m.group(1)] = f[0]
    return out


def prot_to_seq(gff):
    """Map each protein_id in the reference GFF3 to its sequence."""
    out = {}
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            m = re.search(r"protein_id=([^;\s]+)", f[8])
            if m:
                out.setdefault(m.group(1), f[0])
    return out


def seq_labels(fasta):
    """Map reference accessions to 'chrN' where the FASTA header names one."""
    out = {}
    if not fasta:
        return out
    with open(fasta) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            acc = line[1:].split()[0]
            m = re.search(r"chromosome (\S+?)[,\s]", line)
            out[acc] = "chr" + m.group(1) if m else acc
    return out


def seq_lengths(fai):
    """Map our sequence names to their lengths, from a .fai."""
    out = {}
    if not fai:
        return out
    with open(fai) as fh:
        for line in fh:
            f = line.split("\t")
            out[f[0]] = int(f[1])
    return out


def read_anchors(rbh, tx2seq, prot2seq, labels, tier):
    """Count anchors per (our sequence, their sequence) cell."""
    pairs = Counter()
    n_total = n_tier = n_placed = 0
    with open(rbh) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            i_q, i_s, i_t = header.index("query"), header.index("subject"), header.index("tier")
        except ValueError:
            sys.exit(f"ERROR: {rbh} has no query/subject/tier columns")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            n_total += 1
            if f[i_t] != tier:
                continue
            n_tier += 1
            ours, theirs = tx2seq.get(f[i_q]), prot2seq.get(f[i_s])
            if ours and theirs:
                n_placed += 1
                pairs[(ours, labels.get(theirs, theirs))] += 1
    return pairs, n_total, n_tier, n_placed


# ==============================================================================
#                                    MAIN
# ==============================================================================
def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--rbh", required=True, metavar="FILE",
                        help="RBH table from scripts/rbh.sh")
    parser.add_argument("--gff", required=True, metavar="FILE",
                        help="Our GFF3, for mRNA ID -> contig")
    parser.add_argument("--ref_gff", required=True, metavar="FILE",
                        help="Reference GFF3, for protein_id -> chromosome")
    parser.add_argument("--ref_fasta", metavar="FILE",
                        help="Reference FASTA, to label accessions as 'chrN'")
    parser.add_argument("--fai", metavar="FILE",
                        help="Our .fai, to report contig lengths and sort by them")
    parser.add_argument("--tier", default="RBH", metavar="STR",
                        help="RBH tier to use as an anchor [default: RBH]")
    parser.add_argument("--min_anchors", type=int, default=10, metavar="INT",
                        help="Only tabulate contigs with at least this many anchors [default: 10]")
    parser.add_argument("-o", "--out_tsv", metavar="FILE",
                        help="Write the full contig x chromosome table here")
    args = parser.parse_args()

    tx2seq = tx_to_seq(args.gff)
    prot2seq = prot_to_seq(args.ref_gff)
    labels = seq_labels(args.ref_fasta)
    lengths = seq_lengths(args.fai)

    pairs, n_total, n_tier, n_placed = read_anchors(
        args.rbh, tx2seq, prot2seq, labels, args.tier
    )
    if not pairs:
        sys.exit("ERROR: no anchors could be placed on both genomes")

    print(f"Our transcripts with a sequence:   {len(tx2seq):>8,}")
    print(f"Reference proteins with a sequence:{len(prot2seq):>8,}")
    print(f"Rows in the RBH table:             {n_total:>8,}")
    print(f"  of tier '{args.tier}':           {n_tier:>8,}")
    print(f"  placed on both genomes:          {n_placed:>8,}")

    by_ours = defaultdict(Counter)
    for (ours, theirs), n in pairs.items():
        by_ours[ours][theirs] = n

    if args.out_tsv:
        with open(args.out_tsv, "w") as fh:
            fh.write("contig\tcontig_len\tref_seq\tanchors\tpct_of_contig\n")
            for ours in sorted(by_ours, key=lambda c: -lengths.get(c, 0)):
                tot = sum(by_ours[ours].values())
                for theirs, n in by_ours[ours].most_common():
                    fh.write(f"{ours}\t{lengths.get(ours, 'NA')}\t{theirs}\t{n}\t{100 * n / tot:.2f}\n")
        print(f"\nWrote the full table to {args.out_tsv}")

    kept = {c: v for c, v in by_ours.items() if sum(v.values()) >= args.min_anchors}
    order = sorted(kept, key=lambda c: -lengths.get(c, sum(kept[c].values())))

    print(f"\nContigs with >= {args.min_anchors} anchors: {len(kept)} "
          f"(of {len(by_ours)} with any)\n")
    print(f"{'contig':<18}{'Mb':>7}{'anchors':>9}{'best ref seq':>14}{'share':>8}   runner-up")
    for ours in order:
        cnt = kept[ours]
        tot = sum(cnt.values())
        top = cnt.most_common(2)
        mb = f"{lengths[ours] / 1e6:.2f}" if ours in lengths else "NA"
        runner = f"{top[1][0]} {top[1][1]}" if len(top) > 1 else "-"
        print(f"{ours:<18}{mb:>7}{tot:>9}{top[0][0]:>14}"
              f"{100 * top[0][1] / tot:>7.1f}%   {runner}")

    # Is the mapping one-to-one? Anything else is a fusion, fission or split.
    claims = defaultdict(list)
    for ours in kept:
        claims[kept[ours].most_common(1)[0][0]].append(ours)
    shared = {ref: cs for ref, cs in claims.items() if len(cs) > 1}
    print(f"\nReference sequences claimed by exactly one contig: "
          f"{len(claims) - len(shared)} of {len(claims)}")
    for ref, cs in sorted(shared.items()):
        print(f"  {ref} is the best match for {len(cs)} contigs: {', '.join(cs)}")
    smeared = [c for c in kept
               if kept[c].most_common(1)[0][1] / sum(kept[c].values()) < 0.90]
    print(f"Contigs whose best reference sequence holds < 90% of their anchors: "
          f"{len(smeared)}")
    for c in smeared:
        print(f"  {c}: {dict(kept[c].most_common(3))}")


if __name__ == "__main__":
    main()
