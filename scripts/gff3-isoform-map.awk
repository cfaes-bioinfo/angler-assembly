# Build an OMArk --isoform_file from a GFF3: one line per gene, with the IDs of
# its proteins separated by ';', in the order the genes first appear.
#
# The GFF3 has to be passed TWICE: pass 1 maps transcript IDs to gene IDs,
# pass 2 reads the CDS lines.
#
# The protein ID is the CDS 'protein_id' attribute if the file has those (NCBI
# style), and otherwise the transcript ID, as in gffread protein FASTA headers.
# In files with protein_id, CDSs without one are skipped (e.g. RefSeq
# V_gene_segment loci, which have no protein in the FASTA). Only transcripts
# with a CDS are listed.
#
# Usage: awk -f gff3-isoform-map.awk in.gff3 in.gff3 > isoforms.txt

function attr(s, key,   re, v) {
    re = "(^|;)" key "=[^;]*"
    if (match(s, re)) {
        v = substr(s, RSTART, RLENGTH)
        sub("(^|;)" key "=", "", v)
        return v
    }
    return ""
}

BEGIN { FS = "\t" }

/^#/ { next }
NF < 9 { next }
{ gsub(/\r$/, "", $9) }

# Pass 1: transcript ID -> gene ID, and whether the file uses protein_id at all
FNR == NR {
    if ($3 == "mRNA" || $3 == "transcript") {
        id = attr($9, "ID")
        par = attr($9, "Parent")
        sub(/,.*/, "", par)
        if (id != "" && par != "") tx2gene[id] = par
    } else if ($3 == "CDS" && attr($9, "protein_id") != "") {
        uses_protein_id = 1
    }
    next
}

# Pass 2: one entry per (gene, protein), first-seen order kept
$3 == "CDS" {
    tx = attr($9, "Parent")
    sub(/,.*/, "", tx)
    if (tx == "") next
    prot = attr($9, "protein_id")
    if (prot == "") {
        if (uses_protein_id) next
        prot = tx
    }
    gene = (tx in tx2gene) ? tx2gene[tx] : tx

    if ((gene SUBSEP prot) in seen) next
    seen[gene SUBSEP prot] = 1
    if (gene in prots) {
        prots[gene] = prots[gene] ";" prot
    } else {
        order[++n_genes] = gene
        prots[gene] = prot
    }
}

END {
    for (i = 1; i <= n_genes; i++) print prots[order[i]]
}
