# Runner document for the bacterial symbiont genomes

The HiFi data include the luminous bacterial symbionts of the esca.
Their contigs were removed from the fish assembly (`run/run_assembly.md`, Part C),
and are identified and annotated here.

## Variables

```bash
asm_init=results/hifiasm/angler.bp.p_ctg.fasta                 # Initial assembly, incl. bacterial contigs
fcs_report=results/fcs-gx/angler.bp.p_ctg.fcs_gx_report.txt    # FCS-GX calls (run/run_assembly.md Part C step 3)
coverage=results/minimap/angler.bp.p_ctg.coverage.tsv           # Per-contig HiFi depth (run/run_assembly.md Part C step 2)
bakta_db=/fs/ess/PAS0471/refdata/bakta                          # Bakta DB (full, v6.0)
outdir=results/symbionts
candidates="$outdir"/candidate-contigs.fasta                    # Query contigs for steps 3-4
refs="$outdir"/refs                                             # Reference genomes
groups=config/symbiont-groups.tsv                               # Contig -> group, decided in step 4
```

## 1. Bacterial contigs in the assembly

Three screens in `run/run_assembly.md` found bacterial sequence:

- **Reads (Kraken2, Part A step 4):** reads classified as both
  *Ca.* Enterovibrio escicola and *Ca.* E. altilux (1,628 vs 432 reads).

- **Assembly (Kraken2, confidence 0, `results/kraken-asm/`):** 11 contigs
  (3.32 Mb, 38.3–42.9% GC) have bacterial k-mers. Every nuclear contig has none.

- **Assembly (FCS-GX, Part C step 3):** the same 11 contigs, excluded from the
  fish assembly.

```bash
# FCS-GX calls for the prokaryotic contigs: contig, length, coverage %, taxon
awk -F'\t' -v OFS='\t' '$6 ~ /^prok:/ {print $1, $4, $7, $8}' "$fcs_report"

# Kraken2 calls for the same contigs (NCBI taxids: 1927127 = Ca. E. escicola,
# 1927128 = Ca. E. altilux, 190895 = Vibrio rotiferianus)
awk -F'\t' '$6 ~ /^prok:/ {print $1}' "$fcs_report" |
    awk -F'\t' 'NR == FNR {keep[$1] = 1; next} $2 in keep {print $2, $3}' \
        - results/kraken-asm/angler.main.txt
```

- FCS-GX: 5 contigs (3.03 Mb, incl. `ptg000026c`, 2.43 Mb circular) *Ca.* E. escicola,
  5 contigs (0.24 Mb) *Ca.* E. altilux, and 1 contig (48 kb) *Photobacterium kishitanii*.

- Kraken2 agrees on 9 of the 11, but puts `ptg000028l` (165 kb) and `ptg000040l`
  (50 kb) with *Ca.* E. altilux rather than *Ca.* E. escicola.
  Kraken2 calls `ptg000037l` *Vibrio rotiferianus*.

- FCS-GX reports the two Enterovibrio species under their original names,
  "escacola" and "luxaltus" (Hendry et al. 2018).
  NCBI Taxonomy uses the corrected names *Ca.* E. escicola (taxid 1927127)
  and *Ca.* E. altilux (taxid 1927128).

- Four other short contigs have no Kraken2 or FCS-GX hits:
  `ptg000104l` (49.3 kb, 153x, mean MAPQ 0.1, kept in the release),
  `ptg000105l` (44.4 kb, 116x, removed by purge_dups),
  `ptg000106l` (47.3 kb, 0.8x, excluded for low coverage) and
  `ptg000109l` (34.5 kb, 4x, removed by purge_dups).
  They are included in the comparisons below.

```bash
# Collect the 15 candidate contigs: the 11 FCS-GX prokaryote hits plus the 4 above
mkdir -p "$outdir"
{
    awk -F'\t' '$6 ~ /^prok:/ {print $1}' "$fcs_report"
    printf "%s\n" ptg000104l ptg000105l ptg000106l ptg000109l
} > "$outdir"/candidate-contigs.txt
seqkit grep -f "$outdir"/candidate-contigs.txt "$asm_init" > "$candidates"
```

## 2. Reference genomes

Download all published *Ca.* E. escicola and *Ca.* E. altilux genomes, plus
NCBI's reference genome for every *Enterovibrio* and *Photobacterium* species,
and the *V. rotiferianus* genome (Kraken2's call for `ptg000037l`).

- `config/symbiont-refs-candidatus.txt` lists the RefSeq assemblies of the two
  *Candidatus* species: 10 escicola (hosts *Ceratias*, *Chaenophryne*,
  *Linophryne*, *Melanocetus* and *Oneirodes bradburyae*) and 3 altilux
  (all from *Cryptopsaras couesii*). The 2024 RefSeq records `GCF_9638*` are
  copies of the 2019 assemblies (same lengths and contig counts) and are left out.

```bash
# The two Candidatus species
sbatch core-scripts/download/dl-genomes.sh \
    --accession_file config/symbiont-refs-candidatus.txt \
    --include genome \
    -o "$refs"/candidatus

# One reference genome per species (12 Enterovibrio, 47 Photobacterium)
for genus in Enterovibrio Photobacterium; do
    sbatch core-scripts/download/dl-genomes.sh \
        --taxon "$genus" \
        --ref_only \
        --assembly_source RefSeq \
        --include genome \
        -o "$refs"/"${genus,,}"
done

# Vibrio rotiferianus
sbatch core-scripts/download/dl-genomes.sh \
    --accession GCF_002214395.1 \
    --include genome \
    -o "$refs"/vibrio

# List of reference FASTAs, one per accession: the Enterovibrio download repeats
# one escicola and one altilux genome (awk keeps the first file of each name)
find "$refs" -name "GC*.fna" | sort | awk -F/ '!seen[$NF]++' > "$refs"/ref-list.txt
#> 71 genomes
```

## 3. Per-contig comparison (skani and BLAST)

ANI of each contig against each reference with skani,
plus BLAST to describe contigs too divergent for skani to report.

```bash
# skani, each contig separately (--qi)
sbatch scripts/skani.sh \
    -i "$candidates" \
    --ref_list "$refs"/ref-list.txt \
    -o "$outdir"/skani \
    --prefix per-contig \
    --more_opts "--qi"

# BLAST database of all references, with the accession prefixed to each header
mkdir -p "$outdir"/blast
while read -r fasta; do
    acc=$(basename "$fasta" .fna)
    awk -v acc="$acc" '/^>/ {sub(/^>/, ">" acc "|")} 1' "$fasta"
done < "$refs"/ref-list.txt > "$outdir"/blast/refs.fna
makeblastdb -in "$outdir"/blast/refs.fna -dbtype nucl -out "$outdir"/blast/refs_db

# BLAST the contigs against it
blastn \
    -query "$candidates" \
    -db "$outdir"/blast/refs_db \
    -num_threads 8 \
    -evalue 1e-20 \
    -max_target_seqs 500 \
    -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen' \
    -out "$outdir"/blast/candidates-vs-refs.tsv
```

## 4. Contig summary and grouping

Combine all evidence per contig (length, GC, depth, FCS-GX and Kraken2 calls,
best skani and BLAST hit). The groups come from `config/symbiont-groups.tsv`.

```bash
Rscript scripts/symbiont-contig-summary.R \
    --contigs "$candidates" \
    --groups "$groups" \
    --fcs "$fcs_report" \
    --kraken results/kraken-asm/angler.main.txt \
    --kraken_report results/kraken-asm/angler.report.txt \
    --coverage "$coverage" \
    --skani "$outdir"/skani/per-contig.tsv \
    --blast "$outdir"/blast/candidates-vs-refs.tsv \
    --ref_meta_dir "$refs" \
    -o "$outdir"/contig-summary.tsv
```

Contigs are assigned to a species at the standard threshold of >= 95% ANI.
The groups, with a short note on each contig's gene content (step 6),
are in `config/symbiont-groups.tsv`.

- **`Enterovibrio_escicola`** (4 contigs, 2.98 Mb): `ptg000026c`, `ptg000024l`,
  `ptg000030l` and `ptg000028l` have 98.4–99.6% ANI to *Ca.* E. escicola.

- **`unassigned`** (7 contigs, 0.34 Mb): none reaches 95% ANI to any reference.
  - The 5 FCS-GX "altilux" contigs plus `ptg000040l`: skani ANI 85.1–94.5% or
    not reported, and BLAST covers 25–53% of each contig at 92–97% identity,
    always best to an escicola genome and never to altilux.
    They are phage, plasmid-like and transposase-rich elements, at depths
    similar to the escicola chromosome (55–95x, except `ptg000035l` at 8x).
    Whether they belong to the escicola genome is unknown.
  - `ptg000037l` (48 kb, 3x): no skani hit; BLAST covers 29% at 83% identity
    to *P. kishitanii*. Not *P. kishitanii* at species level, and not
    *V. rotiferianus*.

- **`none`**: the 4 contigs without database hits also have no BLAST hit to any reference.

## 5. The escicola genome

The three linear escicola contigs are additional genome content,
not copies of the circular contig:

```bash
# Contigs per group, from the grouping table
mkdir -p "$outdir"/groups
for group in Enterovibrio_escicola unassigned; do
    awk -F'\t' -v group="$group" '$2 == group {print $1}' "$groups" \
        > "$outdir"/groups/"$group".txt
    seqkit grep -f "$outdir"/groups/"$group".txt "$candidates" \
        > "$outdir"/groups/"$group".fasta
done
escicola="$outdir"/groups/Enterovibrio_escicola.fasta

# Percentage of each linear escicola contig that aligns to ptg000026c:
# BLAST hits as query intervals, merged per contig, divided by contig length
blastn \
    -query <(seqkit grep -v -p ptg000026c "$escicola") \
    -subject <(seqkit grep -p ptg000026c "$escicola") \
    -evalue 1e-20 \
    -outfmt '6 qseqid qstart qend' |
    awk -v OFS='\t' '{print $1, $2 - 1, $3}' |
    sort -k1,1 -k2,2n |
    bedtools merge |
    awk -v OFS='\t' '{covered[$1] += $3 - $2} END {for (contig in covered) print contig, covered[contig]}' |
    sort |
    join -t $'\t' - <(seqkit fx2tab -n -l "$escicola" | cut -f1,2 | sort) |
    awk -v OFS='\t' '{printf "%s\t%.1f%%\n", $1, 100 * $2 / $3}'
#> ptg000024l 44.6%, ptg000028l 11.8%, ptg000030l 40.0%
```

- The aligned parts are repeated elements (matches of >= 500 bp are ~84% identical),
  while each contig has 98.4–99.4% ANI to the published escicola genomes.
  So the genome is the 2.43 Mb circular contig plus 0.55 Mb in three linear contigs.
  All 5 rRNA genes are on the circular contig.

Genome-level ANI of the 4 contigs together:

```bash
# ANI of the escicola set against all references
sbatch scripts/skani.sh \
    -i "$escicola" \
    --ref_list "$refs"/ref-list.txt \
    -o "$outdir"/skani \
    --prefix Enterovibrio_escicola

# For context: ANI among the 10 published escicola genomes
# (the first 10 accessions in the config file)
awk 'NR <= 10' config/symbiont-refs-candidatus.txt |
    grep -f - "$refs"/ref-list.txt > "$outdir"/skani/escicola-refs.txt
apptainer exec ~/containers/skani_0.4.0--hec9b1f2_0.sif \
    skani triangle -l "$outdir"/skani/escicola-refs.txt -E -t 4 \
    > "$outdir"/skani/escicola-refs-triangle.tsv
```

- 99.1–99.4% ANI to all 10 escicola genomes, with 81–90% of our sequence aligned.
  The published genomes have 98.96–99.99% ANI among themselves (median 99.83%),
  so this is *Ca.* E. escicola. The closest genomes differ by tenths of a percent,
  so there is no single closest host: 99.21% to the *O. bradburyae* symbiont,
  99.37% to the best (*Ceratias*).

## 6. Annotation (Bakta)

Annotate the escicola genome. The unassigned contigs are annotated in a separate run
only to describe their gene content (the notes in `config/symbiont-groups.tsv`):
they are not one genome.

```bash
# The escicola genome
sbatch core-scripts/bact/bakta.sh \
    -i "$escicola" \
    -o "$outdir"/bakta/Enterovibrio_escicola \
    --genus Enterovibrio \
    --species escicola \
    --db_dir "$bakta_db" \
    --opts "--keep-contig-headers"

# The unassigned contigs (genus and species are only labels here)
sbatch core-scripts/bact/bakta.sh \
    -i "$outdir"/groups/unassigned.fasta \
    -o "$outdir"/bakta-unassigned \
    --genus Bacterium \
    --species unassigned \
    --db_dir "$bakta_db" \
    --opts "--keep-contig-headers"

# Gene content per unassigned contig: number of CDSs, and how many have a
# phage, transposase, plasmid/replication or hypothetical product (column 8)
awk -F'\t' '
    $2 == "cds" {
        n[$1]++; product = tolower($8)
        if (product ~ /phage|prophage|capsid|portal|tail/) phage[$1]++
        if (product ~ /transpos|insertion|mobile element/) transposase[$1]++
        if (product ~ /replication initiation|plasmid|partition|conjugal/) plasmid[$1]++
        if (product ~ /hypothetical/) hypothetical[$1]++
    }
    END {
        for (contig in n)
            printf "%s\tCDS %d\tphage %d\ttransposase %d\tplasmid/rep %d\thypothetical %d\n",
                contig, n[contig], phage[contig], transposase[contig], plasmid[contig], hypothetical[contig]
    }' "$outdir"/bakta-unassigned/unassigned.tsv | sort
```

- *Ca.* E. escicola: 2.98 Mb (published escicola genomes: 2.6–3.4 Mb),
  2,922 CDSs, 53 pseudogenes, 5 rRNAs, 41 tRNAs, coding density 63%,
  and two adjacent bacterial luciferase genes on `ptg000026c`.

- Unassigned: `ptg000086c` is a phage (46 of 100 CDSs phage-related, P2-like);
  `ptg000034c` and `ptg000040l` are plasmid-like; `ptg000033l`, `ptg000035l`
  and `ptg000036l` carry mostly transposases; `ptg000037l` has metabolic genes,
  as expected for a chromosomal fragment.
