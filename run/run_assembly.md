# Runner/submitter document for anglerfish genome assembly

Read preprocessing, assembly, decontamination and assembly QC.
Annotation is in `run/run_annot.md`.

## Variables

```bash
# Input data
bam=/fs/ess/PAS3293/angler_genome/m84193_260807_063859_s2.hifi_reads.bc2040.bam && ls -lh "$bam"
fq_raw=results/bam2fastq/anglerfish.fastq.gz
fq_filt=results/cutadapt/anglerfish.filt.fastq.gz

# Settings
taxid=242955 # Oneirodes acanthias
sp_mito='Oneirodes thompsoni'

# Databases
kraken_db_url=https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_20260626.tar.gz
kraken_db=/fs/scratch/PAS0471/jelmer/angler-genome/kraken-db # NOTE: no scratch dir exists for PAS3293
fcs_db=/fs/scratch/PAS0471/jelmer/angler-genome/fcs-gx-db   # ~470 GB

# Outputs
asm_init=results/hifiasm/angler.bp.p_ctg.fasta
asm_nocontam=results/decontam/angler.clean.fasta
asm_final=results/purge_dups/angler.purged.fasta
hap1=results/hifiasm/angler.bp.hap1.p_ctg.fasta
hap2=results/hifiasm/angler.bp.hap2.p_ctg.fasta
mito=results/mitohifi/final_mitogenome.fasta
mito_ref=results/mitohifi/related_mito/NC_013871.1.fasta      # Congener, for the mito tRNA/CDS checks
```

--------------------------------------------------------------------------------

## Part A) Read preprocessing

### 1. Index the BAM (pbtk)

The next step, `bam2fastq`, needs a `.pbi` index next to the BAM.
But we can't write to the dir with the BAM file,
so symlink it into a writable dir and index that instead:

```bash
sbatch scripts/pbindex.sh -i "$bam" -o results/pbindex
```

### 2. Convert BAM to FASTQ

```bash
bam_indexed=results/pbindex/$(basename "$bam") && ls -lh "$bam_indexed"
sbatch scripts/bam2fastq.sh -i "$bam_indexed" -o results/bam2fastq
```

- Rename the FASTQ to give it a shorter name:

```bash
fq=results/bam2fastq/$(basename "$bam" .bam).fastq.gz && ls -lh "$fq"
ln -sv $PWD/"$fq" "$fq_raw"
```

### 3. Residual adapter screening (Cutadapt)

- Note: no adapters were found.

```bash
# Outputs $fq_filt
sbatch scripts/cutadapt.sh -i "$fq_raw" -o results/cutadapt
```

### 4. Contamination screening (Kraken2)

- Download a Kraken2 database, then run Kraken2:

```bash
sbatch core-scripts/meta/kraken-download.sh --db-url "$kraken_db_url" -o "$kraken_db"
sbatch --mem=400G core-scripts/meta/kraken.sh \
    -i "$fq_filt" -o results/kraken --db "$kraken_db" --single-end
```

### 5. K-mer profiling (KMC3 and GenomeScope2)

- K-mer counting with KMC3:

```bash
sbatch scripts/kmc.sh -i "$fq_filt" -o results/kmc
```

- Genome profiling with GenomeScope2:

```bash
sbatch scripts/genomescope2.sh -i results/kmc/*.histo -o results/genomescope2
```

--------------------------------------------------------------------------------

## Part B) Genome assembly

### 1. Contig assembly (hifiasm)

```bash
# With telomere motif (CCCTAA, canonical, used by teleosts) - off by default
# Output $asm_init, $hap1, $hap2
sbatch scripts/hifiasm.sh -i "$fq_filt" -o results/hifiasm \
    --prefix angler --telo-m CCCTAA
```

--------------------------------------------------------------------------------

## Part C) Decontamination and assembly QC

- Contigs removal based on taxonomic assignment + coverage,
  not (just) on GC content, because high-GC contigs can also be rDNA.

### 1. Assemble the mitogenome (MitoHiFi)

```bash
sbatch scripts/mitohifi.sh -i "$fq_filt" -o results/mitohifi --species "$sp_mito"
# Outputs $mito: 18,795 bp, circular. MitoHiFi calls 44 genes; 5 of those are tRNA
# artefacts and 2 are a genuine tRNA-Met duplication, so the curated release set
# is 39 genes (run_annot.md Part D step 9).
# Verified below before deciding which is which.
```

- `sp_mito` is the congener *O. thompsoni*, not the focal *O. acanthias*: MitoHiFi
  uses `--species` only to fetch the closest published reference mitogenome (via
  `findMitoReference.py`), and *O. acanthias* has none. The reference it fetched,
  `NC_013871.1` (*O. thompsoni*, 17,391 bp), carries the canonical 37 genes, and
  doubles as the control for the checks below.

#### Verify the mitochondrial gene set

MitoFinder's 44 calls are 7 more than the canonical 37.
So score the tRNAs with an independent tool, and run it on the congener too as a control:

```bash
# tRNAscan-SE in vertebrate-mito mode. No EukHighConfidenceFilter: that is a
# eukaryotic-nuclear filter, and there is nothing here for it to remove.
for mt_fa in "$mito" "$mito_ref"; do
    sbatch scripts/trnascan.sh \
        -i "$mt_fa" \
        -o results/trnascan-mito \
        --mode M \
        --mito_model vert \
        --no_hc_filter
done

# Isotype, position and covariance-model score for every call
awk 'NR > 3 {printf "%-8s %7s-%-7s %-5s %6s\n", $1, $3, $4, $5, $9}' \
    results/trnascan-mito/final_mitogenome.out

# The tRNA-Met array is a perfect 111-bp tandem repeat: copy 2 is identical to
# copy 1 and copy 3 differs by 1 bp.
samtools faidx "$mito" ptg000001l_rotated:3969-4261

# A perfect tandem repeat is also what an assembler collapses or expands, so check
# HiFi depth over it. Flat across the array (mean 714x vs 759x genome-wide).
samtools depth -a -r ptg000001l_rotated \
    results/mitohifi/coverage_mapping/HiFi-vs-final_mitogenome.sorted.bam \
  | awk '$2 >= 3900 && $2 <= 4300 {s += $3; n++} END {printf "mean %.1fx over n=%d\n", s/n, n}'
```

- The same check on the CDSs found one bad call. Compare each CDS with the
  congener's, then place the outlier by aligning the congener's copy:

```bash
# 12 of 13 CDSs match the congener within 1-8 bp. CYTB is 714 bp against 1141 bp.
# Pull the congener's CYTB (NC_013871.1:15203-16343) and place it on our sequence:
samtools faidx "$mito_ref" NC_013871.1:15203-16343 > results/mitohifi/cytb_ref.fna

blastn -query results/mitohifi/cytb_ref.fna -subject "$mito" \
    -outfmt '6 qstart qend sstart send pident length' -evalue 1e-5
    
#> 1  1141  16630  17770  99.299  1141   <- full-length, single HSP
#> 1   155  16378  16530  92.258   155   <- 5' fragment in the tandem array
```

- So the whole gene is present and MitoFinder simply started the call after the
  repeat: 16630-17770 translates (`transl_table=2`) to 380 aa from an `ATG` with
  no internal stops, ending flush against tRNA-Thr. Corrected via
  `config/mito-recoord.txt` in `run/run_annot.md` Part D step 9.

- ATP6 (ends at 9005) and COX3 (starts at 10538) are separated by 1,532 bp of
  non-coding sequence, a tandem repeat of a ~240 bp unit that includes copies of
  the 3' end of ATP6. Check that it is not an assembly artefact:

```bash
mito_bam=results/mitohifi/coverage_mapping/HiFi-vs-final_mitogenome.sorted.bam

# Compare the spacer with the congener: O. thompsoni has a 473 bp spacer
# at the same position (8890-9362), and the repeat units match it at 87-94%
samtools faidx "$mito" ptg000001l_rotated:9006-10537 > results/mitohifi/atp6-cox3_spacer.fna
blastn -query results/mitohifi/atp6-cox3_spacer.fna -subject "$mito_ref" \
    -outfmt '6 qstart qend sstart send pident length' -evalue 1e-10

# Primary alignments (-F 0x904: no unmapped, secondary or supplementary)
# that span the spacer with >= 500 bp of anchor on both sides
samtools view -c -F 0x904 -e 'pos <= 8500 && endpos >= 11000' \
    "$mito_bam" ptg000001l_rotated:9006-10537
#> 809

# How many of those have an insertion or deletion of >= 50 bp (CIGAR I/D op)
samtools view -F 0x904 -e 'pos <= 8500 && endpos >= 11000' \
    "$mito_bam" ptg000001l_rotated:9006-10537 |
    cut -f6 | grep -c -E '([5-9][0-9]|[0-9]{3,})[ID]'
#> 2, both outside the spacer (in the tRNA-Met array and the ND6-CYTB array)
```

- So the spacer is read-supported, with no length variation between reads,
  and is an expanded version of a spacer the congener also has.

- Check which assembly contig(s) correspond to the mitogenome using BLAST:

```bash
makeblastdb -in "$asm_init" -dbtype nucl -out results/mitohifi/blast/asm_db
blastn -query "$mito" -db results/mitohifi/blast/asm_db -num_threads 4 \
    -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore' \
    -out results/mitohifi/blast/mito_vs_asm.tsv

# Which contigs hit at all, and with how many HSPs (fragments arise where the
# query wraps across the 3 tandem copies in ptg000099c - see below):
cut -f2 results/mitohifi/blast/mito_vs_asm.tsv | sort | uniq -c
#    3 ptg000006l  -- keep in assembly
#   70 ptg000099c  -- exclude from assembly
#   13 ptg000103l  -- exclude from assembly
```

- The mitogenome is `ptg000099c`: 56,380 bp circular, GC 0.4832, 307.5x. 
  MitoHiFi assembled an 18,795 bp circular mitogenome (no frameshifts)
  de novo from the reads, and `ptg000099c` is essentially identical to it
  at approximately 56,380/18,795 = 3.0x its length - a 3x concatemer.
- `ptg000103l` (10,047 bp, GC 0.4831) has a single full-length, 100%-identical HSP,
  likely a redundant partial copy of the same thing => also excluded from the assembly.
- `ptg000006l` has only 878 bp of matches (3 HSPs), all at ~87-91% identity -
  likely a NUMT => not excluded from the assembly.

### 2. Per-contig read depth (minimap2 + samtools)

```bash
# Writes a sorted+indexed BAM plus a per-contig coverage table,
# and prints the lowest- and highest-depth contigs.
sbatch scripts/minimap-hifi.sh -i "$fq_filt" -r "$asm_init" -o results/minimap
```

- Based on this, exclude `ptg000106l`: 0.8× at 70.1% breadth, the only contig in
  the assembly not fully covered. Most likely an assembly artifact or chimera.

### 3. Contamination screen (NCBI FCS-GX)

```bash
sbatch scripts/fcs-gx-download.sh -o "$fcs_db"
sbatch scripts/fcs-gx.sh -i "$asm_init" -o results/fcs-gx --gx_db "$fcs_db" --tax_id "$taxid"
```

### 4. Remove final set of excluded contigs

- Final set of contigs to exclude from the assembly, based on the above analyses:
  - 12 contigs identified by FCS-GX
  - 2 mitochondrial contigs
  - One contig that is likely an artefact (`ptg000106l`)

```bash
mkdir -p results/decontam
seqkit grep -v -f config/exclude-contigs.txt "$asm_init" > "$asm_nocontam"
```

### 5. Purge duplicate contigs (purge_dups)

```bash
sbatch core-scripts/assemble/purge_dups.sh \
    --assembly "$asm_nocontam" \
    --reads "$fq_filt" \
    -o "$asm_final"

# Index it: `build-release-gff3.sh --fai` needs this, and purge_dups does not write it.
samtools faidx "$asm_final"
```

> Result: 674.3 Mb in 37 contigs, N50 30.4 Mb (L50 = 10).
> 24 contigs of 12-36 Mb hold 673.7 Mb; the other 13 are 26-75 kb.

### 6. QC on the clean assembly (nf-asmqc and Compleasm)

- AssemblyQC covers gfastats, BUSCO, tidk, Merqury, Kraken2/Krona and both NCBI FCS screens

```bash
sbatch core-scripts/assemble/nf-asmqc.sh \
    -i config/asmqc-sheet.csv \
    -p config/asmqc-params.yml \
    -o results/asmqc \
    --config config/asmqc.config

# Compleasm (AssemblyQC runs BUSCO)
sbatch core-scripts/assemble/compleasm.sh \
    -i "$asm_final" \
    -o results/compleasm \
    --lineage actinopterygii
```

### 7. Chromosome-scale evidence (telomeres)

The assembly is released at **contig level**.
This step and the synteny table (`run/run_annot.md` Part F) document
how close it is to chromosome level (=> close but not there).

- Telomeric repeats at the contig ends:

```bash
# Primary caller: the VGP telomere pipeline, at the VGP's own parameters
sbatch scripts/vgp-telomere.sh -i "$asm_final" -o results/vgp-telomere

# Stricter, terminus-anchored second opinion (the criterion hifiasm and Verkko use)
sbatch scripts/seqtk-telo.sh -i "$asm_final" -o results/seqtk-telo
```

## Bacterial symbiont genomes

- Identification and annotation of the bacterial contigs removed in Part C
  are in `run/run-symbionts.md`.
