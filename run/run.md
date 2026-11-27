# Runner/submitter document for anglerfish genome assembly project

## Variables

```bash
# Input data
bam=/fs/ess/PAS3293/angler_genome/m84193_260807_063859_s2.hifi_reads.bc2040.bam && ls -lh "$bam"
fq_raw=results/bam2fastq/anglerfish.fastq.gz
fq_filt=results/cutadapt/anglerfish.filt.fastq.gz

# Settings
genome_mb=674.3                                              # Assembly size, for cmscan -Z
release=Oacanthias_v1.0
taxid=242955 # Oneirodes acanthias
sp_mito='Oneirodes thompsoni'
species=Oneirodes_acanthias
baseline_acc=GCF_040054535.1                                # Antennarius striatus RefSeq
zf_acc=GCF_052040795.1                                      # Danio rerio, GRCz12ab, RS_2026_07

# Databases
kraken_db_url=https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_20260626.tar.gz
kraken_db=/fs/scratch/PAS0471/jelmer/angler-genome/kraken-db # NOTE: no scratch dir exists for PAS3293
fcs_db=/fs/scratch/PAS0471/jelmer/angler-genome/fcs-gx-db   # ~470 GB
dfam_db=/fs/scratch/PAS0471/jelmer/angler-genome/dfam-db    # root + curated.consensus partitions; see doc/install.md
rfam_db=/fs/scratch/PAS0471/jelmer/angler-genome/rfam-db
omamer_db=/fs/scratch/PAS0471/jelmer/angler-genome/omamer-db/LUCA.h5
eggnog_db=/fs/scratch/PAS0471/jelmer/angler-genome/eggnog-db   # eggNOG 7, ~46 GB; see doc/install.md
sprot=results/func-annot/refs/sprot/uniprot_sprot.fasta.gz
exclude_genes=config/exclude-genes.txt                       # Gene models kept out of the release

# Outputs
asm_init=results/hifiasm/angler.bp.p_ctg.fasta
asm_nocontam=results/decontam/angler.clean.fasta
asm_final=results/purge_dups/angler.purged.fasta
asm_masked=results/earlgrey/"$species"_EarlGrey/"$species"_summaryFiles/"$species".softmasked.fasta
hap1=results/hifiasm/angler.bp.hap1.p_ctg.fasta
hap2=results/hifiasm/angler.bp.hap2.p_ctg.fasta
mito=results/mitohifi/final_mitogenome.fasta
mito_ref=results/mitohifi/related_mito/NC_013871.1.fasta      # Congener, for the mito tRNA/CDS checks
donor_prot=results/proteomes/donor-proteomes.faa
genes_gff=results/tiberius/tiberius_train.gff3
repeat_gff=results/earlgrey/"$species"_EarlGrey/"$species"_summaryFiles/"$species".filteredRepeats.gff
genes_filt=results/te-filter/tiberius_train.filtered.gff3  # TE-filtered; input for step 6
genes_full=results/te-filter/tiberius_train.full.gff3      # same models, TE-derived ones only flagged
genes_std=results/agat/tiberius_train.filtered.std.gff3
prot_faa=results/gffread/"$release".protein.faa
cds_fna=results/gffread/"$release".cds.fna
trna_gff_hc=results/trnascan/hc/angler.purged.hc.gff3
rrna_gff=results/barrnap/angler.purged.rrna.gff3
ncrna_gff=results/ncrna/rfam.filtered.gff3
rfam_types=/fs/scratch/PAS0471/jelmer/angler-genome/rfam-db/rfam-types.tsv
release_gff=results/release/"$release".gff3
release_fasta=results/release/"$release".fasta              # Copy of the final assembly
mt_fasta=results/release/"$release".MT.fasta                # Mitochondrion: separate release files
mt_gff=results/release/"$release".MT.gff3
ref_gff=results/baseline_proteome/"$baseline_acc".gff       # Chromosome-level reference, for synteny
ref_fna=results/baseline_proteome/"$baseline_acc".fna
release_prot=results/release/"$release".protein.faa
func_gff=results/func-annot/"$release".func.gff3
remap=results/func-annot/id-remap                            # Evidence re-keyed after a release rebuild

# Functional annotation
declare -A donor_faa=(
    [astriatus]=results/baseline_proteome/"$baseline_acc".faa
    [zebrafish]=results/func-annot/refs/zebrafish/"$zf_acc".faa
    [sprot]="$sprot"
)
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
# artefacts and 2 are a genuine tRNA-Met duplication, so the curated release set is
# 39 genes (Part D step 9). Verified below before deciding which is which.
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
  `config/mito-recoord.txt` in Part D step 9.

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

### 7. Chromosome-scale evidence (telomeres and synteny)

The assembly is released at **contig level**.
These two steps document how close it is to chromosome level (=> close but not there).

- Telomeric repeats at the contig ends:

```bash
# Primary caller: the VGP telomere pipeline, at the VGP's own parameters
sbatch scripts/vgp-telomere.sh -i "$asm_final" -o results/vgp-telomere

# Stricter, terminus-anchored second opinion (the criterion hifiasm and Verkko use)
sbatch scripts/seqtk-telo.sh -i "$asm_final" -o results/seqtk-telo
```

- Contig-to-chromosome correspondence:

```bash
mkdir -p results/synteny
python3 scripts/synteny-table.py \
    --rbh results/func-annot/rbh/astriatus.rbh.tsv \
    --gff "$release_gff" \
    --ref_gff "$ref_gff" \
    --ref_fasta "$ref_fna" \
    --fai "$asm_final".fai \
    -o results/synteny/astriatus.contig-chrom.tsv
```

--------------------------------------------------------------------------------

## Part D) Structural annotation

### 1. Download and concatenate the donor proteomes

- Six proteomes: three Lophiiformes (*Antennarius striatus*, *A. maculatus*,
 *Brachionichthys hirsutus* - all three in suborder Antennarioidei)
 and three percomorph outgroups.

```bash
sbatch core-scripts/download/dl-genomes.sh \
    --accession_file config/proteome-accessions.txt \
    --include protein \
    -o results/proteomes

# Concatenate into the single FASTA that `config/tiberius-params.yml` points at.
for acc_tag in GCF_040054535.1:ANTSTR GCA_013358685.2:ANTMAC GCF_040956055.2:BRAHIR \
               GCF_964276395.1:GASACU GCF_901000725.3:TAKRUB GCF_053564925.1:ORYLAT; do
    sed "s/^>/>${acc_tag#*:}_/" results/proteomes/"${acc_tag%:*}".faa
done > "$donor_prot"
grep -c '^>' "$donor_prot" # 265,668 proteins
```

### 2. TE annotation and soft-masking (Earl Grey)

- De novo TE library (RepeatModeler2) + consensus curation (TEstrainer) +
  annotation (RepeatMasker) + defragmentation.

```bash
# Outputs $asm_masked (soft-masked assembly) and $repeat_gff (TE annotation)
sbatch scripts/earlgrey.sh -i "$asm_final" -o results/earlgrey --species "$species"
```

> Result: 41.53% of the genome soft-masked

### 3. Gene prediction (Tiberius evidence pipeline)

- The script submits a Nextflow workflow that launches its own Slurm jobs
  
```bash
sbatch scripts/tiberius.sh -i "$asm_final" -o results/tiberius
```

> Result: 25,575 genes / 33,747 transcripts

### 4. Non-coding RNA

- tRNA, rRNA, snRNA/snoRNA and miRNA.
- No lncRNA because no RNA-Seq data.
- miRNAs from the Rfam `mir-*` models below, not from a miRBase homology search.

```bash
# A) tRNAs. The script also runs `EukHighConfidenceFilter` to remove 
# SINE-derived copies and pseudogenes.
sbatch scripts/trnascan.sh -i "$asm_final" -o results/trnascan

# B) rRNAs
sbatch scripts/barrnap.sh -i "$asm_final" -o results/barrnap

# C) Other ncRNA families (`cmscan` against Rfam):
# First download and `cmpress` the database:
sbatch scripts/rfam-download.sh -o "$rfam_db"

# Split the assembly, one file per contig.
sbatch scripts/seqkit-split.sh -i "$asm_final" -o results/chunks

# Run cmscan in parallel on the chunks, submitting one job per chunk in a loop:
for chunk in results/chunks/*.fasta; do
    sbatch scripts/cmscan.sh \
        -i "$chunk" \
        -o results/cmscan \
        --db "$rfam_db"/Rfam.cm \
        --genome_mb "$genome_mb"
done

# Merge the chunks, dropping same-clan overlaps (column 20 of `--fmt 2` marks
# a lower-scoring hit that overlaps a better one from the same Rfam clan):
awk '!/^#/ && $20 != "="' results/cmscan/*.tblout > results/cmscan/rfam.tblout
wc -l results/cmscan/rfam.tblout # 12,787
# Counts per family. Note: `--fmt 2` tblout is space-padded and contains no tabs,
# so `cut -f2` would return whole lines - split on whitespace with awk instead.
awk '{print $2}' results/cmscan/rfam.tblout | sort | uniq -c | sort -rn | awk 'NR <= 30'

# Convert the merged tblout to GFF3
script=software/jiffy-infernal-hmmer-scripts/infernal-tblout2gff.pl
perl "$script" --cmscan --fmt2 results/cmscan/rfam.tblout > results/cmscan/rfam.gff3.tmp
{ echo '##gff-version 3'; cat results/cmscan/rfam.gff3.tmp; } > results/cmscan/rfam.gff3
rm results/cmscan/rfam.gff3.tmp
wc -l results/cmscan/rfam.gff3   # 12,788 (12,787 hits + pragma line)
```

#### D) Curate the tRNA and Rfam sets

- tRNAs -- Convert `EukHighConfidenceFilter` output to GFF
  (5,648 raw predictions -> 647 high confidence):

```bash
# $trna_gff_hc is defined in the Variables block at the top
hc_out=results/trnascan/hc/angler.purged.out
trna_gff=results/trnascan/angler.purged.gff
awk -f scripts/trnascan-hc-gff.awk "$hc_out" "$trna_gff" > "$trna_gff_hc"
awk -F'\t' '!/^#/ { print $3 }' "$trna_gff_hc" | sort | uniq -c
#> 647 tRNA (0 pseudogene) + 678 exon, i.e. 31 of them have an intron
```

- To put 647 in context, collect reference counts produced by the same filter
  (GtRNAdb) and by RefSeq, which applies none:

```bash
sbatch scripts/trna-counts-ref.sh -o results/trnascan/compare
#> GtRNAdb high-confidence sets: fugu 532, tetraodon 434, tilapia 621,
#> medaka 1,003, cod 1,169, stickleback 2,046, zebrafish 8,676
#> RefSeq (no HC filter): A. striatus 1,555, B. hirsutus 1,438
```

- Rfam/cmscan hits
  - Remove tRNA/rRNA families that we want to get from tRNAscan-SE and barrnap instead.
  - Also remove `UnaL2` because RF00436 is a transposon component - its
    Rfam description is "UnaL2 LINE 3' element" - so use annotation from Earl Grey instead.
  - Result: 12,787 hits -> 1,555 kept (12.2%), across 236 of 248 families.
  - 11,190 dropped as redundant with a dedicated tool, and 42 more based on TE overlap.

```bash
sbatch scripts/ncrna-filter.sh \
    -i results/cmscan/rfam.gff3 \
    --repeat_gff "$repeat_gff" \
    -o results/ncrna \
    --prefix rfam \
    --drop_regex 'rRNA|^tRNA|^UnaL2'
ls -lh "$ncrna_gff"   # defined in the Variables block at the top
```

### 5. Filter TE-derived gene models

- Needed because Tiberius ran on the unmasked assembly and may contain transposon ORFs
  (the v2 vertebrate model takes no soft-masking track).

- Compares the predicted proteins to two databases:
  - a TE protein library (RepeatMasker RepeatPeps)
  - a donor/reference proteome set (the six proteomes downloaded in step 1)

```bash
# Create the proteome for the focal genome
sbatch scripts/gffread-extract.sh \
    -i "$genes_gff" \
    -g "$asm_final" \
    -o results/te-filter/seqs \
    --prefix tiberius_train
te_query=results/te-filter/seqs/tiberius_train.protein.faa && ls -lh "$te_query"

# Copy the RepeatMasker TE protein library into the project.
lib=/fs/ess/PAS0471/jelmer/conda/pkgs/repeatmasker-4.1.8-pl5321hdfd78af_0/share/RepeatMasker/Libraries/RepeatPeps.lib
mkdir -p results/diamond/db
cp -v "$lib" results/diamond/db/

# Build the two DIAMOND databases: repeats and donor/reference proteomes
sbatch core-scripts/align/diamond_db.sh \
    -i results/diamond/db/RepeatPeps.lib \
    -o results/diamond/db \
    --db_name repeatpeps.dmnd
sbatch core-scripts/align/diamond_db.sh \
    -i "$donor_prot" \
    -o results/diamond/db \
    --db_name donor.dmnd

# Run DIAMOND searches. The TE search is more stringent than the donor search,
# because the TE library is huge and contains many low-complexity sequences.
sbatch core-scripts/align/diamond.sh \
    -i "$te_query" \
    --blast_type blastp \
    --db results/diamond/db/repeatpeps.dmnd \
    --evalue 1e-10 \
    --pct_qcov 30 \
    -o results/diamond/te
sbatch core-scripts/align/diamond.sh \
    -i "$te_query" \
    --blast_type blastp \
    --db results/diamond/db/donor.dmnd \
    --evalue 1e-5 \
    -o results/diamond/donor

# The filter produces two GFFs, with TE-derived models removed and flagged, resp.
# Gene is only dropped when all its transcripts are IDed as TEs.
sbatch scripts/te-filter.sh \
    -i "$genes_gff" \
    --repeat_gff "$repeat_gff" \
    --te_hits results/diamond/te/diamond_out.tsv \
    --donor_hits results/diamond/donor/diamond_out.tsv \
    -o results/te-filter \
    --prefix tiberius_train
ls -lh "$genes_filt" "$genes_full"   # models removed / only flagged, respectively

# Check that no real genes were dropped by the filter, by running BUSCO on the TE-filtered proteome.
sbatch scripts/gffread-extract.sh \
    -i "$genes_filt" \
    -g "$asm_final" \
    -o results/te-filter/seqs-filtered \
    --prefix tiberius_train.filtered

faa_filt=results/te-filter/seqs-filtered/tiberius_train.filtered.protein.faa && ls -lh "$faa_filt"
sbatch core-scripts/assemble/busco.sh \
    --mode proteins \
    --db actinopterygii \
    -i "$faa_filt" \
    -o results/te-filter/busco
#> Same completes as pre-filtered proteins (C: 97.7%), so the filter is not dropping real genes.
```

### 6. Standardise the gene set and extract sequences

```bash
# Standardise: infer missing exon/UTR features, fix Parent relations, sort.
# The script also retypes CDS-bearing 'transcript' features as 'mRNA'
sbatch scripts/agat-standardise.sh -i "$genes_filt" -o results/agat
# This outputs $genes_std, which is the final GFF3 for the coding gene set.
#> 333,799 exon / 333,799 CDS / 31,560 mRNA / 23,591 gene

# Generate CDS / protein / transcript FASTA.
sbatch scripts/gffread-extract.sh \
    -i "$genes_std" \
    -g "$asm_final" \
    -o results/gffread \
    --prefix "$release"
```

- Transcripts in the input GFF3:   31,560
- Transcripts with a broken CDS:    2,936
  Looked into the latter, and:
  - All from `miniprot_scorer` (evidence-merge) as opposed to `tiberius` (ab-initio)
  - All have a missing start codon, but no internal stop codons
  - Most are from alternate transcripts of genes that have a valid transcript
  
### 7. Evaluate the gene set

- Run on *A. striatus* first
  Baseline metrics from a reference genome to help interpret own gene set metrics.

```bash
# Download the genome 
sbatch core-scripts/download/dl-genomes.sh \
    --accession "$baseline_acc" \
    --include genome,gff3,cds,protein \
    -o results/baseline_proteome

bgff=results/baseline_proteome/"$baseline_acc".gff && ls -lh "$bgff"
bcds=results/baseline_proteome/"$baseline_acc"_cds.fasta && ls -lh "$bcds"
bprot=results/baseline_proteome/"$baseline_acc".faa && ls -lh "$bprot"

# Run the QC scripts on the baseline proteome
sbatch scripts/agat-stats.sh -i "$bgff" -o results/baseline_proteome-qc/agat
sbatch scripts/psauron.sh -i "$bcds" -o results/baseline_proteome-qc/psauron
sbatch core-scripts/assemble/busco.sh \
    --mode proteins \
    --db actinopterygii \
    -i "$bprot" \
    -o results/baseline_proteome-qc/busco
#> C:98.6% - but on ALL 40,111 isoforms, so D:38.8%.

# Above is NOT comparable to our own BUSCO run below, which uses one protein per gene.
# Repeat it like-for-like:
sbatch core-scripts/annot/longest_tx.sh -i "$bprot" --gff "$bgff" \
    -o results/baseline_proteome-qc/longest_tx

#> 40,111 proteins / 21,478 genes in -> 21,475 proteins out. 

bprot_longest=results/baseline_proteome-qc/longest_tx/"$baseline_acc".faa
sbatch core-scripts/assemble/busco.sh \
    --mode proteins \
    --db actinopterygii \
    -i "$bprot_longest" \
    -o results/baseline_proteome-qc/busco-longest

# OMArk
biso=results/baseline_proteome/"$baseline_acc".isoforms.txt
awk -f scripts/gff3-isoform-map.awk "$bgff" "$bgff" > "$biso"
sbatch scripts/omark.sh -i "$bprot" -o results/baseline_proteome-qc/omark \
    --db "$omamer_db" --taxid 241820 --isoform_file "$biso"
```

- Now run on our own genome:

```bash
# Completeness of the predicted proteome, on the LONGEST-ISOFORM proteome
sbatch core-scripts/annot/longest_tx.sh -i "$prot_faa" -o results/longest_tx
prot_faa_longest=results/longest_tx/"$release".protein.faa && ls -lh "$prot_faa_longest"
sbatch core-scripts/assemble/busco.sh \
    --mode proteins \
    --db actinopterygii \
    -i "$prot_faa_longest" \
    -o results/busco-proteins

# Completeness + lineage consistency + contamination with OMArk. 
iso_map=results/agat/"$release".isoforms.txt
awk -f scripts/gff3-isoform-map.awk "$genes_std" "$genes_std" > "$iso_map"
wc -l "$iso_map" # 23,591 genes / 31,560 transcripts

# First download the OMAmer database (one-time, ~9.2 GiB):
sbatch scripts/omamer-download.sh -o "$(dirname "$omamer_db")"
sbatch scripts/omark.sh -i "$prot_faa" -o results/omark --db "$omamer_db" \
    --taxid "$taxid" --isoform_file "$iso_map"
#> Conserved HOGs (Eupercaria, n=15,501): S:90.07% D:3.45%[U:3.42%] M:6.48%
#> Proteome: A:91.28% I:5.21% U:3.51%, contamination 0.00%, placed in Eupercaria
#> A. striatus, same measure:  S:94.97% D:1.68%[U:1.64%] M:3.35%
#>                             A:96.75% I:2.36% U:0.89%, contamination 0.00%

# Coding-likeness of each predicted CDS
sbatch scripts/psauron.sh -i "$cds_fna" -o results/psauron

# Gene counts, exons per mRNA, CDS lengths, mono-exonic fraction
sbatch scripts/agat-stats.sh -i "$genes_std" -o results/agat-stats
```

- Compleasm on the assembly: 7,145/7,207 complete = 99.1% (S 98.50 + D 0.64).
- BUSCO on the longest-isoform proteome: 95.5%.
- So ~3.6 points are lost in gene prediction -- expected without RNA-Seq evidence.

### 8. Merge into the release

- Combines coding GFF3 with the tRNA, rRNA and Rfam GFF3s into one `$release.gff3`
- Gene IDs are numbered in coordinate order and stepping by 10 so genes can be
  inserted later without renumbering (change with `--id_step`)
- Exons are numbered in transcription order like in NCBI RefSeq
- The 491 miRNAs are kept, which follows Ensembl rather than NCBI.
  NCBI's EGAP imports miRNAs from miRBase and takes only rRNA/snoRNA/snRNA from Rfam,
  which is why `GCF_040054535.1` has no miRNA at all.


| Set    | Tool        | Arrives as                         | Needs                         |
| ------ | ----------- | ---------------------------------- | ----------------------------- |
| coding | AGAT        | gene / mRNA / exon / CDS           | nothing                       |
| tRNA   | tRNAscan-SE | tRNA / exon                        | gene parent                   |
| rRNA   | barrnap     | rRNA only, and no `ID` at all      | gene parent, exon, ID         |
| ncRNA  | cmscan      | one flat line, col 3 = Rfam family | gene parent, exon, an SO term |

- 26,176 genes / 34,145 transcripts / 336,413 exons / 333,796 CDS segments.
- 23,590 protein-coding + 647 tRNA + 492 rRNA + 1,447 other ncRNA
- tRNA numbers are well below those in some other published fish-genomes
  (e.g. 6,326 in *C. spinosus*): those are raw tRNAscan-SE output with no
  `EukHighConfidenceFilter`, and therefore likely dominated by SINE-derived copies
  and pseudogenes.

```bash
# **Rfam family types.** cmscan says which family a hit belongs to, not what
# kind of thing that family is, and `Rfam.cm` does not carry it either.
# It lives in Rfam's `family` table, as strings like `Gene; snRNA; splicing;`:
sbatch scripts/rfam-download-types.sh -o "$(dirname "$rfam_types")"
#> 4,227 families. All 236 in our filtered set are found - no fallbacks needed.

# Build the release
sbatch scripts/build-release-gff3.sh \
    --coding "$genes_std" \
    --trna "$trna_gff_hc" \
    --rrna "$rrna_gff" \
    --rfam "$ncrna_gff" \
    --rfam_types "$rfam_types" \
    --fai "$asm_final".fai \
    --genome "$asm_final" \
    --exclude "$exclude_genes" \
    -o results/release \
    --prefix "$release"
```

Three files come out of this, not one:

- `$release.gff3` - the release annotation
- `$release.cis-reg.gff3` - 100 Rfam hits typed `regulatory_region` (53),
  `stem_loop` (38), `recoding_stimulatory_region` (6) and `riboswitch` (3).
  Rfam `Cis-reg` families are not genes, so they are kept out of the main GFF3:
  RefSeq omits them and Ensembl filters them out by biotype.
- `$release.id-map.tsv` - release ID <-> `orig_id`, the only stable join key
  across a rebuild (see step E5).

```bash
# Get release sequences: $release_prot, .cds.fna and .transcript.fna.
# Also writes <outdir>/logs/$release.valid-check.gff3, a '-J -V' pass used only
# to count transcripts with a broken CDS (see step 6) - not a release file.
sbatch scripts/gffread-extract.sh \
    -i "$release_gff" \
    -g "$asm_final" \
    -o results/release \
    --prefix "$release"

# Copy the final assembly into the release dir too
cp -v "$asm_final" "$release_fasta"
```

### 9. Add the mitochondrion to the release (separate files)

The mitogenome will be in its own pair of files. Three curation files feed in,
all keyed on `final_mitogenome.gb` coordinates and each carrying its own reasons,
from the checks in Part C step 1:

- `config/mito-drop.txt` - 5 tRNA artefacts removed
- `config/mito-rename.txt` - 6 MitoFinder copy-number tags (`tRNA-Ala2`) stripped
- `config/mito-recoord.txt` - the truncated CYTB call corrected to 16630-17770


```bash
python3 scripts/mito-release.py \
    --gb results/mitohifi/final_mitogenome.gb \
    --fasta "$mito" \
    --drop config/mito-drop.txt \
    --rename config/mito-rename.txt \
    --recoord config/mito-recoord.txt \
    -o results/release \
    --prefix "$release"
# Outputs $mt_fasta and $mt_gff: MT, 18,795 bp circular, 39 genes (13 CDS, 2 rRNA, 24 tRNA)
```

--------------------------------------------------------------------------------

## Part E) Functional annotation

### 1. Reference data

```bash
# Zebrafish: proteins to search against, GFF3 for the symbols and products
sbatch core-scripts/download/dl-genomes.sh \
    --accession "$zf_acc" \
    --include protein,gff3 \
    -o results/func-annot/refs/zebrafish

# Swiss-Prot (writes 'uniprot-release.txt' - release number for the methods)
sbatch scripts/sprot-download.sh -o results/func-annot/refs/sprot
# eggNOG 7 (~46 GB, onto scratch)
sbatch scripts/eggnog-download.sh -o "$eggnog_db"
```

- Create tables for the two donors that have symbols: *A. striatus* and zebrafish.

```bash
gff_donor=results/baseline_proteome/"$baseline_acc".gff
gff_zf=results/func-annot/refs/zebrafish/"$zf_acc".gff
mkdir -p results/func-annot/donor-annot
awk -f scripts/refseq-annot-table.awk "$gff_donor" > results/func-annot/donor-annot/astriatus.tsv
awk -f scripts/refseq-annot-table.awk "$gff_zf" > results/func-annot/donor-annot/zebrafish.tsv

# Sanity check: proteins, genes, and how many genes carry a real symbol
for f in results/func-annot/donor-annot/*.tsv; do
    echo -n "$(basename "$f" .tsv): "
    awk -F'\t' 'NR > 1 {n++; g[$3] = 1; if ($5 == "named") ng[$3] = 1}
                END {printf "%d proteins, %d genes, %d named\n", n, length(g), length(ng)}' "$f"
done
#> astriatus: 40,111 proteins, 21,475 genes, 14,314 named
#> zebrafish: 94,003 proteins, 28,415 genes, 22,238 named
```

### 2. Reciprocal best hits

- Thresholds: 30% identity, 50% of the query in a single HSP (`qcovhsp`), E ≤ 1e-5.

```bash
# Four databases: the three donors, plus our own proteome for the reverse searches
sbatch core-scripts/align/diamond_db.sh \
    -i "$release_prot" -o results/func-annot/dmnd --db_name oaca.dmnd
for donor in astriatus zebrafish sprot; do
    sbatch core-scripts/align/diamond_db.sh \
        -i "${donor_faa[$donor]}" \
        -o results/func-annot/dmnd \
        --db_name "$donor".dmnd
done

# Forward: our proteins vs each donor.
for donor in astriatus zebrafish sprot; do
    sbatch core-scripts/align/diamond.sh \
        -i "$release_prot" \
        --db results/func-annot/dmnd/"$donor".dmnd \
        --blast_type blastp \
        --sens sensitive \
        --evalue 1e-5 \
        -o results/func-annot/diamond/fwd-"$donor"
done

# Reverse: each donor's proteins vs ours
for donor in astriatus zebrafish sprot; do
    sbatch core-scripts/align/diamond.sh \
        -i "${donor_faa[$donor]}" \
        --db results/func-annot/dmnd/oaca.dmnd \
        --blast_type blastp \
        --sens sensitive \
        --evalue 1e-5 \
        -o results/func-annot/diamond/rev-"$donor"
done

# Get RBBHs:
for donor in astriatus zebrafish sprot; do
    sbatch scripts/rbh.sh \
        --forward results/func-annot/diamond/fwd-"$donor"/diamond_out.tsv \
        --reverse results/func-annot/diamond/rev-"$donor"/diamond_out.tsv \
        --donor "$donor" \
        -o results/func-annot/rbh/"$donor".rbh.tsv
done
```

### 3. InterProScan

```bash
# Split into chunks because this will take a while
sbatch scripts/seqkit-split.sh \
    -i "$release_prot" \
    -o results/func-annot/ips/chunks \
    --split_by part --n_parts 32

# Then run InterProScan on each chunk
for chunk in results/func-annot/ips/chunks/*.faa; do
    sbatch scripts/interproscan.sh -i "$chunk" -o results/func-annot/ips/raw
done

# Concatenate
cat results/func-annot/ips/raw/*.tsv > results/func-annot/ips/"$release".ips.tsv
cut -f1 results/func-annot/ips/"$release".ips.tsv | sort -u | wc -l # 31,078 proteins with >=1 match
```

### 4. eggNOG-mapper

```bash
sbatch scripts/eggnogmap.sh \
    -i "$release_prot" \
    --db_dir "$eggnog_db" \
    -o results/func-annot/eggnog \
    --prefix "$release"
```

### 5. Re-key the evidence after a release rebuild

Only needed when the release GFF3 is rebuilt after the searches have run.
A run that goes straight through in order can skip this and point step 6 at the
original files.

`build-release-gff3.py` numbers genes by their position in the coordinate-sorted
list, so adding `--exclude` shifted every release ID after `gene_016971`.

```bash
# Snapshot the id-map BEFORE rebuilding the release, or there is nothing to join on
mkdir -p "$remap"
cp results/release/"$release".id-map.tsv "$remap"/id-map.pre-exclude.tsv

# ... rebuild the release (Part D step 8), then:
old_map="$remap"/id-map.pre-exclude.tsv
new_map=results/release/"$release".id-map.tsv

python3 scripts/remap-release-ids.py --old_idmap "$old_map" --new_idmap "$new_map" \
    -i results/func-annot/ips/"$release".ips.tsv -o "$remap"/"$release".ips.tsv
python3 scripts/remap-release-ids.py --old_idmap "$old_map" --new_idmap "$new_map" \
    -i results/func-annot/eggnog/"$release".emapper.annotations \
    -o "$remap"/"$release".emapper.annotations
for donor in astriatus zebrafish sprot; do
    python3 scripts/remap-release-ids.py --old_idmap "$old_map" --new_idmap "$new_map" --header \
        -i results/func-annot/rbh/"$donor".rbh.tsv -o "$remap"/"$donor".rbh.tsv
done
```

### 6. Merge into the functional annotation

- Donor order is the argument order
  (`sprot` has no annotation table to exclude it from donating symbols)

```bash
sbatch scripts/merge-func-annot.sh \
    --gff "$release_gff" \
    --rbh "astriatus $remap/astriatus.rbh.tsv results/func-annot/donor-annot/astriatus.tsv" \
    --rbh "zebrafish $remap/zebrafish.rbh.tsv results/func-annot/donor-annot/zebrafish.tsv" \
    --rbh "sprot $remap/sprot.rbh.tsv" \
    --eggnog "$remap"/"$release".emapper.annotations \
    --ips "$remap"/"$release".ips.tsv \
    -o results/func-annot \
    --prefix "$release"

# Add symlinks to the final functional annotation files in the release dir
ln -sv $PWD/results/func-annot/*gff3 results/release/
ln -sv $PWD/results/func-annot/"$release".func.genes.tsv results/release/
```

Outputs in `results/func-annot/`:

- `$release.func.gff3` (= `$func_gff`): the release annotation, annotated
- `$release.func.submission.gff3`: the same, reduced to INSDC-safe attributes and databases
- `$release.func.tsv`: per transcript: what every source said, and what was used
- `$release.func.genes.tsv`: per gene: symbol, product, sources, collisions, AntiFam flags
  (symlinked into `results/release/`)
- `$release.func.report.txt`: the counts, per source and per decision

- Protein-coding genes:                       23590
- Genes with a symbol:                        14316 (60.7%)
- Genes with a product name:                  21615 (91.6%)
- Genes left as 'hypothetical protein':        1975 

# Render the Quarto docs

```bash
quarto render doc/methods.qmd
quarto render doc/results-informal.qmd
```
