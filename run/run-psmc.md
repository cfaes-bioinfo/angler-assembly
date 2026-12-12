# Runner document for the PSMC demographic history

Effective population size (Ne) through time,
inferred from the one sequenced individual with PSMC (Li & Durbin 2011).
PSMC uses the density of heterozygous sites along an unphased diploid consensus,
so no haplotype phasing is needed.
Only the 24 chromosome-scale contigs (12.1–36.4 Mb, 673.7 Mb) are used.
None has half the HiFi depth of the others,
so there is no sign of a heteromorphic sex chromosome to exclude.

## Variables

```bash
asm=results/release/Oacanthias_v1.0.fasta           # Release assembly
fq_filt=results/cutadapt/anglerfish.filt.fastq.gz   # Filtered HiFi reads
outdir=results/psmc
contigs="$outdir"/contigs.txt                       # Chromosome-scale contigs used
```

## 1. Map the HiFi reads to the release assembly

```bash
# Map, sort and index; also writes per-contig depth (coverage.tsv)
sbatch scripts/minimap-hifi.sh -i "$fq_filt" -r "$asm" -o "$outdir"/minimap
```

- 97.6% of reads mapped (primary).
  Mean depth on the 24 contigs is 55.2× (range 53.6–60.9×).

## 2. Call all sites per contig

`bcftools call -c` (the consensus caller) is used
because `vcfutils.pl vcf2fq` in step 3 reads the `FQ` and `MQ` fields that only `-c` writes.
All sites are output, so that `vcf2fq` can mask uncalled positions.

```bash
# Contigs of at least 1 Mb: the 24 chromosome-scale contigs
awk '$2 >= 1e6 {print $1}' "$asm".fai > "$contigs"

# Download the container first: jobs that pull it at the same time fail or crash
bash core-scripts/popgenom/bcftools-call.sh -v

# One job per contig; mpileup is single-threaded
while read -r contig; do
    sbatch --cpus-per-task=2 --mem=8G --time=12:00:00 --job-name=bcftools-"$contig" \
        core-scripts/popgenom/bcftools-call.sh \
        --ref_fasta "$asm" \
        --bam_dir "$outdir"/minimap \
        -o "$outdir"/vcf/"$contig".vcf.gz \
        --allsites \
        --consensus_caller \
        --opts_mpileup "-X pacbio-ccs -q 20 -Q 20 --regions $contig"
done < "$contigs"
```

## 3. Build the PSMC input

Sites with depth below 1/3 or above 2× the mean depth are masked
(PSMC README; Nadachowska-Brzyska et al. 2015).
The upper bound removes collapsed repeats, which give false heterozygous sites.
The lower bound of 18× is above the fixed minimum of 10 reads
that Nadachowska-Brzyska et al. (2016) recommend.
The consensus is binned in 50-bp bins, not PSMC's default of 100 bp.
PSMC only records whether a bin has at least one heterozygous site,
and with 0.8% heterozygosity, 42% of 100-bp bins have one (26% of 50-bp bins),
so that bins from old and very old segments are hard to tell apart.
For bootstrapping, the input is split into 5-Mb segments (the script's default);
`splitfa`'s own default (500,000 bins) would leave every contig unsplit.

```bash
# Length-weighted mean depth over the 24 contigs (columns 3 and 7: length and mean depth)
mean_depth=$(awk 'NR == FNR {keep[$1]; next}
                  $1 in keep {len += $3; sum += $3 * $7}
                  END {printf "%.1f", sum / len}' \
             "$contigs" "$outdir"/minimap/Oacanthias_v1.0.coverage.tsv)

min_depth=$(awk -v mean="$mean_depth" 'BEGIN {printf "%d", mean / 3}')
max_depth=$(awk -v mean="$mean_depth" 'BEGIN {printf "%d", mean * 2}')

# Per-contig VCFs, in contig order
sed "s|^|$outdir/vcf/|; s|$|.vcf.gz|" "$contigs" > "$outdir"/vcf-list.txt

# Diploid consensus, PSMC input, split input for bootstrapping, per-contig heterozygosity
sbatch scripts/psmc-input.sh \
    -i "$outdir"/vcf-list.txt \
    -o "$outdir"/input \
    --prefix angler \
    --min_depth "$min_depth" \
    --max_depth "$max_depth" \
    --bin_size 50
```

- Depth bounds 18× and 110× (mean 55.2×); 89% of sites called.
- Heterozygosity 0.80% (0.72–0.89% per contig; GenomeScope: 1.05%).

## 4. Run PSMC

One main run and 100 bootstrap replicates,
with the parameters of Li & Durbin (2011): `-N25 -t15 -r5 -p "4+25*2+4+6"`.

```bash
# Download the container first: jobs that pull it at the same time fail or crash
bash scripts/psmc.sh -v

# Main run
sbatch scripts/psmc.sh \
    -i "$outdir"/input/angler.psmcfa \
    -o "$outdir"/psmc

# Bootstrap replicates, each on the split input
for boot in $(seq -w 1 100); do
    sbatch scripts/psmc.sh \
        -i "$outdir"/input/angler.split.psmcfa \
        -o "$outdir"/psmc/bootstrap \
        --bootstrap \
        --prefix boot"$boot"
done
```

The default pattern fits one Ne to the first four atomic intervals,
which can produce a false recent peak followed by a collapse (Hilgers et al. 2025).
Following their recommendation, the runs are repeated with the first time window split
into two (`2+2+25*2+4+6`) and into four (`1+1+1+1+25*2+4+6`).

```bash
# Output dir name and -p pattern for each split of the first time window
declare -A split_patterns=(
    [psmc_split2]="2+2+25*2+4+6"
    [psmc_split4]="1+1+1+1+25*2+4+6"
)

for split_dir in "${!split_patterns[@]}"; do
    # Main run
    sbatch scripts/psmc.sh \
        -i "$outdir"/input/angler.psmcfa \
        -o "$outdir"/"$split_dir" \
        --pattern "${split_patterns[$split_dir]}"

    # Bootstrap replicates
    for boot in $(seq -w 1 100); do
        sbatch scripts/psmc.sh \
            -i "$outdir"/input/angler.split.psmcfa \
            -o "$outdir"/"$split_dir"/bootstrap \
            --pattern "${split_patterns[$split_dir]}" \
            --bootstrap \
            --prefix boot"$boot"
    done
done
```

## 5. Scale and plot

Neither the mutation rate nor the generation time is known for any anglerfish
(see `reports/psmc.qmd`).
The main mutation rate is 5 × 10⁻⁹ per bp per generation (stickleback pedigree estimates),
with 2 × 10⁻⁹ and 1 × 10⁻⁸ as alternatives.
Time is plotted in generations, and in years for generation times of 3, 5 and 11 years.

```bash
# Scale to generations, years and Ne, plot main run and bootstraps, check the PSMC fit criterion
Rscript scripts/psmc-plot.R \
    --main "$outdir"/psmc/angler.psmc \
    --boot_dir "$outdir"/psmc/bootstrap \
    --mu 5e-9 \
    --mu_alt 2e-9,1e-8 \
    --gen_times 3,5,11 \
    --pattern "4+25*2+4+6" \
    --bin_size 50 \
    -o "$outdir"/plot
```

All 28 free parameters pass the fit criterion (1,027–62,968 inferred recombinations each).

The same for the two split patterns, followed by a figure that compares the three patterns.

```bash
# Scale, plot and check the fit for each split pattern (array defined in step 4)
for split_dir in "${!split_patterns[@]}"; do
    Rscript scripts/psmc-plot.R \
        --main "$outdir"/"$split_dir"/angler.psmc \
        --boot_dir "$outdir"/"$split_dir"/bootstrap \
        --mu 5e-9 \
        --mu_alt 2e-9,1e-8 \
        --gen_times 3,5,11 \
        --pattern "${split_patterns[$split_dir]}" \
        --bin_size 50 \
        -o "$outdir"/plot_"${split_dir#psmc_}"
done

# Plot the three patterns, one panel each, without a reference line
Rscript scripts/psmc-compare.R \
    --history "$outdir"/plot/psmc-history.tsv,"$outdir"/plot_split2/psmc-history.tsv,"$outdir"/plot_split4/psmc-history.tsv \
    --labels "4+25*2+4+6 (default),2+2+25*2+4+6,1+1+1+1+25*2+4+6 (main results)" \
    --no_reference \
    -o "$outdir"/plot/psmc-pattern-comparison.png
```

All parameters pass the fit criterion with both split patterns.
Splitting the first window removes the jump from ~120K to ~710K Ne at ~25K generations
(μ = 5e-9), which appears only with the default pattern.
Instead, Ne declines gradually from ~810K (60K–80K generations) to ~50K
in the most recent interval.
Beyond ~60K generations, the three patterns differ by less than 1%.

## 6. Sensitivity to the bin size

The input and the default-pattern runs are repeated with 100-bp bins,
to show which parts of the curve depend on the bin size.

```bash
bin100_dir="$outdir"/bin100

# PSMC input with 100-bp bins (depth bounds from step 3)
sbatch scripts/psmc-input.sh \
    -i "$outdir"/vcf-list.txt \
    -o "$bin100_dir"/input \
    --prefix angler \
    --min_depth "$min_depth" \
    --max_depth "$max_depth" \
    --bin_size 100

# Main run
sbatch scripts/psmc.sh \
    -i "$bin100_dir"/input/angler.psmcfa \
    -o "$bin100_dir"/psmc

# Bootstrap replicates
for boot in $(seq -w 1 100); do
    sbatch scripts/psmc.sh \
        -i "$bin100_dir"/input/angler.split.psmcfa \
        -o "$bin100_dir"/psmc/bootstrap \
        --bootstrap \
        --prefix boot"$boot"
done

# Scale, plot and check the fit
Rscript scripts/psmc-plot.R \
    --main "$bin100_dir"/psmc/angler.psmc \
    --boot_dir "$bin100_dir"/psmc/bootstrap \
    --mu 5e-9 \
    --mu_alt 2e-9,1e-8 \
    --gen_times 3,5,11 \
    --pattern "4+25*2+4+6" \
    --bin_size 100 \
    -o "$bin100_dir"/plot

# Plot the two bin sizes (default pattern), one panel each, without a reference line
Rscript scripts/psmc-compare.R \
    --history "$outdir"/plot/psmc-history.tsv,"$bin100_dir"/plot/psmc-history.tsv \
    --labels "50 bp,100 bp" \
    --label_prefix "bin size " \
    --no_reference \
    -o "$outdir"/plot/psmc-binsize-comparison.png
```

All 28 parameters pass the fit criterion with 100-bp bins too.
The two bin sizes agree up to ~1.5M generations (μ = 5e-9),
including the minimum of ~170K Ne at ~1M generations.
Beyond that, the 50-bp run peaks at ~1.03M Ne around 3.5M generations,
while the 100-bp run stays at 210K–260K.
The bootstrap replicates are narrow around both curves,
so they do not show this uncertainty.
