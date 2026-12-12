#!/usr/bin/env bash
#SBATCH --account=PAS0471
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --mail-type=FAIL
#SBATCH --job-name=psmc-input
#SBATCH --output=slurm-%x-%j.out

# Strict Bash settings
set -euo pipefail

# ==============================================================================
#                          CONSTANTS AND DEFAULTS
# ==============================================================================
# Constants - generic
DESCRIPTION="Build PSMC input from all-sites VCFs ('bcftools call -c'): a diploid consensus FASTQ (vcfutils.pl vcf2fq), the binned PSMC input (fq2psmcfa), and its split version for bootstrapping (splitfa)"
SCRIPT_VERSION="2026-12-11"
SCRIPT_AUTHOR="Jelmer Poelstra"
REPO_URL=https://github.com/mcic-osu/mcic-scripts
FUNCTION_SCRIPT_URL=https://raw.githubusercontent.com/mcic-osu/mcic-scripts/main/dev/bash_functions.sh
TOOL_BINARY=bcftools
TOOL_NAME="bcftools + PSMC utilities"
TOOL_DOCS="https://github.com/lh3/psmc | https://samtools.github.io/bcftools/bcftools.html"
VERSION_COMMAND="$TOOL_BINARY --version"

# Defaults - generic
env_type=container          # 'conda' / 'container' / 'none'
container_url=oras://community.wave.seqera.io/library/bcftools_psmc:2f6efd3d0841c4f8
container_dir="$HOME/containers" # Where to download a container to (if needed)
container_path=             # Full path to a pre-downloaded container image
conda_path=

# Defaults - tool parameters
prefix=                     # Output file prefix (default: basename of the VCF list, without extension)
min_depth=                  # vcf2fq -d: minimum read depth (required)
max_depth=                  # vcf2fq -D: maximum read depth (required)
min_mapq=20                 # vcf2fq -Q: minimum RMS mapping quality
min_qual=20                 # fq2psmcfa -q: minimum consensus quality
bin_size=100                # fq2psmcfa -s: bin size in bp
split_bp=5000000            # splitfa segment size in bp (converted to bins)

# ==============================================================================
#                                   FUNCTIONS
# ==============================================================================
script_help() {
    echo -e "
                        $0
    v. $SCRIPT_VERSION by $SCRIPT_AUTHOR, $REPO_URL
            =================================================

DESCRIPTION:
$DESCRIPTION

NOTES:
  - The VCFs must contain all sites (not just variants) and be produced by the
    consensus caller ('bcftools call -c'): vcf2fq reads the INFO/FQ and INFO/MQ
    fields that only '-c' writes. With '-m' output, every base is masked.
  - The VCFs are concatenated in the order of the list file.
  - A common choice for the depth bounds is 1/3x and 2x the mean depth
    (PSMC README; Nadachowska-Brzyska et al. 2015).

USAGE / EXAMPLE COMMANDS:
  - Basic usage:
      sbatch $0 -i results/psmc/vcf-list.txt -o results/psmc/input --min_depth 18 --max_depth 110

REQUIRED OPTIONS:
  -i/--vcf_list       <file>  Text file with one VCF path per line
  -o/--outdir         <dir>   Output dir (will be created if needed)
  --min_depth         <int>   Minimum read depth for a called site ('vcf2fq -d')
  --max_depth         <int>   Maximum read depth for a called site ('vcf2fq -D')

OTHER KEY OPTIONS:
  --prefix            <str>   Output file prefix                                [default: basename of --vcf_list]
  --min_mapq          <int>   Minimum RMS mapping quality ('vcf2fq -Q')         [default: $min_mapq]
  --min_qual          <int>   Minimum consensus quality ('fq2psmcfa -q')        [default: $min_qual]
  --bin_size          <int>   Bin size in bp ('fq2psmcfa -s'); use the same     [default: $bin_size]
                                value when scaling the PSMC output
  --split_bp          <int>   Segment size for splitfa, in bp                   [default: $split_bp]
                                (splitfa's own default, 500,000 bins = 50 Mb with
                                100-bp bins, leaves sequences < 75 Mb unsplit)

OUTPUT:
  <outdir>/<prefix>.fq.gz           - Diploid consensus (lowercase = masked)
  <outdir>/<prefix>.psmcfa          - PSMC input (bins: T = no het site,
                                      K = >=1 het site, N = masked)
  <outdir>/<prefix>.split.psmcfa    - Split PSMC input, for bootstrap runs
  <outdir>/<prefix>.het.tsv         - Per-contig called sites and heterozygosity
  Alongside those, '<outdir>/logs' will contain:
    command.txt     - The command that was run, plus this script's Git commit
    versions.txt    - Versions of this script and of $TOOL_NAME
    shell_env.txt   - The shell environment (credential-like values redacted)
    slurm-*.out     - A copy of the Slurm log (when run as a Slurm job)

UTILITY OPTIONS:
  --env_type          <str>   Software environment: 'conda', 'container'        [default: $env_type]
                              (Singularity/Apptainer), or 'none' (tool must
                              already be available in your PATH)
  --container_url     <str>   URL/URI to download a container from              [default: ${container_url:-none}]
  --container_dir     <str>   Dir to download a container to                    [default: $container_dir]
  --container_path    <file>  Local container image file ('.sif') to use        [default: ${container_path:-none}]
  --conda_path        <dir>   Full path to a Conda environment to use           [default: ${conda_path:-none}]
  -h/--help                   Print this help message
  -v/--version                Print script and $TOOL_NAME versions

TOOL DOCUMENTATION: $TOOL_DOCS
"
}

# Function to source the script with Bash functions
source_function_script() {
    # NOTE: the argument is optional - some call sites pass none and rely on
    #       the IS_SLURM global instead
    local is_slurm=${1:-${IS_SLURM:-false}} candidate

    # Determine the location of this script, and based on that, the function script
    # NOTE: Slurm runs a submitted (sbatch) script from a copy named 'slurm_script', so
    #       only then do we need to ask Slurm for the original path. In an interactive
    #       job (SLURM_JOB_ID is set, too) $0 is already the real path.
    if [[ "$is_slurm" == true && "$(basename "$0")" == slurm_script ]]; then
        script_path=$(scontrol show job "$SLURM_JOB_ID" | awk '/Command=/ {print $1}' | sed 's/Command=//')
        script_dir=$(dirname "$script_path")
        SCRIPT_NAME=$(basename "$script_path")
    else
        script_dir="$( cd -- "$(dirname "$0")" >/dev/null 2>&1 ; pwd -P )"
        SCRIPT_NAME=$(basename "$0")
    fi
    function_script_name="$(basename "$FUNCTION_SCRIPT_URL")"

    # Look for a local copy first, in order of preference, and only download as a
    # last resort: the download writes into the working dir, which many jobs share
    for candidate in "$script_dir"/../dev/"$function_script_name" \
                     "$script_dir"/../core-scripts/dev/"$function_script_name" \
                     "$function_script_name"; do
        if [[ -s "$candidate" ]]; then
            source "$candidate"
            check_functions_loaded
            return 0
        fi
    done

    # Download to a temp file, then move into place, so that concurrent jobs
    # can never source a half-written file
    echo "Can't find script with Bash functions ($function_script_name), downloading from GitHub..."
    tmp_script=$(mktemp "$function_script_name".XXXXXX)
    if ! wget -q "$FUNCTION_SCRIPT_URL" -O "$tmp_script"; then
        rm -f "$tmp_script"
        echo "ERROR: Failed to download $FUNCTION_SCRIPT_URL" >&2
        exit 1
    fi
    mv -f "$tmp_script" "$function_script_name"
    source "$function_script_name"
    check_functions_loaded
}

# Make sure the function script really provided the functions we rely on
check_functions_loaded() {
    if ! declare -F log_time check_val die load_env >/dev/null; then
        echo "ERROR: Sourced $function_script_name but its functions are missing" >&2
        echo "       (an outdated or truncated copy may be in the way - try deleting it)" >&2
        exit 1
    fi
}

# Check if this is a SLURM job, then load the Bash functions
if [[ -z "${SLURM_JOB_ID:-}" ]]; then IS_SLURM=false; else IS_SLURM=true; fi
source_function_script "$IS_SLURM"

# Report clearly if this script exits with a non-zero status
trap report_on_exit EXIT

# ==============================================================================
#                          PARSE COMMAND-LINE ARGS
# ==============================================================================
# Initiate variables
version_only=false  # When true, just print tool & script version info and exit
vcf_list=
outdir=
threads=

# Parse command-line options
all_opts="$*"
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i | --vcf_list )   check_val "$1" "${2:-}"; shift; vcf_list=$1 ;;
        -o | --outdir )     check_val "$1" "${2:-}"; shift; outdir=$1 ;;
        --prefix )          check_val "$1" "${2:-}"; shift; prefix=$1 ;;
        --min_depth )       check_val "$1" "${2:-}"; shift; min_depth=$1 ;;
        --max_depth )       check_val "$1" "${2:-}"; shift; max_depth=$1 ;;
        --min_mapq )        check_val "$1" "${2:-}"; shift; min_mapq=$1 ;;
        --min_qual )        check_val "$1" "${2:-}"; shift; min_qual=$1 ;;
        --bin_size )        check_val "$1" "${2:-}"; shift; bin_size=$1 ;;
        --split_bp )        check_val "$1" "${2:-}"; shift; split_bp=$1 ;;
        --env_type )        check_val "$1" "${2:-}"; shift; env_type=$1 ;;
        --conda_path )      check_val "$1" "${2:-}"; shift; conda_path=$1 ;;
        --container_dir )   check_val "$1" "${2:-}"; shift; container_dir=$1 ;;
        --container_url )   check_val "$1" "${2:-}"; shift; container_url=$1 ;;
        --container_path )  check_val "$1" "${2:-}"; shift; container_path=$1 ;;
        -h | --help )       script_help; exit 0 ;;
        -v | --version)     version_only=true ;;
        * )                 die "Invalid option $1" "$all_opts" ;;
    esac
    shift
done

# ==============================================================================
#                          INFRASTRUCTURE SETUP
# ==============================================================================
# Check software env
[[ -z "$TOOL_BINARY" ]] && die "TOOL_BINARY has not been set in this script"
[[ "$env_type" == "conda" && -z "$conda_path" ]] &&
    die "No Conda env: set 'conda_path' in this script or use --conda_path" "$all_opts"
[[ "$env_type" == "container" && -z "$container_url" && -z "$container_path" ]] &&
    die "No container: set 'container_url' in this script or use --container_url/--container_path" "$all_opts"

# Print version info and exit, if requested (this needs the software env loaded)
if [[ "$version_only" == true ]]; then
    load_env
    print_version "$VERSION_COMMAND"
    exit 0
fi

# Check options provided to the script
[[ -z "$vcf_list" ]] && die "No VCF list specified, do so with -i/--vcf_list" "$all_opts"
[[ -z "$outdir" ]] && die "No output dir specified, do so with -o/--outdir" "$all_opts"
[[ -z "$min_depth" ]] && die "No minimum depth specified, do so with --min_depth" "$all_opts"
[[ -z "$max_depth" ]] && die "No maximum depth specified, do so with --max_depth" "$all_opts"
[[ ! -f "$vcf_list" ]] && die "VCF list $vcf_list does not exist"
while read -r vcf; do
    [[ ! -f "$vcf" ]] && die "VCF $vcf (listed in $vcf_list) does not exist"
done < "$vcf_list"

# Warn if the output dir already holds results from a previous run
check_outdir "$outdir"

# Define outputs based on script parameters
[[ -z "$prefix" ]] && prefix=$(basename "${vcf_list%.*}")
split_size=$(( split_bp / bin_size ))   # splitfa segment size in bins
fq_out="$outdir"/"$prefix".fq.gz
psmcfa_out="$outdir"/"$prefix".psmcfa
split_out="$outdir"/"$prefix".split.psmcfa
het_out="$outdir"/"$prefix".het.tsv
LOG_DIR=$(realpath -m "$outdir")/logs
mkdir -p "$LOG_DIR"

# Record how this script was called (and, under Slurm, which job ran it)
log_provenance "$LOG_DIR"

# ==============================================================================
#                         REPORT PARSED OPTIONS
# ==============================================================================
log_time "Starting script $SCRIPT_NAME, version $SCRIPT_VERSION"
echo "=========================================================================="
echo "All options passed to this script:        $all_opts"
echo "Working directory:                        $PWD"
echo
echo "VCF list:                                 $vcf_list"
echo "Number of VCFs:                           $(wc -l < "$vcf_list")"
echo "Output dir:                               $outdir"
echo "Output prefix:                            $prefix"
echo "Min. / max. depth (vcf2fq -d / -D):       $min_depth / $max_depth"
echo "Min. RMS mapping quality (vcf2fq -Q):     $min_mapq"
echo "Min. consensus quality (fq2psmcfa -q):    $min_qual"
echo "Bin size (fq2psmcfa -s):                  $bin_size"
echo "splitfa segment size:                     $split_bp bp = $split_size bins"
set_threads "$IS_SLURM"
[[ "$IS_SLURM" == true ]] && slurm_resources

# ==============================================================================
#                               RUN
# ==============================================================================
# Load the software environment
load_env

# load_env has already put the container call in front of TOOL_BINARY (bcftools),
# so only the other tools need CONTAINER_PREFIX added by hand.
VCFUTILS="${CONTAINER_PREFIX:-} vcfutils.pl"
FQ2PSMCFA="${CONTAINER_PREFIX:-} fq2psmcfa"
SPLITFA="${CONTAINER_PREFIX:-} splitfa"

# Concatenate the per-contig VCFs and build the diploid consensus:
# uppercase = called, IUPAC code = heterozygous, lowercase = masked by depth/MQ
log_time "Running bcftools concat | vcfutils.pl vcf2fq..."
runstats bash -o pipefail -c "
    $TOOL_BINARY concat --file-list '$vcf_list' --output-type v |
        $VCFUTILS vcf2fq -d '$min_depth' -D '$max_depth' -Q '$min_mapq' |
        gzip > '$fq_out'
"

# Bin the consensus into windows of bin_size bp
log_time "Running fq2psmcfa..."
runstats $FQ2PSMCFA -q "$min_qual" -s "$bin_size" "$fq_out" > "$psmcfa_out"

# Split the PSMC input into segments that 'psmc -b' resamples
# (splitfa counts in bins, not bp)
log_time "Running splitfa..."
runstats $SPLITFA "$psmcfa_out" "$split_size" > "$split_out"
log_time "Number of segments for bootstrapping: $(grep -c '^>' "$split_out")"

# Per-contig called sites and heterozygosity from the consensus FASTQ.
# vcf2fq wraps sequence and quality lines, so records are parsed by length:
# after the header, sequence lines are read up to the + line, and then
# quality lines are skipped until they add up to the sequence length
# (quality lines can start with @ or +, so those cannot be used as markers).
log_time "Summarizing per-contig heterozygosity..."
zcat "$fq_out" | awk -v OFS="\t" '
    BEGIN { print "contig", "length", "n_called", "n_het", "het_rate", "frac_called" }
    # Header line: start a new record
    state == "" && /^@/ {
        contig = substr($1, 2); seq_len = 0; n_called = 0; n_het = 0
        state = "seq"; next
    }
    # End of the sequence lines: report the contig, then skip its quality lines
    state == "seq" && /^\+/ {
        printf "%s\t%d\t%d\t%d\t%.6f\t%.4f\n", contig, seq_len, n_called, n_het,
            (n_called > 0 ? n_het / n_called : 0), n_called / seq_len
        qual_len = 0; state = "qual"; next
    }
    # Sequence line: uppercase bases are called sites, uppercase IUPAC codes are hets
    state == "seq" {
        seq_len += length($0)
        n_called += gsub(/[ACGTMRWSYK]/, "&")
        n_het += gsub(/[MRWSYK]/, "&")
        next
    }
    # Quality line: when all quality characters are read, expect a new header
    state == "qual" {
        qual_len += length($0)
        if (qual_len >= seq_len) state = ""
    }
' > "$het_out"

# Genome-wide summary of the bins in the PSMC input
log_time "Genome-wide bin counts in the PSMC input (T = homozygous, K = heterozygous, N = masked):"
awk '!/^>/' "$psmcfa_out" | fold -w 1 | sort | uniq -c

# ==============================================================================
#                               WRAP-UP
# ==============================================================================
log_time "Genome-wide heterozygosity (het sites / called sites):"
awk 'NR > 1 { called += $3; het += $4 } END { printf "%d / %d = %.6f\n", het, called, het / called }' "$het_out"
log_time "Listing files in the output dir:"
ls -lhd "$(realpath "$outdir")"/* 2>/dev/null ||
    log_time "WARNING: No files found in the output dir $outdir"
final_reporting
