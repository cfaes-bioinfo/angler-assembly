#!/usr/bin/env bash
#SBATCH --account=PAS0471
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --mail-type=FAIL
#SBATCH --job-name=trna-counts-ref
#SBATCH --output=slurm-%x-%j.out

# Strict Bash settings
set -euo pipefail

# ==============================================================================
#                          CONSTANTS AND DEFAULTS
# ==============================================================================
# Constants - generic
DESCRIPTION="Get tRNA gene counts for reference genomes from GtRNAdb and NCBI RefSeq, to compare with the count for this genome"
SCRIPT_VERSION="2026-09-01"
SCRIPT_AUTHOR="Jelmer Poelstra"
REPO_URL=https://github.com/mcic-osu/mcic-scripts
FUNCTION_SCRIPT_URL=https://raw.githubusercontent.com/mcic-osu/mcic-scripts/main/dev/bash_functions.sh
TOOL_BINARY=wget
TOOL_NAME=wget
TOOL_DOCS="https://gtrnadb.ucsc.edu/docs/tRNAgene/ and https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/process/"
VERSION_COMMAND="$TOOL_BINARY --version | head -n 1"

# Defaults - generic
env_type=none                       # wget is in PATH everywhere; no container needed
conda_path=
container_url=
container_dir="$HOME/containers"
container_path=

# Defaults - tool parameters
gtrnadb_url=https://gtrnadb.ucsc.edu/genomes/eukaryota
ncbi_url=https://ftp.ncbi.nlm.nih.gov/genomes/all
# GtRNAdb genome codes: the teleosts in GtRNAdb, plus coelacanth as an outgroup.
# Takifugu, Oryzias and Gasterosteus are also this project's own outgroup proteomes
gtrnadb_genomes=Trubr3,Tnigr2,Onilo2,Olati3,Gacul1,Gmorh1,Dreri11,Lchal1
# RefSeq accessions: the two annotated Lophiiformes, i.e. the closest relatives
refseq_accs=GCF_040054535.1,GCF_040956055.2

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
  - GtRNAdb counts come from tRNAscan-SE 2.0 with EukHighConfidenceFilter, as in
    scripts/trnascan.sh, so they are directly comparable. RefSeq runs
    tRNAscan-SE without that filter but leaves out pseudogenes, so its counts
    fall between raw and high-confidence counts.
  - GtRNAdb calls the high-confidence table 'High confidence set' or 'High
    scoring set' on different pages; both are accepted.

USAGE / EXAMPLE COMMANDS:
  - Basic usage example:
      sbatch $0 -o results/trnascan/compare

REQUIRED OPTIONS:
  -o/--outdir         <dir>   Output dir (will be created if needed)

OTHER KEY OPTIONS:
  --gtrnadb_genomes   <str>   Comma-separated GtRNAdb genome codes            [default: $gtrnadb_genomes]
  --refseq_accs       <str>   Comma-separated RefSeq assembly accessions      [default: $refseq_accs]
  --gtrnadb_url       <str>   Base URL for GtRNAdb genome pages               [default: $gtrnadb_url]
  --ncbi_url          <str>   Base URL for the NCBI genomes FTP tree          [default: $ncbi_url]

OUTPUT:
  <outdir>/trna-counts-ref.tsv  - one row per reference genome, with the
                                  headline tRNA count, the counts removed by
                                  each filtering stage (GtRNAdb only), and the
                                  filter that produced the headline count
  Alongside that, '<outdir>/logs' will contain:
    command.txt     - The command that was run, plus this script's Git commit
    versions.txt    - Versions of this script and of $TOOL_NAME
    shell_env.txt   - The shell environment (credential-like values redacted)
    slurm-*.out     - A copy of the Slurm log (when run as a Slurm job)

UTILITY OPTIONS:
  --env_type          <str>   Software environment: 'conda', 'container'        [default: $env_type]
                              (Singularity/Apptainer), or 'none' (tool must
                              already be available in your PATH)
  --container_url     <str>   URL to download a container from                  [default (if any): ${container_url:-none}]
  --container_dir     <str>   Dir to download a container to                    [default: $container_dir]
  --container_path    <file>  Local container image file ('.sif') to use        [default (if any): ${container_path:-none}]
  --conda_path        <dir>   Full path to a Conda environment to use           [default (if any): ${conda_path:-none}]
  -h/--help                   Print this help message
  -v/--version                Print script and $TOOL_NAME versions

TOOL DOCUMENTATION:
  $TOOL_DOCS
"
}

# Function to source the script with Bash functions
source_function_script() {
    local is_slurm=${1:-false}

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
    # This script lives in <repo>/scripts/, and core-scripts is a sibling dir
    function_script_path="$script_dir"/../core-scripts/dev/"$function_script_name"

    # Download the function script if needed, then source it
    if [[ -s "$function_script_path" ]]; then
        source "$function_script_path"
    else
        if [[ ! -s "$function_script_name" ]]; then
            echo "Can't find script with Bash functions ($function_script_name), downloading from GitHub..."
            # Download to a temp file, then move into place, so that concurrent
            # jobs can never source a half-written file
            tmp_script=$(mktemp "$function_script_name".XXXXXX)
            if ! wget -q "$FUNCTION_SCRIPT_URL" -O "$tmp_script"; then
                rm -f "$tmp_script"
                echo "ERROR: Failed to download $FUNCTION_SCRIPT_URL" >&2
                exit 1
            fi
            mv -f "$tmp_script" "$function_script_name"
        fi
        source "$function_script_name"
    fi

    # Make sure the functions were really loaded
    if ! declare -F log_time check_val >/dev/null; then
        echo "ERROR: Sourced $function_script_name but its functions are missing" >&2
        echo "       (an outdated copy may be cached - try deleting it)" >&2
        exit 1
    fi
}

# Strip HTML tags and collapse all whitespace, so a table that is spread over
# many lines and cells becomes one line that can be matched with a single regex
html_to_text() {
    local html=$1
    sed -e 's/<[^>]*>/ /g' "$html" | tr -s ' \t\n' ' '
}

# Pull one integer out of the flattened page, given a regex for the label
# preceding it. Returns 'NA' when the label is absent (not every GtRNAdb genome
# has a tertiary filter row)
gtrnadb_count() {
    local txt=$1 label=$2
    local hit
    hit=$(grep -o -E "$label [0-9,]+" "$txt" || true)
    if [[ -z "$hit" ]]; then
        echo NA
    else
        echo "$hit" | awk 'NR == 1 { print $NF }' | tr -d ','
    fi
}

# ==============================================================================
#                          PARSE COMMAND-LINE ARGS
# ==============================================================================
# Check if this is a SLURM job, then load the Bash functions
if [[ -z "${SLURM_JOB_ID:-}" ]]; then IS_SLURM=false; else IS_SLURM=true; fi
source_function_script "$IS_SLURM"

# Report clearly if this script exits with a non-zero status
trap report_on_exit EXIT

# Initiate variables
version_only=false
outdir=
threads=

# Parse command-line options
all_opts="$*"
all_opts_q=$(printf '%q ' "$@")   # Shell-quoted, so it can be re-run exactly
while [[ $# -gt 0 ]]; do
    case "$1" in
        -o | --outdir )         check_val "$1" "${2:-}"; shift; outdir=$1 ;;
        --gtrnadb_genomes )     check_val "$1" "${2:-}"; shift; gtrnadb_genomes=$1 ;;
        --refseq_accs )         check_val "$1" "${2:-}"; shift; refseq_accs=$1 ;;
        --gtrnadb_url )         check_val "$1" "${2:-}"; shift; gtrnadb_url=$1 ;;
        --ncbi_url )            check_val "$1" "${2:-}"; shift; ncbi_url=$1 ;;
        --env_type )            check_val "$1" "${2:-}"; shift; env_type=$1 ;;
        --conda_path )          check_val "$1" "${2:-}"; shift; conda_path=$1 ;;
        --container_dir )       check_val "$1" "${2:-}"; shift; container_dir=$1 ;;
        --container_url )       check_val "$1" "${2:-}"; shift; container_url=$1 ;;
        --container_path )      check_val "$1" "${2:-}"; shift; container_path=$1 ;;
        -h | --help )           script_help; exit 0 ;;
        -v | --version )        version_only=true ;;
        * )                     die "Invalid option $1" "$all_opts" ;;
    esac
    shift
done

# ==============================================================================
#                          INFRASTRUCTURE SETUP
# ==============================================================================
# Load the software environment
load_env   # Note: reads the env_type/conda_path/container_* globals, takes no args
[[ "$version_only" == true ]] && print_version "$VERSION_COMMAND" && exit 0

# Check options provided to the script
[[ -z "$outdir" ]] && die "No output dir specified, do so with -o/--outdir" "$all_opts"

# Define outputs based on script parameters
mkdir -p "$outdir"
LOG_DIR=$(realpath -m "$outdir")/logs
mkdir -p "$LOG_DIR"
log_provenance "$LOG_DIR"

outfile="$outdir"/trna-counts-ref.tsv
tmpdir="$outdir"/tmp
mkdir -p "$tmpdir"

# ==============================================================================
#                         REPORT PARSED OPTIONS
# ==============================================================================
log_time "Starting script $SCRIPT_NAME, version $SCRIPT_VERSION"
echo "=========================================================================="
echo "All options passed to this script:        $all_opts"
echo "Working directory:                        $PWD"
echo
echo "Output dir:                               $outdir"
echo "Output table:                             $outfile"
echo "GtRNAdb genome codes:                     $gtrnadb_genomes"
echo "RefSeq accessions:                        $refseq_accs"
set_threads "$IS_SLURM"
[[ "$IS_SLURM" == true ]] && slurm_resources

# ==============================================================================
#                               RUN
# ==============================================================================
printf 'source\tspecies_assembly\tn_trna\tn_pseudo\tn_other_filtered\tn_total\tfilter\n' > "$outfile"

log_time "Collecting GtRNAdb high-confidence tRNA counts..."
for genome in ${gtrnadb_genomes//,/ }; do
    html="$tmpdir"/"$genome".html
    txt="$tmpdir"/"$genome".txt
    log_time "  $genome"
    wget -q -O "$html" "$gtrnadb_url"/"$genome"/ ||
        die "Failed to download the GtRNAdb page for $genome"
    html_to_text "$html" > "$txt"

    # The species and assembly sit between the page's 'Lowe Lab' banner and the
    # 'Summary' heading of the tRNA table
    species=$(awk 'match($0, /Lowe Lab [A-Z][a-z]+ [a-z]+ \([^)]*\)( \([^)]*\))? Summary/) {
                       print substr($0, RSTART + 9, RLENGTH - 9 - 8); exit }' "$txt")
    [[ -z "$species" ]] &&
        die "Could not parse a species name off the GtRNAdb page for $genome -
        the page layout has changed, so the counts below it cannot be trusted"

    hc=$(gtrnadb_count "$txt" "High (confidence|scoring) set")
    pseudo=$(gtrnadb_count "$txt" "Primary filter \([^)]*\)")
    sec=$(gtrnadb_count "$txt" "Secondary filter \([^)]*\)")
    ter=$(gtrnadb_count "$txt" "Tertiary filter \([^)]*\)")
    [[ "$hc" == NA ]] &&
        die "No high-confidence tRNA count found on the GtRNAdb page for $genome"

    printf 'GtRNAdb\t%s\t%s\t%s\t%s\t%s\tEukHighConfidenceFilter\n' \
        "$species" "$hc" "$pseudo" \
        "$(awk -v s="$sec" -v t="$ter" 'BEGIN { if (t == "NA") t = 0; print s + t }')" \
        "$(awk -v h="$hc" -v p="$pseudo" -v s="$sec" -v t="$ter" \
              'BEGIN { if (t == "NA") t = 0; print h + p + s + t }')" >> "$outfile"
done

log_time "Collecting RefSeq tRNA gene counts..."
for acc in ${refseq_accs//,/ }; do
    log_time "  $acc"
    # NCBI's FTP tree splits the accession's digits into three-digit dirs, and
    # the assembly dir name adds the assembly NAME, which has to be looked up
    digits=${acc#GCF_}; digits=${digits%%.*}
    acc_dir="$ncbi_url"/GCF/"${digits:0:3}"/"${digits:3:3}"/"${digits:6:3}"
    asm_dir=$(wget -q -O - "$acc_dir"/ |
        grep -o -E "$acc"'_[A-Za-z0-9._-]+/' | sort -u | awk 'NR == 1 { sub("/$", ""); print }')
    [[ -z "$asm_dir" ]] && die "No assembly dir found for $acc under $acc_dir"

    report="$tmpdir"/"$acc"_report.txt
    counts="$tmpdir"/"$acc"_feature_count.txt
    wget -q -O "$report" "$acc_dir"/"$asm_dir"/"$asm_dir"_assembly_report.txt ||
        die "Failed to download the assembly report for $acc"
    wget -q -O "$counts" "$acc_dir"/"$asm_dir"/"$asm_dir"_feature_count.txt ||
        die "Failed to download the feature counts for $acc"

    species=$(awk -F': +' '/^# Organism name:/ { print $2; exit }' "$report")

    # Rows are per assembly unit as well as for the whole assembly. Prefer the
    # whole-assembly row ('all'), which is absent for single-unit assemblies
    n_trna=$(awk -F'\t' '$1 == "gene" && $2 == "tRNA" && $5 == "all" { print $6; exit }' "$counts")
    [[ -z "$n_trna" ]] &&
        n_trna=$(awk -F'\t' '$1 == "gene" && $2 == "tRNA" && $5 == "Primary Assembly" { print $6; exit }' "$counts")
    [[ -z "$n_trna" ]] && die "No 'gene / tRNA' row found in the feature counts for $acc"

    printf 'RefSeq\t%s (%s)\t%s\tNA\tNA\tNA\tnone (tRNAscan-SE pseudogene calls excluded)\n' \
        "$species" "$acc" "$n_trna" >> "$outfile"
done

rm -rf "$tmpdir"

# ==============================================================================
#                               WRAP-UP
# ==============================================================================
log_time "The reference tRNA counts:"
column -t -s $'\t' "$outfile"

log_time "Listing files in the output dir:"
ls -lhd "$(realpath "$outdir")"/* 2>/dev/null ||
    log_time "WARNING: No files found in the output dir $outdir"
final_reporting   # Note: reads the LOG_DIR global, takes no args
