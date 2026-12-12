#!/usr/bin/env bash
#SBATCH --account=PAS0471
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --mail-type=FAIL
#SBATCH --job-name=quartet-telomere
#SBATCH --output=slurm-%x-%j.out

# Strict Bash settings
set -euo pipefail

# ==============================================================================
#                          CONSTANTS AND DEFAULTS
# ==============================================================================
# Constants - generic
DESCRIPTION="Classify each contig as telomere-capped at both ends, one end, or neither, with quarTeT TeloExplorer"
SCRIPT_VERSION="2026-08-30"
SCRIPT_AUTHOR="Jelmer Poelstra"
REPO_URL=https://github.com/mcic-osu/mcic-scripts
FUNCTION_SCRIPT_URL=https://raw.githubusercontent.com/mcic-osu/mcic-scripts/main/dev/bash_functions.sh
TOOL_BINARY="quartet TeloExplorer"
TOOL_NAME=TeloExplorer
TOOL_DOCS=https://github.com/aaranyue/quarTeT
VERSION_COMMAND="quartet"

# Defaults - generic
env_type=conda                      # quarTeT is not on Bioconda/Seqera, so there is no container
container_url=
container_dir="$HOME/containers"
container_path=
conda_path=/fs/ess/PAS3293/jelmer/angler-genome/software/conda/quartet1.3.1

# Defaults - tool parameters
clade=animal                        # -c: 'animal' searches TTAGGG (the canonical vertebrate unit)
min_repeats=100                     # -m: TeloExplorer's own default
plot=false                          # Plotting needs R + RIdeogram, which the env does not have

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
  - TeloExplorer runs 'tidk explore' to find the repeat unit, and 'tidk search'
    with 10 kb windows. It sums the counts over the outer 15 windows at each end
    (or half the contig, with fewer than 30 windows), and calls an end telomeric
    when the larger of the forward and reverse strand counts is at least
    --min_repeats.

USAGE / EXAMPLE COMMANDS:
  - Basic usage example:
      sbatch $0 -i results/purge_dups/angler.purged.fasta -o results/quartet-telomere
  - For a plant genome (searches TTTAGGG):
      sbatch $0 -i results/asm.fasta -o results/quartet-telomere --clade plant

REQUIRED OPTIONS:
  -i/--infile         <file>  Input genome FASTA file
  -o/--outdir         <dir>   Output dir (will be created if needed)

OTHER KEY OPTIONS:
  --clade             <str>   'animal' (TTAGGG), 'plant' (TTTAGGG), or 'other'  [default: $clade]
                              ('other' takes the top 'tidk explore' motif)
  --min_repeats       <int>   Repeat copies in a terminal 150 kb needed to      [default: $min_repeats]
                              call an end telomeric ($TOOL_NAME's own default)
  --prefix            <str>   Output file prefix                                [default: input file basename]
  --plot                      Also draw the genome overview (needs R+RIdeogram) [default: $plot]
  --more_opts         <str>   Quoted string with one or more additional options
                              for $TOOL_NAME

OUTPUT:
  <outdir>/<prefix>.telo.info   - Header lines with the monomer and the
                                  both/one/none contig counts, then one row per
                                  contig: length, status ('both'/'left'/'right'/
                                  'no'), and the repeat count and strand per end
  <outdir>/tmp/                 - The 'tidk explore' and 'tidk search' output
                                  that TeloExplorer based its calls on

  Alongside the tool's own output, '<outdir>/logs' will contain:
    command.txt     - The command that was run, plus this script's Git commit
    versions.txt    - Versions of this script and of $TOOL_NAME
    shell_env.txt   - The shell environment (credential-like values redacted)
    conda_env.yml   - The Conda environment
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

SOFTWARE DOCUMENTATION:
  - $TOOL_DOCS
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
    function_script_path="$script_dir"/../core-scripts/dev/"$function_script_name"

    # Download the function script if needed, then source it
    if [[ -s "$function_script_path" ]]; then
        source "$function_script_path"
    else
        if [[ ! -s "$function_script_name" ]]; then
            echo "Can't find script with Bash functions ($function_script_name), downloading from GitHub..."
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

# Check if this is a SLURM job, then load the Bash functions
if [[ -z "${SLURM_JOB_ID:-}" ]]; then IS_SLURM=false; else IS_SLURM=true; fi
source_function_script "$IS_SLURM"

# Report clearly if this script exits with a non-zero status
trap report_on_exit EXIT

# ==============================================================================
#                          PARSE COMMAND-LINE ARGS
# ==============================================================================
# Initiate variables
version_only=false
infile=
outdir=
prefix=
more_opts=
threads=

# Parse command-line options
all_opts="$*"
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i | --infile )     check_val "$1" "${2:-}"; shift; infile=$1 ;;
        -o | --outdir )     check_val "$1" "${2:-}"; shift; outdir=$1 ;;
        --prefix )          check_val "$1" "${2:-}"; shift; prefix=$1 ;;
        --clade )           check_val "$1" "${2:-}"; shift; clade=$1 ;;
        --min_repeats )     check_val "$1" "${2:-}"; shift; min_repeats=$1 ;;
        --plot )            plot=true ;;
        --more_opts )       check_val "$1" "${2:-}" lax; shift; more_opts=$1 ;;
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

# Print version info and exit, if requested
if [[ "$version_only" == true ]]; then
    load_env
    print_version "$VERSION_COMMAND"
    exit 0
fi

# Check options provided to the script
[[ -z "$infile" ]] && die "No input file specified, do so with -i/--infile" "$all_opts"
[[ -z "$outdir" ]] && die "No output dir specified, do so with -o/--outdir" "$all_opts"
[[ ! -f "$infile" ]] && die "Input file $infile does not exist"
[[ ! "$min_repeats" =~ ^[0-9]+$ ]] && die "--min_repeats must be a non-negative integer, not '$min_repeats'"
[[ ! "$clade" =~ ^(animal|plant|other)$ ]] && die "--clade must be 'animal', 'plant' or 'other', not '$clade'"

# Infer the prefix from the input file if it was not given
[[ -z "$prefix" ]] && prefix=$(basename "$infile" | sed -E 's/\.(fa|fasta|fna)(\.gz)?$//')

# Warn if the output dir already holds results from a previous run
check_outdir "$outdir"

# NOTE: TeloExplorer has no output-dir option - it writes '<prefix>.telo.info'
#       and its 'tmp' working dir into the current dir. So the script cds into
#       the output dir before running it, and every path handed to the tool (or
#       used after the cd) has to be absolute.
infile=$(realpath "$infile")
outdir=$(realpath -m "$outdir")
LOG_DIR="$outdir"/logs
mkdir -p "$LOG_DIR"

# Define outputs
info_tsv="$outdir"/"$prefix".telo.info

# Record how this script was called
log_provenance "$LOG_DIR"

# ==============================================================================
#                         REPORT PARSED OPTIONS
# ==============================================================================
log_time "Starting script $SCRIPT_NAME, version $SCRIPT_VERSION"
echo "=========================================================================="
echo "All options passed to this script:        $all_opts"
echo "Working directory:                        $PWD"
echo
echo "Input file:                               $infile"
echo "Output dir:                               $outdir"
echo "Output prefix:                            $prefix"
echo "Clade (telomeric motif):                  $clade"
echo "Min. repeats to call an end telomeric:    $min_repeats"
echo "Draw the genome overview plot:            $plot"
echo "Temp dir (\$TMPDIR):                       ${TMPDIR:-<unset>}"
[[ -n $more_opts ]] && echo "Additional options for $TOOL_NAME:        $more_opts"
log_time "Listing the input file(s):"
ls -lh "$infile"
set_threads "$IS_SLURM"
[[ "$IS_SLURM" == true ]] && slurm_resources

# ==============================================================================
#                               RUN
# ==============================================================================
# Load the software environment
load_env

[[ "$plot" == false ]] && more_opts="$more_opts --noplot"

log_time "Running $TOOL_NAME..."
cd "$outdir"
eval runstats "$TOOL_BINARY" \
    -i "$(printf '%q' "$infile")" \
    -c "$clade" \
    -m "$min_repeats" \
    -p "$(printf '%q' "$prefix")" \
    $more_opts

[[ ! -s "$info_tsv" ]] &&
    die "$TOOL_NAME did not write $info_tsv - check the log above"

# ==============================================================================
#                               WRAP-UP
# ==============================================================================
log_time "Telomere status summary:"
awk '/^# Chrid/ { next } /^#/ { print }' "$info_tsv"

log_time "Contigs capped at both ends (telomere-to-telomere):"
awk -F'\t' '$0 !~ /^#/ && $3 == "both" { print "  " $1 }' "$info_tsv"

log_time "Listing files in the output dir:"
ls -lhd "$outdir"/* 2>/dev/null ||
    log_time "WARNING: No files found in the output dir $outdir"
final_reporting
