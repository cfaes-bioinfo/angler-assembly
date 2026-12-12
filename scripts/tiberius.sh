#!/usr/bin/env bash
#SBATCH --account=PAS0471
#SBATCH --clusters=ascend
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=tiberius
#SBATCH --output=slurm-%x-%j.out

# NOTE: --clusters=ascend (not Pitzer). larsgabriel23/tiberius:2.0.7 is built on
#       nvcr.io/nvidia/tensorflow:25.02-tf2-py3, which dropped Volta support as of
#       NGC 25.01 - Pitzer's GPU partitions are all V100/V100-32g (compute
#       capability 7.0), so every RUN_TIBERIUS task failed there with
#       CUDA_ERROR_NO_BINARY_FOR_GPU (job 51763959, all 20 chunks, 10+ nodes).
#       Ascend has A100s (compute capability 8.0), which this container needs;
#       Cardinal (H100) would also work but many of its GPU partitions are
#       PI-condo-restricted, so ascend's more general-access A100s were picked.
#       Both are standard x86_64 (verified), same as the Conda env below.
#       /fs/ess and /fs/scratch are shared across OSC clusters, so paths and
#       the already-pulled Singularity image cache carry over unchanged - see
#       config/tiberius.config.

# Strict Bash settings
set -euo pipefail

# ==============================================================================
#                          CONSTANTS AND DEFAULTS
# ==============================================================================
# Constants - generic
DESCRIPTION="Annotate protein-coding genes with the Tiberius evidence pipeline
(deep-learning ab initio prediction combined with protein evidence)"
SCRIPT_VERSION="2026-08-24"
SCRIPT_AUTHOR="Jelmer Poelstra"
REPO_URL=https://github.com/mcic-osu/mcic-scripts
FUNCTION_SCRIPT_URL=https://raw.githubusercontent.com/mcic-osu/mcic-scripts/main/dev/bash_functions.sh
TOOL_BINARY=tiberius.py
TOOL_NAME="Tiberius evidence pipeline"
TOOL_DOCS=https://github.com/Gaius-Augustus/Tiberius
VERSION_COMMAND="python3 -m pip show tiberius"

# Defaults - generic
# NOTE: Tiberius' evidence mode is a Nextflow pipeline, and its launcher
#       ('tiberius.py') has to run on the host. So this script uses a Conda env
#       rather than a container. The pipeline's own
#       processes DO run in the Tiberius Singularity image, which Nextflow pulls.
env_type=conda
conda_path=/fs/ess/PAS3293/jelmer/angler-genome/software/conda/tiberius2.0.7
container_dir=                                       # Set from --work_dir below (Nextflow's image cache)

# Constants - tool parameters
#  The pipeline aligns the donor proteomes with miniprot, scores and filters the
#  alignments with miniprot_boundary_scorer/miniprothint into high-confidence
#  gene structures, runs Tiberius on genome chunks in parallel on GPUs, and
#  merges the two. RNA-seq is optional and we have none - proteins are the only
#  evidence. Nothing here needs a soft-masked genome.

# Defaults - tool parameters
tiberius_repo=/fs/ess/PAS3293/jelmer/angler-genome/software/Tiberius
params_yaml=config/tiberius-params.yml
nf_config=config/tiberius.config
osc_account=PAS0471
[[ -n "${SLURM_JOB_ACCOUNT:-}" ]] && osc_account=$(echo "$SLURM_JOB_ACCOUNT" | tr "[:lower:]" "[:upper:]")
work_dir=/fs/scratch/"$osc_account"/$USER/tiberius    # NOTE: no scratch dir exists for PAS3293
weights_dir=/fs/scratch/"$osc_account"/$USER/tiberius-model-weights
resume=true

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
  - Runs the Tiberius Nextflow evidence pipeline: donor proteins are aligned
    with miniprot and turned into gene structures, Tiberius predicts genes on
    genome chunks on GPUs, and the two sets are merged.
  - Needs GPUs with compute capability >= 8.0 (A100 or newer), so at OSC, run
    it on Ascend rather than Pitzer.
  - Needs a local clone of the Tiberius repo (--tiberius_repo), a Conda env with
    the 'tiberius' package and Nextflow (--conda_path), and the donor proteomes
    in one FASTA file.
  - The script sets Nextflow's Singularity cache dir to scratch, exports
    TIBERIUS_WEIGHTS_DIR (config/tiberius.config mounts it over the container's
    read-only model weights dir), and resumes by default.

USAGE / EXAMPLE COMMANDS:
  - Basic usage:
      sbatch $0 -i results/purge_dups/angler.purged.fasta -o results/tiberius
  - Use a different params file, and don't resume a previous run:
      sbatch $0 -i ... -o ... --params_yaml ... --no_resume
  - Pass extra arguments through to Nextflow (note the quoting):
      sbatch $0 -i ... -o ... --more_opts \"-dump-hashes\"

REQUIRED OPTIONS:
  -i/--infile         <file>  Input assembly nucleotide FASTA (need not be masked)
  -o/--outdir         <dir>   Output dir (will be created if needed)

OTHER KEY OPTIONS:
  --params_yaml       <file>  Pipeline params file                              [default: $params_yaml]
  --nf_config         <file>  Nextflow config for this cluster                  [default: $nf_config]
  --tiberius_repo     <dir>   Local clone of the Tiberius repo                  [default: $tiberius_repo]
  --work_dir          <dir>   Nextflow work dir (use scratch)                   [default: $work_dir]
  --weights_dir       <dir>   Writable dir to cache Tiberius model weights in   [default: $weights_dir]
  --no_resume                 Start from scratch rather than resuming           [default: resume]
  --more_opts         <str>   Quoted string with extra arguments for Nextflow

OUTPUT:
  <outdir>/tiberius.gff3      - Final merged gene set
  <outdir>/                   - Also holds the hint files, the evidence-only
                                'training.gff', and Nextflow's timeline/trace/report
  Alongside those, '<outdir>/logs' will contain:
    command.txt     - The command that was run, plus this script's Git commit
    versions.txt    - Versions of this script and of $TOOL_NAME
    shell_env.txt   - The shell environment (credential-like values redacted)
    slurm-*.out     - A copy of the Slurm log (when run as a Slurm job)

UTILITY OPTIONS:
  --conda_path        <dir>   Full path to a Conda environment to use           [default: ${conda_path:-none}]
  -h/--help                   Print this help message
  -v/--version                Print script and $TOOL_NAME versions

TOOL DOCUMENTATION: $TOOL_DOCS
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
more_opts=
threads=

# Parse command-line options
all_opts="$*"
all_opts_q=$(printf '%q ' "$@")   # Shell-quoted, so it can be re-run exactly
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i | --infile )     check_val "$1" "${2:-}"; shift; infile=$1 ;;
        -o | --outdir )     check_val "$1" "${2:-}"; shift; outdir=$1 ;;
        --params_yaml )     check_val "$1" "${2:-}"; shift; params_yaml=$1 ;;
        --nf_config )       check_val "$1" "${2:-}"; shift; nf_config=$1 ;;
        --tiberius_repo )   check_val "$1" "${2:-}"; shift; tiberius_repo=$1 ;;
        --work_dir )        check_val "$1" "${2:-}"; shift; work_dir=$1 ;;
        --weights_dir )     check_val "$1" "${2:-}"; shift; weights_dir=$1 ;;
        --no_resume )       resume=false ;;
        --more_opts )       check_val "$1" "${2:-}" lax; shift; more_opts=$1 ;;
        --conda_path )      check_val "$1" "${2:-}"; shift; conda_path=$1 ;;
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
[[ -z "$conda_path" ]] &&
    die "No Conda env: set 'conda_path' in this script or use --conda_path" "$all_opts"

# Print version info and exit, if requested (this needs the software env loaded)
if [[ "$version_only" == true ]]; then
    load_env
    print_version "$VERSION_COMMAND"
    exit 0
fi

# Check options provided to the script
[[ -z "$infile" ]] && die "No input file specified, do so with -i/--infile" "$all_opts"
[[ -z "$outdir" ]] && die "No output dir specified, do so with -o/--outdir" "$all_opts"
[[ ! -f "$infile" ]] && die "Input file $infile does not exist"
[[ ! -f "$params_yaml" ]] && die "Params file $params_yaml does not exist"
[[ ! -f "$nf_config" ]] && die "Nextflow config $nf_config does not exist"
[[ ! -d "$tiberius_repo" ]] &&
    die "Tiberius repo clone $tiberius_repo does not exist"
[[ ! -f "$tiberius_repo/tiberius.py" ]] &&
    die "No 'tiberius.py' in $tiberius_repo - is that really a Tiberius clone?"
[[ ! -f "$tiberius_repo/tiberius/main.nf" ]] &&
    die "No pipeline entry point at $tiberius_repo/tiberius/main.nf - update the clone"

# Fail now if the donor proteomes named in the params file are not there yet,
# rather than after Nextflow has already started up
missing_prot=$(awk '/^proteins:/ {p=1; next} /^[^ -]/ {p=0} p && /^ *- / {gsub(/^ *- */, ""); print}' \
               "$params_yaml" | while read -r f; do [[ -f "$f" ]] || echo "$f"; done)
[[ -n "$missing_prot" ]] &&
    die "Protein FASTA(s) listed in $params_yaml not found: $missing_prot (run step D1 first)"

# Warn if the output dir already holds results from a previous run
check_outdir "$outdir"

# Define outputs based on script parameters
# NOTE: LOG_DIR is made absolute so that log paths keep resolving if the
#       script (or the tool) changes the working dir later on
LOG_DIR=$(realpath -m "$outdir")/logs
mkdir -p "$LOG_DIR" "$work_dir" "$weights_dir"
GFF_OUT="$outdir"/tiberius.gff3
resume_opt= && [[ "$resume" == true ]] && resume_opt="--resume"

# Nextflow environment:
#  - Cache Singularity images on scratch, so they are pulled once and don't fill $HOME
#  - Cap the memory of the Nextflow head process (it only orchestrates) - but note
#    that the head process itself also pulls/builds the Singularity image on first
#    run, and larsgabriel23/tiberius is heavy (TensorFlow/gRPC/Abseil .so files);
#    that build needs headroom well above NXF_OPTS' 4g JVM cap, hence this script's
#    --mem=32G (8G OOM-killed the build in job 51762684)
#  - TIBERIUS_WEIGHTS_DIR is read by config/tiberius.config, which bind-mounts it
#    over the container's read-only /opt/Tiberius/model_weights
#  - NXF_CACHE_DIR gives this pipeline its own session/cache dir instead of the
#    repo root's default '.nextflow/' - other Nextflow pipelines (e.g. asmqc)
#    launch from that same root, and a bare '-resume' otherwise grabs whichever
#    session is most recent there, colliding with an unrelated, possibly still
#    running, pipeline
#  - NXF_LOG_FILE keeps the .nextflow.log rotation out of the project root
#    (tiberius.py's launcher never changes its working dir, so without this
#    Nextflow writes .nextflow.log/.1/.2/... into wherever this script runs from)
container_dir="$work_dir"/containers
export NXF_SINGULARITY_CACHEDIR="$container_dir"
export NXF_OPTS='-Xms1g -Xmx4g'
export NXF_CACHE_DIR="$work_dir"/.nextflow
export NXF_LOG_FILE="$LOG_DIR"/.nextflow.log
export TIBERIUS_WEIGHTS_DIR=$(realpath "$weights_dir")
export OSC_ACCOUNT="$osc_account"
mkdir -p "$NXF_SINGULARITY_CACHEDIR" "$NXF_CACHE_DIR"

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
echo "Input assembly:                           $infile"
echo "Output dir:                               $outdir"
echo "Params file:                              $params_yaml"
echo "Nextflow config:                          $nf_config"
echo "Tiberius repo clone:                      $tiberius_repo"
echo "Nextflow work dir:                        $work_dir"
echo "Singularity image cache:                  $container_dir"
echo "Model-weights dir (bind-mounted):         $TIBERIUS_WEIGHTS_DIR"
echo "OSC account for pipeline jobs:            $osc_account"
echo "Resume a previous run:                    $resume"
echo "Temp dir (\$TMPDIR):                       ${TMPDIR:-<unset>}"
[[ -n $more_opts ]] && echo "Additional arguments for Nextflow:        $more_opts"
log_time "Listing the input file(s):"
ls -lh "$infile"
log_time "Protein evidence listed in $params_yaml:"
grep -A5 '^proteins:' "$params_yaml" | grep '^ *- ' | sed 's/^ *- */  /' | xargs -r ls -lh
set_threads "$IS_SLURM"
[[ "$IS_SLURM" == true ]] && slurm_resources

# ==============================================================================
#                               RUN
# ==============================================================================
# Load the software environment
load_env

# Run the pipeline
# NOTE: this job is only the Nextflow head process - it stays mostly idle while
#       the actual work runs as separate Slurm jobs that Nextflow submits.
log_time "Running the $TOOL_NAME..."
eval runstats python3 "$tiberius_repo"/"$TOOL_BINARY" \
    --params_yaml "$params_yaml" \
    --nf_config "$(realpath "$nf_config")" \
    --genome "$(realpath "$infile")" \
    --outdir "$(realpath -m "$outdir")" \
    --work_dir "$work_dir" \
    $resume_opt \
    $more_opts

# ==============================================================================
#                               WRAP-UP
# ==============================================================================
# Report the headline numbers. For calibration: the closest annotated relative,
# Antennarius striatus (GCF_040054535.1), has 21,475 protein-coding genes, and
# reference percomorphs run 22,000-23,600.
if [[ -f "$GFF_OUT" ]]; then
    log_time "Predicted gene and mRNA counts in $(basename "$GFF_OUT"):"
    awk -F'\t' '$3 == "gene" { g++ } $3 == "mRNA" || $3 == "transcript" { t++ }
                END { printf "  %d genes, %d transcripts\n", g, t }' "$GFF_OUT"
else
    log_time "WARNING: No final gene set found at $GFF_OUT"
fi

log_time "Listing files in the output dir:"
ls -lhd "$(realpath "$outdir")"/* 2>/dev/null ||
    log_time "WARNING: No files found in the output dir $outdir"
final_reporting
