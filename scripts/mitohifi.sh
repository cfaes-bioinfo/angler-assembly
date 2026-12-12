#!/usr/bin/env bash
#SBATCH --account=PAS0471
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --mail-type=FAIL
#SBATCH --job-name=mitohifi
#SBATCH --output=slurm-%x-%j.out

# Strict Bash settings
set -euo pipefail

# ==============================================================================
#                          CONSTANTS AND DEFAULTS
# ==============================================================================
# Constants - generic
DESCRIPTION="Assemble and annotate the mitochondrial genome from PacBio HiFi reads (or assembled contigs) with MitoHiFi"
SCRIPT_VERSION="2026-08-23"
SCRIPT_AUTHOR="Jelmer Poelstra"
REPO_URL=https://github.com/mcic-osu/mcic-scripts
FUNCTION_SCRIPT_URL=https://raw.githubusercontent.com/mcic-osu/mcic-scripts/main/dev/bash_functions.sh
TOOL_BINARY=mitohifi.py
TOOL_NAME=MitoHiFi
TOOL_DOCS="https://github.com/marcelauliano/MitoHiFi/wiki"
VERSION_COMMAND="$TOOL_BINARY --version"

# Defaults - generic
env_type=conda
conda_path=/fs/ess/PAS3293/jelmer/angler-genome/software/conda/mitohifi3.2.3
container_url=
container_dir="$HOME/containers"
container_path=

# MitoHiFi can't be fully Conda-installed (conflicting Python versions across deps):
# the Conda env above only has its dependencies, and this is a plain git clone of
# https://github.com/marcelauliano/MitoHiFi, run with `python <script>.py` instead
# of relying on it being an executable on PATH.
mitohifi_repo=/fs/ess/PAS3293/jelmer/angler-genome/software/MitoHiFi

# MitoHiFi calls MitoFinder (contig annotation) as an external subprocess. MitoFinder
# needs Python 2.7, which conflicts with the Conda env above (Python 3.7), so it lives
# in its own Conda env whose bin/ is appended (not prepended) to PATH, so it doesn't
# shadow the mitohifi_env's own 'python'.
mitofinder_conda_path=/fs/ess/PAS3293/jelmer/angler-genome/software/conda/mitofinder1.4.1

# Defaults - tool parameters
mode=reads                  # 'reads' (MitoHiFi -r) or 'contigs' (MitoHiFi -c)
genetic_code=2              # -o: NCBI genetic code; 2 = vertebrate mitochondrial
species=                    # Species name to find a related mitogenome for
min_length=16000            # Minimum length of the related mitogenome to fetch
ref_fasta=                  # -f: related mitogenome FASTA (skips the lookup)
ref_gb=                     # -g: related mitogenome GenBank file (skips the lookup)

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
  - MitoHiFi needs the mitogenome of a related species as a reference. If
    --ref_fasta and --ref_gb are not given, the script downloads one from NCBI
    with MitoHiFi's 'findMitoReference.py', based on --species. Use the most
    closely related species or genus name you can.
  - A HiFi assembly usually contains the mitogenome as a high-coverage circular
    contig, often with multiple copies in tandem. Remove that contig from the
    nuclear assembly.

USAGE / EXAMPLE COMMANDS:
  - From reads, letting the script fetch a related mitogenome:
      sbatch $0 -i results/cutadapt/reads.fastq.gz -o results/mitohifi --species 'Genus species'
  - From an assembled contig, with a reference you already have:
      sbatch $0 -i mito_contig.fasta -o results/mitohifi --mode contigs \\
          --ref_fasta ref.fasta --ref_gb ref.gb

REQUIRED OPTIONS:
  -i/--infile         <file>  Input FASTQ with HiFi reads (--mode reads),
                              or FASTA with contigs (--mode contigs)
  -o/--outdir         <dir>   Output dir (will be created if needed)
  --species           <str>   Species name to find a related mitogenome for
                              (not needed if --ref_fasta and --ref_gb are given)

OTHER KEY OPTIONS:
  --mode              <str>   'reads' or 'contigs'                              [default: $mode]
  --genetic_code      <int>   NCBI genetic code ('-o')                          [default: $genetic_code]
  --min_length        <int>   Minimum length of the related mitogenome          [default: $min_length]
  --ref_fasta         <file>  Related mitogenome FASTA ('-f')                   [default: fetched by findMitoReference.py]
  --ref_gb            <file>  Related mitogenome GenBank file ('-g')            [default: fetched by findMitoReference.py]
  --more_opts         <str>   Quoted string with one or more additional options
                              for $TOOL_NAME

OUTPUT:
  <outdir>/final_mitogenome.fasta  - The assembled mitogenome
  <outdir>/final_mitogenome.gb     - Its annotation
  <outdir>/contigs_stats.tsv       - Stats for each candidate mito contig found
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
  --mitohifi_repo     <dir>   Local git clone of the MitoHiFi repo, used to run
                              mitohifi.py/findMitoReference.py with 'python'
                              when --env_type is 'conda'                        [default: $mitohifi_repo]
  --mitofinder_conda_path <dir> Conda env with MitoFinder (needs Python 2.7,
                              so lives outside the main MitoHiFi Conda env),
                              used when --env_type is 'conda'                   [default: $mitofinder_conda_path]
  -h/--help                   Print this help message
  -v/--version                Print script and $TOOL_NAME versions

TOOL DOCUMENTATION: $TOOL_DOCS
"
}

# Point TOOL_BINARY/FIND_REF at the right way to invoke MitoHiFi.
# With --env_type container, the container's mitohifi.py/findMitoReference.py
# are on PATH inside it. With --env_type conda, the Conda env only holds
# MitoHiFi's dependencies (see 'mitohifi_repo' above), so the scripts have to be
# run as `python <path>/<script>.py`, with PYTHONPATH set so mitohifi.py's
# sibling imports (e.g. 'import parse_blast') resolve.
set_mitohifi_binaries() {
    if [[ "$env_type" == "conda" ]]; then
        [[ ! -d "$mitohifi_repo" ]] &&
            die "MitoHiFi repo dir not found: $mitohifi_repo (see --mitohifi_repo)" "$all_opts"
        export PYTHONPATH="$mitohifi_repo/src${PYTHONPATH:+:$PYTHONPATH}"
        TOOL_BINARY="python $mitohifi_repo/src/mitohifi.py"
        VERSION_COMMAND="$TOOL_BINARY --version"
        FIND_REF="python $mitohifi_repo/src/findMitoReference.py"

        [[ ! -d "$mitofinder_conda_path" ]] &&
            die "MitoFinder Conda env not found: $mitofinder_conda_path (see --mitofinder_conda_path)" "$all_opts"
        export PATH="$PATH:$mitofinder_conda_path/bin"
    else
        FIND_REF="${CONTAINER_PREFIX:-} findMitoReference.py"
    fi
}

# Function to source the script with Bash functions
source_function_script() {
    local is_slurm=${1:-false}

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
version_only=false
infile=
outdir=
more_opts=
threads=

all_opts="$*"
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i | --infile )     check_val "$1" "${2:-}"; shift; infile=$1 ;;
        -o | --outdir )     check_val "$1" "${2:-}"; shift; outdir=$1 ;;
        --mode )            check_val "$1" "${2:-}"; shift; mode=$1 ;;
        --species )         check_val "$1" "${2:-}"; shift; species=$1 ;;
        --genetic_code )    check_val "$1" "${2:-}"; shift; genetic_code=$1 ;;
        --min_length )      check_val "$1" "${2:-}"; shift; min_length=$1 ;;
        --ref_fasta )       check_val "$1" "${2:-}"; shift; ref_fasta=$1 ;;
        --ref_gb )          check_val "$1" "${2:-}"; shift; ref_gb=$1 ;;
        --more_opts )       check_val "$1" "${2:-}" lax; shift; more_opts=$1 ;;
        --env_type )        check_val "$1" "${2:-}"; shift; env_type=$1 ;;
        --conda_path )      check_val "$1" "${2:-}"; shift; conda_path=$1 ;;
        --mitohifi_repo )   check_val "$1" "${2:-}"; shift; mitohifi_repo=$1 ;;
        --mitofinder_conda_path ) check_val "$1" "${2:-}"; shift; mitofinder_conda_path=$1 ;;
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
[[ -z "$TOOL_BINARY" ]] && die "TOOL_BINARY has not been set in this script"
[[ "$env_type" == "conda" && -z "$conda_path" ]] &&
    die "No Conda env: set 'conda_path' in this script or use --conda_path" "$all_opts"
[[ "$env_type" == "container" && -z "$container_url" && -z "$container_path" ]] &&
    die "No container: set 'container_url' in this script or use --container_url/--container_path" "$all_opts"

if [[ "$version_only" == true ]]; then
    load_env
    set_mitohifi_binaries
    print_version "$VERSION_COMMAND"
    exit 0
fi

# Check options provided to the script
[[ -z "$infile" ]] && die "No input file specified, do so with -i/--infile" "$all_opts"
[[ -z "$outdir" ]] && die "No output dir specified, do so with -o/--outdir" "$all_opts"
[[ ! -f "$infile" ]] && die "Input file $infile does not exist"
[[ "$mode" != "reads" && "$mode" != "contigs" ]] &&
    die "--mode should be 'reads' or 'contigs' but is '$mode'" "$all_opts"

# Either both reference files, or neither (in which case --species is needed)
if [[ -n "$ref_fasta" || -n "$ref_gb" ]]; then
    [[ -z "$ref_fasta" || -z "$ref_gb" ]] &&
        die "--ref_fasta and --ref_gb must be given together" "$all_opts"
    [[ ! -f "$ref_fasta" ]] && die "Reference FASTA $ref_fasta does not exist"
    [[ ! -f "$ref_gb" ]] && die "Reference GenBank file $ref_gb does not exist"
    fetch_ref=false
else
    [[ -z "$species" ]] &&
        die "Specify either --species, or both --ref_fasta and --ref_gb" "$all_opts"
    fetch_ref=true
fi

check_outdir "$outdir"

# Define outputs based on script parameters
# NOTE: MitoHiFi writes its output into the WORKING dir, so this script cd's into
#       the output dir. Every path handed to the tool therefore has to be absolute.
LOG_DIR=$(realpath -m "$outdir")/logs
mkdir -p "$LOG_DIR"
infile=$(realpath "$infile")
[[ "$fetch_ref" == false ]] && ref_fasta=$(realpath "$ref_fasta") && ref_gb=$(realpath "$ref_gb")
outdir_abs=$(realpath "$outdir")
REF_DIR="$outdir_abs"/related_mito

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
echo "Input type ('--mode'):                    $mode"
echo "Output dir:                               $outdir_abs"
echo "Genetic code:                             $genetic_code"
if [[ "$fetch_ref" == true ]]; then
    echo "Species to find a relative for:           $species"
    echo "Min. length of related mitogenome:        $min_length"
else
    echo "Related mitogenome FASTA:                 $ref_fasta"
    echo "Related mitogenome GenBank file:          $ref_gb"
fi
echo "Temp dir (\$TMPDIR):                       ${TMPDIR:-<unset>}"
[[ -n $more_opts ]] && echo "Additional options for $TOOL_NAME:        $more_opts"
log_time "Listing the input file(s):"
ls -lh "$infile"
set_threads "$IS_SLURM"
[[ "$IS_SLURM" == true ]] && slurm_resources

# ==============================================================================
#                               RUN
# ==============================================================================
load_env
set_mitohifi_binaries

# --- Fetch a related mitogenome, unless one was provided ---
if [[ "$fetch_ref" == true ]]; then
    log_time "Fetching the closest published mitogenome to '$species' from NCBI..."
    mkdir -p "$REF_DIR"
    runstats $FIND_REF \
        --species "$species" \
        --outfolder "$REF_DIR" \
        --min_length "$min_length"

    ref_fasta=$(find "$REF_DIR" -maxdepth 1 -name "*.fasta" | head -1)
    ref_gb=$(find "$REF_DIR" -maxdepth 1 -name "*.gb" | head -1)
    [[ -z "$ref_fasta" || -z "$ref_gb" ]] &&
        die "findMitoReference.py did not produce a FASTA and a GenBank file in $REF_DIR"

    log_time "Using this related mitogenome:"
    ls -lh "$ref_fasta" "$ref_gb"
    echo "  Header: $(head -1 "$ref_fasta")"
fi

# --- Run MitoHiFi ---
# MitoHiFi writes into the working dir, so run it from inside the output dir
cd "$outdir_abs"
log_time "Running $TOOL_NAME from within $PWD..."

if [[ "$mode" == "reads" ]]; then
    input_opt="-r $(printf '%q' "$infile")"
else
    input_opt="-c $(printf '%q' "$infile")"
fi

eval runstats "$TOOL_BINARY" \
    $input_opt \
    -f "$(printf '%q' "$ref_fasta")" \
    -g "$(printf '%q' "$ref_gb")" \
    -t "$threads" \
    -o "$genetic_code" \
    $more_opts

# --- Report ---
if [[ -f final_mitogenome.fasta ]]; then
    log_time "Assembled mitogenome:"
    awk '/^>/ { name = substr($0, 2); next } { len += length($0) }
         END { printf "  %s\n  Length: %d bp\n", name, len }' final_mitogenome.fasta
    log_time "NOTE: drop the corresponding contig from the nuclear assembly"
    log_time "      (add it to config/exclude-contigs.txt)"
else
    log_time "WARNING: no 'final_mitogenome.fasta' was produced - check the log above"
fi

[[ -f contigs_stats.tsv ]] && log_time "Stats for the candidate mito contigs:" && cat contigs_stats.tsv

# ==============================================================================
#                               WRAP-UP
# ==============================================================================
log_time "Listing files in the output dir:"
ls -lhd "$outdir_abs"/* 2>/dev/null ||
    log_time "WARNING: No files found in the output dir $outdir_abs"
final_reporting
