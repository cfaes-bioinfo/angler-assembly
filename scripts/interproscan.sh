#!/usr/bin/env bash
#SBATCH --account=PAS0471
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --mail-type=FAIL
#SBATCH --job-name=interproscan
#SBATCH --output=slurm-%x-%j.out

# Strict Bash settings
set -euo pipefail

# ==============================================================================
#                          CONSTANTS AND DEFAULTS
# ==============================================================================
# Constants - generic
DESCRIPTION="Annotate protein domains, families, GO terms and pathways with InterProScan"
SCRIPT_VERSION="2026-08-29"
SCRIPT_AUTHOR="Jelmer Poelstra"
REPO_URL=https://github.com/mcic-osu/mcic-scripts
FUNCTION_SCRIPT_URL=https://raw.githubusercontent.com/mcic-osu/mcic-scripts/main/dev/bash_functions.sh
TOOL_BINARY=interproscan.sh
TOOL_NAME=InterProScan
TOOL_DOCS=https://interproscan-docs.readthedocs.io
VERSION_COMMAND=            # Set after arg parsing: it needs --ips_dir

# Defaults - generic
# NOTE: InterProScan has no container or Conda route for current versions
# (Bioconda stops at 5.59-91.0), so this uses the EBI tarball unpacked into
# software/ (--ips_dir), with only Java coming from the Conda env below.
env_type=conda
conda_path=/fs/ess/PAS3293/jelmer/angler-genome/software/conda/interproscan5.78
container_url=
container_dir="$HOME/containers"
container_path=

# Defaults - tool parameters
ips_dir=/fs/ess/PAS3293/jelmer/angler-genome/software/interproscan-5.78-109.0
seq_type=p                  # 'p' for protein, 'n' for nucleotide
formats=TSV,XML             # TSV is what the merge step reads; XML is the
                            # complete record (site annotations, match hierarchy)
applications=               # Empty => whatever is activated in interproscan.properties.
                            # Deliberately not a hardcoded list: the licensed
                            # analyses (SignalP, TMHMM, Phobius) are not activated
                            # in the install, and naming them would just error out.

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
  - The lookup of precalculated matches is turned off ('--disable-precalc'),
    because compute nodes have no internet access.
  - Annotates one FASTA file. For a whole proteome, split it with
    scripts/seqkit-split.sh and submit one job per chunk.

USAGE / EXAMPLE COMMANDS:
  - Basic usage example:
      sbatch $0 -i results/ips/chunks/part_001.faa -o results/ips/raw

REQUIRED OPTIONS:
  -i/--infile         <file>  Input protein FASTA (no '*' stop characters)
  -o/--outdir         <dir>   Output dir (will be created if needed)

OTHER KEY OPTIONS:
  --prefix            <str>   Basename for the output files                     [default: basename of --infile, minus extension]
  --formats           <str>   Comma-separated output formats: TSV, XML, GFF3, JSON [default: $formats]
  --applications      <str>   Comma-separated member databases to run           [default: all that are activated]
  --seq_type          <str>   'p' (protein) or 'n' (nucleotide)                 [default: $seq_type]
  --ips_dir           <dir>   Dir with the InterProScan install                 [default: $ips_dir]
  --more_opts         <str>   Quoted string with one or more additional options
                              for $TOOL_NAME

OUTPUT:
  <outdir>/<prefix>.tsv    - one row per match (protein, member DB, accession,
                             coordinates, InterPro entry, GO terms, pathways)
  <outdir>/<prefix>.xml    - the same matches with full detail

  Alongside those, '<outdir>/logs' will contain:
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
infile=
outdir=
prefix=
more_opts=
threads=

# Parse command-line options
all_opts="$*"
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i | --infile )      check_val "$1" "${2:-}"; shift; infile=$1 ;;
        -o | --outdir )      check_val "$1" "${2:-}"; shift; outdir=$1 ;;
        --prefix )           check_val "$1" "${2:-}"; shift; prefix=$1 ;;
        --formats )          check_val "$1" "${2:-}"; shift; formats=$1 ;;
        --applications )     check_val "$1" "${2:-}"; shift; applications=$1 ;;
        --seq_type )         check_val "$1" "${2:-}"; shift; seq_type=$1 ;;
        --ips_dir )          check_val "$1" "${2:-}"; shift; ips_dir=$1 ;;
        --more_opts )        check_val "$1" "${2:-}" lax; shift; more_opts=$1 ;;
        --env_type )         check_val "$1" "${2:-}"; shift; env_type=$1 ;;
        --conda_path )       check_val "$1" "${2:-}"; shift; conda_path=$1 ;;
        --container_dir )    check_val "$1" "${2:-}"; shift; container_dir=$1 ;;
        --container_url )    check_val "$1" "${2:-}"; shift; container_url=$1 ;;
        --container_path )   check_val "$1" "${2:-}"; shift; container_path=$1 ;;
        -h | --help )        script_help; exit 0 ;;
        -v | --version)      version_only=true ;;
        * )                  die "Invalid option $1" "$all_opts" ;;
    esac
    shift
done

# ==============================================================================
#                          INFRASTRUCTURE SETUP
# ==============================================================================
# Check software env
[[ "$env_type" == "conda" && -z "$conda_path" ]] &&
    die "No Conda env: set 'conda_path' in this script or use --conda_path" "$all_opts"

# The launcher lives in the local install, not in the Conda env (which only
# provides Java), so the version command has to be built from --ips_dir
ips_launcher="$ips_dir"/"$TOOL_BINARY"
VERSION_COMMAND="$ips_launcher --version"

# Load the software environment
load_env   # Note: reads the env_type/conda_path/container_* globals, takes no args
[[ "$version_only" == true ]] && print_version "$VERSION_COMMAND" && exit 0

# Check options provided to the script
[[ -z "$infile" ]] && die "No input file specified, do so with -i/--infile" "$all_opts"
[[ -z "$outdir" ]] && die "No output dir specified, do so with -o/--outdir" "$all_opts"
[[ ! -f "$infile" ]] && die "Input file $infile does not exist"
[[ ! -d "$ips_dir" ]] &&
    die "InterProScan install dir $ips_dir does not exist"
[[ ! -x "$ips_launcher" ]] &&
    die "No executable launcher at $ips_launcher - is that really an InterProScan install?"
# The tarball ships unindexed HMMs; 'setup.py' has to have been run once
[[ ! -d "$ips_dir"/data ]] &&
    die "No 'data' dir in $ips_dir - the data-less tarball was unpacked"
# InterProScan aborts on '*' and on non-standard residues, several minutes in
n_star=$(grep -v '^>' "$infile" | grep -c '\*' || true)
[[ "$n_star" -gt 0 ]] &&
    die "$n_star sequence line(s) in $infile contain '*' - strip stop characters first"

# Warn if the output dir already holds results from a previous run
check_outdir "$outdir"

# Define outputs based on script parameters
[[ -z "$prefix" ]] && prefix=$(basename "${infile%.*}")
LOG_DIR=$(realpath -m "$outdir")/logs
mkdir -p "$LOG_DIR"
out_base="$outdir"/"$prefix"
temp_dir=${TMPDIR:-$outdir/tmp}
mkdir -p "$temp_dir"

# Build the option string
appl_opt=
[[ -n "$applications" ]] && appl_opt="--applications $applications"
# '--output-tsv-version' writes a '<base>.tsv.version' file listing the version
# of every member database that ran - the provenance record for the annotations
tsv_version_opt=
[[ "${formats^^}" == *TSV* ]] && tsv_version_opt="--output-tsv-version"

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
echo "Input protein FASTA:                      $infile"
echo "Output dir:                               $outdir"
echo "Output basename:                          $prefix"
echo "Output formats:                           $formats"
echo "Member databases:                         ${applications:-all activated ones}"
echo "Sequence type:                            $seq_type"
echo "InterProScan install dir:                 $ips_dir"
echo "Temporary dir:                            $temp_dir"
[[ -n $more_opts ]] && echo "Additional options for $TOOL_NAME: $more_opts"
echo
echo "Number of sequences in the input file:    $(grep -c '^>' "$infile" || true)"
log_time "Listing the input file:"
ls -lh "$infile"
set_threads "$IS_SLURM"
[[ "$IS_SLURM" == true ]] && slurm_resources

# ==============================================================================
#                               RUN
# ==============================================================================
log_time "Running $TOOL_NAME..."
# '--goterms', '--pathways' and '--iprlookup' add the GO, pathway and InterPro
# entry columns to the TSV - all three are needed by the merge step
eval runstats "$ips_launcher" \
    --input "$infile" \
    --seqtype "$seq_type" \
    --formats "$formats" \
    --output-file-base "$out_base" \
    --tempdir "$temp_dir" \
    --cpu "$threads" \
    --goterms \
    --pathways \
    --iprlookup \
    --disable-precalc \
    $tsv_version_opt \
    $appl_opt \
    $more_opts

[[ ! -s "$out_base".tsv ]] && die "No TSV output was written to $out_base.tsv"

# ==============================================================================
#                               WRAP-UP
# ==============================================================================
log_time "Summarizing the matches..."
# TSV columns: 1 protein, 4 member DB, 5 signature acc, 6 signature description,
# 9 e-value, 12 InterPro acc, 13 InterPro description, 14 GO, 15 pathways
n_in=$(grep -c '^>' "$infile" || true)
awk -F'\t' -v n_in="$n_in" '
    { n_match++; prot[$1] = 1; db[$4]++
      if ($12 != "" && $12 != "-") ipr[$1] = 1
      if (NF >= 14 && $14 != "" && $14 != "-") go[$1] = 1
    }
    END {
      printf "  Proteins in the input file:              %8d\n", n_in
      printf "  Matches:                                %8d\n", n_match
      printf "  Proteins with >= 1 match:               %8d\n", length(prot)
      printf "  ... with >= 1 InterPro entry:           %8d\n", length(ipr)
      printf "  ... with >= 1 GO term:                  %8d\n", length(go)
      print  "  Matches per member database:"
      for (d in db) printf "    %-24s %8d\n", d, db[d]
    }' "$out_base".tsv

log_time "Listing files in the output dir:"
ls -lhd "$(realpath "$outdir")"/* 2>/dev/null ||
    log_time "WARNING: No files found in the output dir $outdir"
final_reporting   # Note: reads the LOG_DIR global, takes no args
