#!/usr/bin/env bash
#SBATCH --account=PAS0471
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --mail-type=FAIL
#SBATCH --job-name=vgp-telomere
#SBATCH --output=slurm-%x-%j.out

# Strict Bash settings
set -euo pipefail

# ==============================================================================
#                          CONSTANTS AND DEFAULTS
# ==============================================================================
# Constants - generic
DESCRIPTION="Call telomere-capped contig ends with the VGP telomere pipeline (find_telomere + FindTelomereWindows)"
SCRIPT_VERSION="2026-08-31"
SCRIPT_AUTHOR="Jelmer Poelstra"
REPO_URL=https://github.com/mcic-osu/mcic-scripts
FUNCTION_SCRIPT_URL=https://raw.githubusercontent.com/mcic-osu/mcic-scripts/main/dev/bash_functions.sh
TOOL_BINARY=find_telomere
TOOL_NAME="VGP telomere pipeline"
TOOL_DOCS=https://github.com/VGP/vgp-assembly/tree/master/pipeline/telomere
VERSION_COMMAND="echo 'VGP vgp-assembly pipeline/telomere, upstream commit 55793a8 (2022-12-27)'"

# Defaults - generic
env_type=none                       # No container/Conda: a local C++ build plus a jar, see run/install.md
container_url=
container_dir="$HOME/containers"
container_path=
conda_path=

# Defaults - tool parameters
vgp_dir=/fs/ess/PAS3293/jelmer/angler-genome/software/vgp-telomere
motif=TTAGGG                        # find_telomere searches this and its reverse complement (CCCTAA)
identity=99.9                       # FindTelomereWindows arg 2: per-base identity, scales the threshold by (identity/100)^6
threshold=0.4                       # FindTelomereWindows arg 3: min. fraction of telomeric bases in a 1 kb window
ends=50000                          # An end is telomeric if a telomeric block lies within this many bp of it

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
  - Runs the telomere pipeline of the Vertebrate Genomes Project with the
    parameters from its '_submit_telomere.sh' (threshold 0.4, ends 50 kb):
     1. 'find_telomere' lists all tandem runs of --motif and its reverse
        complement.
     2. 'SizeFasta' gets the sequence lengths.
     3. 'FindTelomereWindows' keeps 1 kb windows (200 bp steps) in which at
        least --threshold of the bases are telomeric. The threshold is scaled by
        (--identity/100)^6, so 0.4 at 99.9% becomes 0.3976. This excludes
        dispersed interstitial telomeric repeats.
     4. Kept windows less than 100 bp apart are merged into blocks.
     5. An end is called telomeric when a block is within --ends bp of it.
  - 'find_telomere' is case-sensitive, so convert a soft-masked assembly to
    uppercase first. The script warns if it finds lowercase sequence.
  - As in the VGP script, sequences of at most 2 x --ends bp get one terminal
    region, and are reported as 'telomeric' rather than 'start'/'end'.
  - For a stricter call, which requires the array to reach the sequence end,
    see scripts/seqtk-telo.sh.

USAGE / EXAMPLE COMMANDS:
  - Basic usage example:
      sbatch $0 -i results/purge_dups/angler.purged.fasta -o results/vgp-telomere
  - With a stricter proximity rule:
      sbatch $0 -i results/asm.fasta -o results/vgp-telomere --ends 10000

REQUIRED OPTIONS:
  -i/--infile         <file>  Input genome FASTA file (unwrapped or wrapped)
  -o/--outdir         <dir>   Output dir (will be created if needed)

OTHER KEY OPTIONS:
  --motif             <str>   Telomeric repeat unit to search for             [default: $motif]
  --identity          <num>   Per-base identity used to scale the threshold   [default: $identity]
  --threshold         <num>   Min. telomeric fraction of a 1 kb window        [default: $threshold]
  --ends              <int>   Max. distance from a sequence end at which a    [default: $ends]
                              telomeric block still counts
  --vgp_dir           <dir>   Dir with the built 'find_telomere' and          [default: $vgp_dir]
                              'telomere.jar' (see run/install.md)
  --prefix            <str>   Output file prefix                              [default: input file basename]

OUTPUT:
  <outdir>/<prefix>.telomere            - every tandem motif run
  <outdir>/<prefix>.lens                - sequence lengths
  <outdir>/<prefix>.windows             - windows passing the threshold
  <outdir>/<prefix>.telomeric-blocks.bed  - those windows merged
  <outdir>/<prefix>.ends.bed            - the terminal regions tested
  <outdir>/<prefix>.telomeric-ends.bed  - the terminal regions that carry a block
  <outdir>/<prefix>.telomere-summary.tsv  - per contig: length, telomeric bp and
                                          distance from the terminus at each end,
                                          and 'both' / 'start' / 'end' / 'none'
                                          ('telomeric' / 'none' for short contigs)

  Alongside the tool's own output, '<outdir>/logs' will contain:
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
        --motif )           check_val "$1" "${2:-}"; shift; motif=$1 ;;
        --identity )        check_val "$1" "${2:-}"; shift; identity=$1 ;;
        --threshold )       check_val "$1" "${2:-}"; shift; threshold=$1 ;;
        --ends )            check_val "$1" "${2:-}"; shift; ends=$1 ;;
        --vgp_dir )         check_val "$1" "${2:-}"; shift; vgp_dir=$1 ;;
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
[[ ! "$ends" =~ ^[0-9]+$ ]] && die "--ends must be a non-negative integer, not '$ends'"
[[ ! "$motif" =~ ^[ACGTacgt]+$ ]] && die "--motif must be a DNA string, not '$motif'"

# Check the local build of the VGP tools and the two tools they need
FIND_TELOMERE="$vgp_dir"/find_telomere
TELOMERE_JAR="$vgp_dir"/telomere.jar
[[ ! -x "$FIND_TELOMERE" ]] &&
    die "No executable $FIND_TELOMERE - build it first, see run/install.md"
[[ ! -s "$TELOMERE_JAR" ]] &&
    die "No $TELOMERE_JAR - build it first, see run/install.md"
for dep in java bedtools; do
    command -v "$dep" >/dev/null || die "$dep is needed by this script but is not in your PATH"
done

# Infer the prefix from the input file if it was not given
[[ -z "$prefix" ]] && prefix=$(basename "$infile" | sed -E 's/\.(fa|fasta|fna)(\.gz)?$//')

# Warn if the output dir already holds results from a previous run
check_outdir "$outdir"

mkdir -p "$outdir"
LOG_DIR=$(realpath -m "$outdir")/logs
mkdir -p "$LOG_DIR"

# Define outputs
runs_tsv="$outdir"/"$prefix".telomere
lens_tsv="$outdir"/"$prefix".lens
windows_raw="$outdir"/"$prefix".windows
blocks_bed="$outdir"/"$prefix".telomeric-blocks.bed
ends_bed="$outdir"/"$prefix".ends.bed
telo_ends_bed="$outdir"/"$prefix".telomeric-ends.bed
summary_tsv="$outdir"/"$prefix".telomere-summary.tsv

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
echo "Telomeric motif:                          $motif"
echo "Per-base identity:                        $identity"
echo "Min. telomeric fraction of a 1 kb window: $threshold"
echo "Max. distance from a sequence end:        $ends"
echo "Dir with the VGP telomere build:          $vgp_dir"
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

# find_telomere matches case-sensitively, so soft-masked input would silently
# come back empty
if awk '!/^>/ { if (n++ >= 100000) exit; if ($0 ~ /[acgt]/) { found = 1; exit } } END { exit !found }' "$infile"; then
    log_time "WARNING: the input contains lowercase (soft-masked) sequence, which find_telomere will not match - uppercase it first"
fi

# The awk keeps the name from field 1 but the five numbers by offset from the
# end, so a FASTA header with spaces in it cannot shift the columns.
log_time "Step 1/5: listing tandem $motif runs with find_telomere..."
runstats "$FIND_TELOMERE" "$infile" "$motif" |
    awk -v OFS='\t' '{ print $1, $(NF-4), $(NF-3), $(NF-2), $(NF-1), $NF }' > "$runs_tsv"
[[ ! -s "$runs_tsv" ]] && die "find_telomere found no $motif runs at all - check the motif and the input"

log_time "Step 2/5: recording the sequence lengths..."
java -cp "$TELOMERE_JAR" SizeFasta "$infile" > "$lens_tsv"
[[ ! -s "$lens_tsv" ]] && die "SizeFasta did not write $lens_tsv - check the log above"

log_time "Step 3/5: scoring 1 kb windows (200 bp steps) with FindTelomereWindows..."
java -cp "$TELOMERE_JAR" FindTelomereWindows "$runs_tsv" "$identity" "$threshold" > "$windows_raw"

log_time "Step 4/5: merging the passing windows into telomeric blocks..."
awk -v OFS='\t' '{ print $2, $(NF-2), $(NF-1) }' "$windows_raw" |
    sed 's/>//g' |
    bedtools sort -i - |
    bedtools merge -d 100 -i - > "$blocks_bed"

log_time "Step 5/5: testing the terminal $ends bp of each sequence..."
awk -v OFS='\t' -v ends="$ends" '
    { if ($2 > ends * 2) { print $1, 0, ends; print $1, $2 - ends, $2 } else { print $1, 0, $2 } }
' "$lens_tsv" | bedtools sort -i - > "$ends_bed"
bedtools intersect -u -a "$ends_bed" -b "$blocks_bed" > "$telo_ends_bed"

# ==============================================================================
#                               WRAP-UP
# ==============================================================================
# Per contig: how much telomeric sequence each terminal region holds, how far
# the nearest telomeric block sits from the terminus, and the VGP call itself,
# which is read back from the bedtools intersect rather than recomputed here.
log_time "Summarising the terminal regions per contig..."
awk -v OFS='\t' -v ends="$ends" -v blocks="$blocks_bed" -v telo="$telo_ends_bed" '
    function ov(s, e, lo, hi,   a, b) { a = (s > lo ? s : lo); b = (e < hi ? e : hi); return (b > a ? b - a : 0) }

    FNR == NR { len[$1] = $2; order[++n] = $1; next }        # the .lens file

    FILENAME == blocks {
        c = $1; L = len[c]
        if (L == "") next
        short = (L <= ends * 2)
        hi5 = short ? L : ends
        lo3 = short ? 0 : L - ends
        o = ov($2, $3, 0, hi5)
        if (o > 0) { bp5[c] += o; if (!(c in d5) || $2 < d5[c]) d5[c] = $2 }
        o = ov($2, $3, lo3, L)
        if (o > 0) { bp3[c] += o; if (!(c in d3) || L - $3 < d3[c]) d3[c] = L - $3 }
        next
    }

    FILENAME == telo {                                       # the VGP call, per terminal region
        if ($2 == 0) hit5[$1] = 1; else hit3[$1] = 1
    }

    END {
        print "contig", "length", "telo_5p_bp", "telo_5p_dist", "telo_3p_bp", "telo_3p_dist", "status"
        for (i = 1; i <= n; i++) {
            c = order[i]; L = len[c]
            if (L <= ends * 2) {
                status = (c in hit5) ? "telomeric" : "none"
            } else {
                status = (c in hit5) ? ((c in hit3) ? "both" : "start") : ((c in hit3) ? "end" : "none")
            }
            print c, L, bp5[c] + 0, (c in d5 ? d5[c] : "NA"), bp3[c] + 0, (c in d3 ? d3[c] : "NA"), status
        }
    }
' "$lens_tsv" "$blocks_bed" "$telo_ends_bed" > "$summary_tsv"

log_time "Contigs per telomere status:"
awk -F'\t' 'NR > 1 { n[$7]++ } END { for (s in n) printf "  %-10s %d\n", s, n[s] }' "$summary_tsv"

log_time "Contigs telomeric at both ends (telomere-to-telomere):"
awk -F'\t' 'NR > 1 && $7 == "both" { print "  " $1 }' "$summary_tsv"

log_time "Listing files in the output dir:"
ls -lhd "$(realpath "$outdir")"/* 2>/dev/null ||
    log_time "WARNING: No files found in the output dir $outdir"
final_reporting
