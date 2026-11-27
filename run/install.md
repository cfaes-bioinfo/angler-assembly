# Software installation and project setup

Most tools in this project run from containers that the scripts pull themselves
(`--container_url`), so nothing needs installing for them. This file covers the
exceptions: software that has to exist on the host before a script can run.

## Download a Kraken2 database

```bash
# Download a Kraken2 database (e.g. PlusPF) to a local directory, e.g. `results/kraken_db`:
kraken_db_dir=/fs/scratch/PAS0471/jelmer/angler-genome/kraken-db
mkdir -p "$kraken_db_dir"
kraken_db_url=https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_20260626.tar.gz
wget -O "$kraken_db_dir/$(basename "$kraken_db_url")" "$kraken_db_url"
tar -xzf "$kraken_db_dir/$(basename "$kraken_db_url")" -C "$kraken_db_dir"
```

## Install MitoHIFI

```bash
git clone https://github.com/marcelauliano/MitoHiFi.git
# --channel-priority flexible is needed here: with the project-wide strict
# channel priority, the solver can't mix conda-forge/bioconda builds for
# MitoHiFi's old, exact-pinned deps (python=3.7 etc.) and errors out on mafft.
micromamba env create -y \
    -p /fs/ess/PAS3293/jelmer/angler-genome/software/conda/mitohifi3.2.3 \
    -f software/MitoHiFi/environment/mitohifi_env.yml \
    --channel-priority flexible

# mitohifi_env.yml doesn't include blast (needed by mitohifi.py for makeblastdb/blastn) -
# install it into the same env
micromamba install -y \
    -p /fs/ess/PAS3293/jelmer/angler-genome/software/conda/mitohifi3.2.3 \
    -c bioconda -c conda-forge blast \
    --channel-priority flexible

# mitohifi.py also calls MitoFinder as a subprocess to annotate candidate mito contigs.
# MitoFinder needs Python 2.7, which conflicts with mitohifi_env's Python 3.7, so it
# gets its own Conda env - scripts/mitohifi.sh appends its bin/ to PATH at runtime.
micromamba env create -y \
    -p /fs/ess/PAS3293/jelmer/angler-genome/software/conda/mitofinder1.4.1 \
    -c bioconda -c conda-forge mitofinder=1.4.1 \
    --channel-priority flexible

# The bioconda mitofinder package is missing a few things it needs at runtime -
# https://github.com/bioconda/bioconda-recipes build.sh runs the real MitoFinder
# install.sh (which builds bundled megahit/blast/idba/mitfi/trnascanSE folders) but
# only copies the *.py files + mitofinder + arwen into the package, dropping
# Mitofinder.config, the install.sh.ok marker, and the mitfi/trnascanSE tRNA
# annotators. Patch the installed copy:
MF_BIN=/fs/ess/PAS3293/jelmer/angler-genome/software/conda/mitofinder1.4.1/bin
# 1. Marker MitoFinder checks for on every run ('please run install.sh' otherwise)
touch "$MF_BIN"/install.sh.ok
# 2. Missing config file (fetched from the same release tag as the bioconda build)
wget -O "$MF_BIN"/Mitofinder.config \
    https://raw.githubusercontent.com/RemiAllio/MitoFinder/v1.4.1/Mitofinder.config
# 3. blastfolder: default assumes a bundled MODULE_DIR/blast/bin/, but the bioconda
#    package's blast dependency puts blastn/makeblastdb directly in bin/
sed -i "s|^blastfolder = default|blastfolder = $MF_BIN/|" "$MF_BIN"/Mitofinder.config
# 4. arwenfolder: 'default' makes MitoFinder run arwen with cwd=MODULE_DIR/arwen/,
#    which doesn't exist (arwen is a flat binary here, not a folder) and silently
#    fails; 'installed' runs arwen via PATH instead (already appended by
#    scripts/mitohifi.sh) - this is the only tRNA annotator that works without the
#    missing mitfi/trnascanSE bundles, so mitohifi's own
#    software/MitoHiFi/src/parallel_annotation.py was patched to request it (`-t
#    arwen`) and to look for '..._MitoFinder_arwen_Final_Results' instead of the
#    mitfi-named default
sed -i "s|^arwenfolder = default|arwenfolder = installed|" "$MF_BIN"/Mitofinder.config
```

## Tiberius (structural annotation, Part D)

Tiberius' evidence pipeline is a Nextflow workflow, and its launcher
(`tiberius.py`) runs on the **host** — it resolves the pipeline entry point
(`tiberius/main.nf`) and the base config (`conf/base.config`) relative to the repo
root, so a Conda-only install is not enough and a container is not an option for
the launcher. The pipeline's own processes *do* run inside the Tiberius
Singularity image, which Nextflow pulls automatically.

Both paths below are the defaults in `scripts/tiberius.sh`; override with
`--tiberius_repo` and `--conda_path`.

```bash
# 1. Clone the repo (v2 or newer - the 'vertebrates' clade model does not exist
#    in v1, and it is the whole reason this tool is usable for a fish)
mkdir -p software && cd software
git clone https://github.com/Gaius-Augustus/Tiberius
cd Tiberius && git checkout v2.0.7 && cd ../..

# 2. Create the env. Python >= 3.12 is required by the tiberius package;
#    Nextflow is needed because the evidence pipeline is a Nextflow workflow.
micromamba create -y -p software/conda/tiberius2.0.7 -c conda-forge -c bioconda \
    python=3.12 nextflow openjdk
micromamba activate software/conda/tiberius2.0.7

# 3. Install the launcher.
pip install ./software/Tiberius

# Check that it worked:
python3 software/Tiberius/tiberius.py --list_cfg   # should list the 'vertebrates' model
python3 -m pip show tiberius
nextflow -version
```

## Earl Grey (repeat annotation, Part D)

Runs from a container (`scripts/earlgrey.sh --container_url`), so no host
install of Earl Grey itself. But the Wave/Bioconda
`earlgrey:7.3.1--4247430cb87f44cc` image this project uses turned out to be
missing several basic Unix utilities (`find`, `gzip`, `gunzip`, `zcat`, `tar`,
`bc`, `xargs`, `diff`, `cmp`, `column`) and ships with **no Dfam database at all** —
see `doc/diary.md`, 2026-08-24. `scripts/earlgrey.sh` bind-mounts the
missing utilities from the host automatically; the Dfam data has to be fetched
once, as below.

### Fetching the Dfam database

Only the **root** and **curated.consensus** partitions are needed (~85 MB
compressed, ~576 MB decompressed) — RepeatMasker's default search engine
(rmblast) uses the curated FASTA library, not the HMM partitions, so the full
Dfam 4.0 release (~165.9 GB) is unnecessary here.

```bash
mkdir -p /fs/scratch/PAS0471/jelmer/angler-genome/dfam-db
SIF=$(realpath ~/containers/earlgrey_7.3.1--4247430cb87f44cc.sif)   # pulled once by scripts/earlgrey.sh

# 'find' is needed by download_dfam.py itself; '1,2' selects Root + Curated
# consensus at the interactive prompt (see the DFAM DATABASE note in
# 'scripts/earlgrey.sh --help' for what these numbers mean).
echo '1,2' | apptainer exec --bind "$(command -v find)":/usr/local/bin/find "$SIF" \
    download_dfam.py -o /fs/scratch/PAS0471/jelmer/angler-genome/dfam-db
```

## jiffy-infernal-hmmer-scripts (ncRNA annotation, Part D)

`infernal-tblout2gff.pl`, used to convert `cmscan --fmt 2` tblout output to
GFF3, is not in Bioconda. It's a standalone Perl script (core modules only -
`strict`/`warnings`/`Getopt::Long`, no `Bio::Easel` build needed), so a plain
clone is enough:

```bash
mkdir -p software && cd software
git clone https://github.com/nawrockie/jiffy-infernal-hmmer-scripts
cd ..
```

## quarTeT TeloExplorer (telomere calling, Part C)

A second cross-check on `scripts/vgp-telomere.sh`'s calls. Not on Bioconda or
Seqera, so there is no container: it's a pure-Python package (`dependencies = []`)
that shells out to `tidk`, so both go in one Conda env.

Two gotchas:

- Its `pyproject.toml` claims `requires-python = ">=3.6"`, but `gapfiller.py`
  uses an f-string with nested same-type quotes, which only parses on **Python
  3.12+**. `main.py` imports every module eagerly, so on 3.11 even TeloExplorer
  dies with a `SyntaxError` from a module it never uses.
- It shells out to `tidk` by name, so `tidk` must be in the same env - our
  container-based `tidk.sh` is not reachable from it. Pin the same version.

```bash
mkdir -p software && cd software
git clone https://github.com/aaranyue/quarTeT.git
cd ..

micromamba create -y -p software/conda/quartet1.3.1 \
    -c bioconda -c conda-forge 'python=3.12' 'tidk=0.2.65'
micromamba run -p software/conda/quartet1.3.1 pip install --no-deps ./software/quarTeT
```

Plotting (`--plot`) additionally needs R with RIdeogram, which this env does not
have; `scripts/quartet-telomere.sh` passes `--noplot` by default.

## VGP telomere pipeline (telomere calling, Part C)

The primary telomere caller (`scripts/vgp-telomere.sh`). Not packaged anywhere:
a C++ source file plus a few Java classes in the `vgp-assembly` repo, taken from
upstream commit `55793a8` (2022-12-27, the last one to touch `pipeline/telomere`).
Needs `java` and `bedtools` at run time, both already available on Pitzer.

`FindTelomereBreaks` is compiled too but not used by our script - it needs
`sdust` from minimap2 and reports internal telomeric tracts, not contig ends.

```bash
mkdir -p software/vgp-telomere && cd software/vgp-telomere
for f in find_telomere.c FindTelomereWindows.java FindTelomereBreaks.java \
         SizeFasta.java Utils.java; do
    curl -sfL -O https://raw.githubusercontent.com/VGP/vgp-assembly/master/pipeline/telomere/$f
done
g++ -O3 -o find_telomere find_telomere.c
mkdir -p classes && javac -nowarn -d classes *.java
(cd classes && jar cf ../telomere.jar .)
cd ../..
```

Note that `find_telomere` matches case-sensitively, so a soft-masked assembly
has to be uppercased first; `scripts/vgp-telomere.sh` warns when it sees
lowercase sequence.

## seqtk (telomere cross-check, Part C)

`scripts/seqtk-telo.sh` uses `seqtk telo`, the terminus-anchored second opinion
on the VGP calls. seqtk is on Bioconda/Seqera, so the script defaults to a
container and only needs `container_url` filled in. It also builds in seconds
from source if you would rather run it with `--env_type none`:

```bash
mkdir -p software/seqtk && cd software/seqtk
for f in seqtk.c kseq.h khash.h Makefile; do
    curl -sfL -O https://raw.githubusercontent.com/lh3/seqtk/master/$f
done
make
cd ../..
```

## MitoHiFi (mitogenome assembly, Part C)

Cloned locally at `software/MitoHiFi` because a bug in its coverage-plot step had
to be patched (see `doc/diary.md`, 2026-08-23).
Conda envs for it and MitoFinder are in `software/conda/`.

## InterProScan

- There is no usable package: Bioconda stops at 5.59-91.0! 

```bash
# 1. The env: Java and Python only, nothing InterProScan-specific
micromamba create -y -p software/conda/interproscan5.78 \
    -c conda-forge openjdk=11 python=3.11 perl
micromamba activate software/conda/interproscan5.78
# 2 + 3. Download (7.0 GB) and unpack (grows to tens of GB)
sbatch software/install-interproscan.sh
# 4. Index the HMM models
cd software/interproscan-5.78-109.0
python3 setup.py -f interproscan.properties
cd ../..
# 4. Check that it worked
software/interproscan-5.78-109.0/interproscan.sh --version #InterProScan version 5.78-109.0
```

## eggNOG-mapper

- Installed from source at a tag, because the eggNOG **7** database only exists for the 3.x line
- Version 3.0.0-beta6 is a beta

```bash
# 1. Clone at the tag
mkdir -p software && cd software
git clone https://github.com/eggnogdb/eggnog-mapper
cd eggnog-mapper && git checkout v3.0.0-beta6 && cd ../..
# 2. Create the env
micromamba create -y -p software/conda/eggnog-mapper3.0.0b6 -c conda-forge -c bioconda \
    python=3.11 biopython psutil xlsxwriter cython gcc diamond mmseqs2 hmmer prodigal
micromamba activate software/conda/eggnog-mapper3.0.0b6
# 3. Install
pip install ./software/eggnog-mapper
# 4. Check
emapper.py --version  # emapper-3.0.0-beta6
```
