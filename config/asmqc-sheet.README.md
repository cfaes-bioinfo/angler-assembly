# Notes on `asmqc-sheet.csv`

- `tag` must be alphanumeric + underscores, and must differ from the FASTA filename.
- Paths are absolute because Nextflow resolves samplesheet paths against the launch
  directory, which is not guaranteed to be the project root.

- **Merqury reads are attached to `angler_final` only.** The pipeline groups
  assemblies that share a `reads_1` value and passes them to Merqury together as
  `[tag1]` or `[tag1, tag2]` - one or two assemblies, not three. Attaching the reads
  to two rows would make Merqury treat them as a haplotype *pair*, which they are not,
  so exactly one row carries them. `angler_final` (post-purge_dups) is the deliverable,
  so its QV and k-mer completeness are the headline numbers; hap1/hap2 are only
  *partially* phased without Hi-C or trio data, so a haplotype-pair Merqury run has
  limited value right now.
  If Hi-C data arrives and the haplotypes become properly phased, move `reads_1` to
  the `angler_hap1` and `angler_hap2` rows instead, and drop it from `angler_final`.

- **Only the deliverable assemblies are in the sheet.** `angler_final` is the
  post-purge_dups assembly and is what gets published/submitted - every headline number
  must describe it, and NCBI wants the FCS screens run on the submitted assembly
  specifically. hap1/hap2 stay because they are alternative deliverables and are needed
  for the haplotype-consistency check.
  The pre-purge `angler_primary` (`results/decontam/angler.clean.fasta`) was dropped on
  2026-08-25: it is an intermediate, not a deliverable, and a report column for it only
  invites someone quoting the wrong numbers. Its stats are already recorded in
  `doc/diary.md`, so nothing is lost by leaving it out.

- **Adding or removing a row is not free**, even though `nf-asmqc.sh` resumes by
  default. Most modules are per-assembly and stay cached, but
  `NCBI_FCS_GX_SCREEN_SAMPLES` runs on *all samples* jointly (~47 min), so its cache
  key covers the whole sample set and any change to the sheet re-runs it in full.
  Get the sheet right before submitting.

- Optional columns not used here: `gff3` (no annotation yet), `monoploid_ids` and
  `synteny_labels` (LAI and synteny are skipped), `maternal_*`/`paternal_*` (no trio).
