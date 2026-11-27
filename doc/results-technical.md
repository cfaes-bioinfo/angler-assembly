# Annotation of the *Oneirodes acanthias* genome

## 1. Constraints and context

No RNA-seq, and none obtainable. SRA has 24 RNA-seq runs for the whole order
Lophiiformes and zero for any ceratioid, plus zero TSA transcriptome assemblies.
Cross-species RNA-seq at this divergence is not usable as splice evidence. That
rules out BRAKER3 and is why the pipeline is built on protein evidence plus
deep-learning *ab initio* prediction.

No ceratioid genome assembly has been deposited at INSDC — checked 2026-09-01,
zero assemblies for Ceratioidei at NCBI and at ENA — and none has been published,
so this is the first. Deep WGS reads for other ceratioids do exist and are
inventoried in §10.

The *annotated* relatives available are all in one other Lophiiformes suborder,
Antennarioidei, which puts all three at about the same distance from *Oneirodes*:

| Accession | Species | Annotation | Protein-coding genes |
| --- | --- | --- | --- |
| `GCF_040054535.1` | *Antennarius striatus* (striated frogfish) | RefSeq RS_2024_09, RNA-seq supported | 21,475 |
| `GCF_040956055.2` | *Brachionichthys hirsutus* (spotted handfish) | RefSeq RS_2026_04 | — |
| `GCA_013358685.2` | *Antennarius maculatus* | VGL GB_2025_09_20 | — |

*Chaunax* and *Halieutopsis* assemblies are phylogenetically closer to Ceratioidei
than *Antennarius* is — Chaunacidae is the ceratioid sister lineage — but none of
them is annotated, so they are useless as protein donors. Crown Ceratioidei is
early Paleogene (~55 Ma) and the split from Antennarioidei is older still: the
crown of the order as a whole is 87.7 Ma (95% HPD 71.7–106.0; Brownstein et al.
2024, Curr Biol 34:2541). These donors are same-order but not close. Expect
conserved genes to be anchored well and lineage-specific / fast-evolving families
— vision, immunity, anything to do with the bioluminescent esca — to be served
poorly.

---

## 2. Repeat annotation and soft-masking — Earl Grey 7.3.1

Earl Grey wraps RepeatModeler2 → RepeatMasker and adds automated consensus
curation (TEstrainer) and annotation defragmentation. Against RepeatModeler2 it
classifies TEs equally well but produces markedly less fragmented annotations,
which matters here because the repeat GFF is used to filter TE-derived gene models.

> **41.53% of the genome soft-masked.**

| Class               | % Genome |
| ------------------- | -------- |
| DNA                 | 14.04    |
| Unclassified        | 9.45     |
| LINE                | 9.40     |
| LTR                 | 4.68     |
| Simple/microsat/RNA | 3.15     |
| SINE                | 0.56     |

---

## 3. Gene prediction — Tiberius v2 evidence pipeline

### Protein evidence

Six donor proteomes (265,668 proteins), concatenated with species-tagged headers:
three Lophiiformes (*A. striatus*, *A. maculatus*, *B. hirsutus*) and three
percomorph outgroups (*Gasterosteus aculeatus*, *Takifugu rubripes*, *Oryzias
latipes*). Several rather than just the closest, because the GALBA paper measured
a ~4 pp drop in gene-level F1 from using a single donor, and used a minimum of
three. The pipeline additionally downloads and merges the OrthoDB v12
`Vertebrata` partition itself.

### Why Tiberius

BRAKER3 needs RNA-seq. Of what remains, the Tiberius v2 evidence pipeline is the
one tool built for exactly this data situation, so it was run as *the* plan, not
as one of several parallel attempts. Tiberius is an end-to-end deep-learning gene
finder (CNN + biLSTM + differentiable HMM); v2 added the `Vertebrata` model that
makes it applicable outside mammals. In the 33-species clade benchmark it beat
every other *ab initio* method in every clade tested.

The decisive part is the Nextflow evidence pipeline,
where proteins are required and RNA-seq optional:
miniprot aligns the donor proteomes, miniprot_boundary_scorer and miniprothint
turn the alignments into high-confidence structures, Tiberius annotates genome
chunks on GPUs, and the two branches are merged.

- The `vertebrates` model **does not use soft-masking**, so this step does not
  depend on §2. It also means TE ORFs can be predicted as genes — hence §4.1.
- Needs a GPU with compute capability ≥ 8.0, so it ran on OSC **Ascend** (A100),
  not Pitzer (V100 only).

> **Result: 25,575 genes / 33,747 transcripts.**

Two caveats that are easy to get wrong:

- This is the **evidence-merged** GFF (`tiberius_train.gff3`), not the ab-initio
  intermediate (`tiberius.gff3`, 26,539 genes / 26,539 transcripts). The script's
  completion summary reports counts for the ab-initio file only. The
  discriminators are the isoform count (transcripts must exceed genes) and the
  source column (18,480 `Tiberius` / 6,543 `Tiberius,miniprot_scorer` / 552
  `miniprot_scorer`).
- **Neither file has UTRs**, in this or any protein-only run: Tiberius predicts
  CDS/intron/intergenic, miniprot alignments cannot define untranslated ends, and
  the pipeline's UTR-bearing branch only runs in RNA-seq/IsoSeq modes.

---

## 4. Mitochondrial annotation

MitoHiFi's raw annotation has 44 genes against the canonical vertebrate 37
(13 CDS + 2 rRNA + 22 tRNA). That complement is a strong convention, not a rule:
lineage-specific tRNA duplications and losses are documented in fishes, so a
surplus call is not an artefact merely because it is a surplus. Each was scored
on its own evidence, and the release carries **39 genes: 13 CDS, 2 rRNA, 24 tRNA**.

**The counting argument is not sufficient.** MitoHiFi's `shared_genes.tsv` counts
isotypes in our contig against the reference and does reach 7 surplus calls, but
it cannot separate artefact from duplication, because the reference has the same
blind spot: RefSeq's NC_013871.1 annotation records the congener's second tRNA-Met
as an unnamed 111 bp "spacer", so a real duplication shared by both genomes shows
up as a surplus in ours. The calls were therefore re-scored with tRNAscan-SE
v2.0.13 in vertebrate-mito mode (`-M vert`), run on NC_013871.1 as a control.
The 22 canonical tRNAs score 62.3-114.7.

| MitoFinder call | Coordinates | tRNAscan-SE | Verdict |
| --------------- | ----------- | ----------- | ------- |
| tRNA-Pro, in COX2, opposite strand | 7863-7927 | not called | artefact, dropped |
| tRNA-Ala, control region | 18682-18761 | not called | artefact, dropped |
| tRNA-Cys, control region | 18719-18793 | not called | artefact, dropped |
| tRNA-Glu, ND6..CYTB array | 16317-16372 | 39.3 | degenerate, dropped |
| tRNA-Glu, ND6..CYTB array | 16569-16624 | 35.7 | degenerate, dropped |
| tRNA-Met, tRNA-Met..ND2 array | 4080-4150 | 93.0 | genuine, **kept** |
| tRNA-Met, tRNA-Met..ND2 array | 4191-4261 | 92.1 | genuine, **kept** |

- **The three artefacts.** The COX2 call is GC-rich sequence with no resemblance
  to the real tRNA-Pro at 17842-17911. The control-region pair, which overlaps
  itself by 43 bp, sits in a 23 bp satellite tandem repeat
  (`ACACTAGTGTAAGTGTGCGCTTT` x): not tRNAs at all. The genuine Ala and Cys are in
  the WANCY cluster (Trp-Ala-Asn-Cys-Tyr, 5307-5690).
- **The two tRNA-Glu** are real but degenerate: 56 bp, truncated by 12 bp at the
  3' end so the acceptor stem is gone, against 68 bp and 95.0 for the intact copy
  at 16053-16120. The congener carries the same degenerate copy (score 36.4),
  which RefSeq also leaves unannotated. Dropped, following that convention.
- **The two tRNA-Met are kept.** The tRNA-Met..ND2 spacer is a perfect 111 bp
  tandem array of three copies: copy 2 is 100% identical to copy 1 at 3969-4039,
  copy 3 differs by 1 bp, and all three fold as intact tRNA-Met. A perfect tandem
  repeat is exactly what an assembler collapses or expands, so HiFi depth was
  checked over the array and is flat (mean 714x against 759x mitogenome-wide),
  with no coverage step at either boundary. tRNAscan-SE calls two copies in the
  congener (93.0, 93.0), so the duplication is shared within *Oneirodes* and only
  the copy number differs. Which copy is the positional homolog is settled by the
  congener, not by adjacency to ND2: our 3969-4039 sits immediately after
  tRNA-Gln, matching NC_013871.1's 3965-4033.

### CYTB was truncated by 427 bp

Comparing every CDS with its congeneric ortholog, 12 of 13 match within 1-8 bp.
CYTB does not: MitoFinder called 17056-17769 (714 bp, 238 aa), which begins
mid-gene at `GCA` — not a start codon.

`blastn` of the congener's CYTB (NC_013871.1:15203-16343) against our mitogenome
places the full-length gene at **16630-17770**, a single HSP covering all 1141 bp
at 99.3% identity. That ORF translates (`transl_table=2`) to 380 aa from an `ATG`
with no internal stops, ending flush against tRNA-Thr at 17771, and its length
leaves the usual 3' truncated stop codon completed by polyadenylation.

The cause is the same repeat that carries the degenerate tRNA-Glu copies: the 5'
end of CYTB lies inside a 252 bp tandem duplication (self-`blastn`: 16072-16447
vs 16324-16700, 97.6%), and a second 155 bp fragment of the CYTB 5' end sits at
16378-16530. MitoFinder's call simply started after the repeat. The sequence was
correct all along; only the annotation was wrong.

### Curation files

All three are keyed on `final_mitogenome.gb` coordinates and carry their reasons:

- `config/mito-drop.txt` — the 5 artefacts above.
- `config/mito-rename.txt` — 6 renames. MitoFinder tags second and later copies of
  an isotype with a trailing digit; the tag is not an NCBI product name. It had
  tagged the genuine WANCY Ala/Cys as `Ala2`/`Cys2` (it matched the control-region
  artefacts first), and the kept tRNA-Met copies as `Met2`. The two Leu and two Ser
  are genuine (Leu-UUR/CUN, Ser-UCN/AGY). All copies of a repeated isotype are
  named identically and distinguished by ID and position, as RefSeq does.
- `config/mito-recoord.txt` — the CYTB correction.

---

## 4. Post-processing the gene set

### 4.1 TE-derived gene models

Needed because Tiberius ran unmasked. Two independent lines of evidence, because
either alone fails in a known way: positional overlap alone kills real genes in
repeat-dense introns and genes with domesticated transposase domains (*RAG1*,
*THAP9*, *PGBD*, *CENP-B*); homology alone misses TE families with no protein
representative in the reference set.

- **Positional:** fraction of each transcript's **CDS** (not gene span — introns
  are repeat-rich in every vertebrate) overlapping the Earl Grey repeat GFF,
  scoring classified repeats (LINE/LTR/DNA/SINE/RC) separately from `Unknown`.
- **Homology:** DIAMOND blastp against RepeatMasker's `RepeatPeps.lib` (E ≤ 1e-10,
  qcov ≥ 30) and against the six donor proteomes (E ≤ 1e-5). `RepeatPeps.lib` is
  **not** in the Earl Grey container — its `share/RepeatMasker/Libraries/` is
  stripped down — so it was copied from a RepeatMasker install on the host.

Decision rule, per transcript; a gene is dropped only when all of its transcripts are:

| Condition                                                                        | Action     |
| -------------------------------------------------------------------------------- | ---------- |
| CDS overlap with **classified** TEs ≥ 0.80                                       | drop       |
| CDS overlap ≥ 0.50 **and** best DIAMOND hit is a TE protein                      | drop       |
| Best hit is a TE protein but a donor hit scores higher (rescue A)                | keep, flag |
| CDS overlap ≥ 0.80 but **no** TE-protein hit and donor bitscore ≥ 100 (rescue B) | keep, flag |
| CDS overlap ≥ 0.50 only against `Unknown` repeats, no TE-protein hit             | keep, flag |
| otherwise                                                                        | keep       |

Rescue B was added during the run: rescue A on its own is partly circular,
because a donor proteome contains TE proteins too, so a donor hit can be one TE
copy rescuing another. Gating on an absolute bitscore rather than on "has a donor
hit" is what makes it a real rescue.

> **25,575 → 23,591 genes / 33,747 → 31,560 transcripts.**
> 2,187 transcripts dropped (6.5%), 1,691 kept and flagged, 1,299 kept by a rescue.

**Check on the filter itself:** BUSCO on the filtered proteome is identical to
the unfiltered one (C 97.7%, all isoforms), so the filter is not removing real genes.

### 4.2 Broken CDS

`gffread -V -J` counts 2,936 of 31,560 transcripts as invalid. All of them come
from `miniprot_scorer` (the evidence-merge branch), all are missing a start codon
with **no internal stop codons**, and most are alternate transcripts of genes that
also have a valid one. They are kept, and tagged in the release (§6).

### 4.3 Standardisation and sequences

AGAT 1.7.0 `agat_convert_sp_gxf2gxf.pl` infers missing exon features, fixes
`Parent` relations and sorts; the wrapper also retypes CDS-bearing `transcript`
features as `mRNA`. Then `gffread` writes CDS / protein / transcript FASTA
**without** `-J`/`-V`, so the FASTA matches the GFF3 one-to-one and nothing is
dropped from the release silently.

> 333,799 exon / 333,799 CDS / 31,560 mRNA / 23,591 gene.

Release IDs are *not* assigned by AGAT (`agat_sp_manage_IDs.pl`, as originally
planned) but by `build-release-gff3.py` in §6, which numbers coding and non-coding
genes together in one coordinate order.

---

## 5. Non-coding RNA

All three searches run on the **unmasked** assembly, because tRNAs, snoRNAs and many lncRNA
families sit inside repeats and masking would discard exactly what is being
searched for. The cost of that choice is SINE-derived tRNA pseudogenes, which the
tRNAscan-SE filter removes.

Scope is tRNA, rRNA, snRNA/snoRNA and miRNA; **no lncRNA**, because that needs RNA-seq.
miRNAs come from Rfam `mir-*` models rather than a miRBase homology search.

- **tRNAs — tRNAscan-SE 2.0.13** (`-E`, eukaryotic mode), then
  `EukHighConfidenceFilter`, which is what separates the plausible functional set
  from SINE-derived copies and pseudogenes. **5,648 raw → 647 high-confidence**
  (0 pseudogenes; 31 have an intron). The filter writes no GFF, so
  `scripts/trnascan-hc-gff.awk` rebuilds one. Mitochondrial tRNAs are taken from
  the 44-gene MitoHiFi annotation rather than re-predicted.
- **rRNAs — barrnap** (`--kingdom euk`), 492 in the release. Coarse, and treated
  as the quick pass; the rDNA-array contigs identified during decontamination
  produce many partial hits.
- **Other families — Infernal `cmscan` vs Rfam**, as a Slurm job array over
  per-contig chunks (a full-Rfam scan over 674 Mb is hundreds to thousands of
  CPU-hours). `--cut_ga` uses Rfam's curated per-family thresholds, the only
  defensible cutoff; `-Z 1348.6` (2 × 674.3 Mb) must be the **whole-genome** size
  even when scanning a chunk, or per-chunk E-values are inconsistent; `--fmt 2` +
  `--clanin` give the `olp` column, and rows marked `=` (a lower-scoring hit
  overlapping a better one in the same clan) are dropped on merge.

  > **12,787 hits → 1,555 kept (12.2%), across 236 of 248 families.**

  11,190 were dropped as redundant with a dedicated tool (rRNA and tRNA families,
  which come from barrnap and tRNAscan-SE instead) and 42 more on TE overlap.
  `UnaL2` (RF00436) is also dropped: its Rfam description is "UnaL2 LINE 3'
  element", i.e. a transposon component, which belongs to Earl Grey's annotation.

---

## 6. The release GFF3

`build-release-gff3.sh` combines the coding GFF3 with the tRNA, rRNA and Rfam
GFF3s into one sorted `Oacanthias_v1.0.gff3`, with distinct `source` fields per
tool so any class can be extracted again. Only the coding set arrives as a usable
GFF3; the others need parents, IDs, or an SO term invented for them:

| Set    | Tool        | Arrives as                         | Needs                         |
| ------ | ----------- | ---------------------------------- | ----------------------------- |
| coding | AGAT        | gene / mRNA / exon / CDS           | nothing                       |
| tRNA   | tRNAscan-SE | tRNA / exon                        | gene parent                   |
| rRNA   | barrnap     | rRNA only, and no `ID` at all      | gene parent, exon, ID         |
| ncRNA  | cmscan      | one flat line, col 3 = Rfam family | gene parent, exon, an SO term |

Gene IDs (`OACA_*`) are numbered in coordinate order and step by 10, so genes can
be inserted later without renumbering. Exons are numbered in transcription order,
as RefSeq does.

> **26,176 genes / 34,145 transcripts / 336,413 exons / 333,796 CDS segments**
> = 23,590 protein-coding + 647 tRNA + 492 rRNA + 1,447 other ncRNA.

The tRNA count is below published fish-genome counts, but those are produced in
three different ways and only the third is comparable:

| Source                           | Count           | How it was produced                       |
| -------------------------------- | --------------- | ----------------------------------------- |
| *Chaunax* sp. (Lophiiformes)     | 2,462           | raw tRNAscan-SE v1.3.1                    |
| *Chelidonichthys spinosus*       | 6,326           | raw tRNAscan-SE v1.3.1                    |
| *A. striatus* RefSeq             | 1,555           | tRNAscan-SE 2.0.12, no HC filter          |
| *B. hirsutus* RefSeq             | 1,438           | tRNAscan-SE 2.0.12, no HC filter          |
| GtRNAdb teleosts                 | 434-8,676       | tRNAscan-SE 2.0 + `EukHighConfidenceFilter` |
| **This annotation**              | **647**         | tRNAscan-SE 2.0.12 + `EukHighConfidenceFilter` |

- **v1.3.1 predates the filter.** `EukHighConfidenceFilter` ships with
  tRNAscan-SE 2.0, so the two genome notes did not skip it - it did not exist in
  the version they ran. Whether their counts are dominated by SINE-derived
  copies and pseudogenes is not something either paper reports.
- **RefSeq sits in between.** Every tRNA in `GCF_040054535.1` carries
  `inference=COORDINATES: profile:tRNAscan-SE:2.0.12` and none is flagged
  `pseudo=true`, so tRNAscan-SE's own pseudogene calls are dropped but the
  high-confidence filter is not applied. The like-for-like number on our side is
  the 868 non-pseudogene raw predictions, not the 647.
- **Same filter, same range.** GtRNAdb runs this filter over whole genomes and
  publishes the high-confidence set: fugu 532, tetraodon 434, Nile tilapia 621,
  medaka 1,003, Atlantic cod 1,169, stickleback 2,046, zebrafish 8,676. 647 is
  unremarkable among percomorphs, including three of this project's own outgroup
  species. Those GtRNAdb runs use older assemblies (medaka 2017, tilapia 2012,
  stickleback 2006), so they carry that assembly's repeat content, not today's.

The GtRNAdb and RefSeq counts above are collected by `scripts/trna-counts-ref.sh`
into `results/trnascan/compare/trna-counts-ref.tsv`; the two genome-note counts
are quoted from the papers (*Chaunax* sp.: `10.1038/s41597-024-04245-5`;
*C. spinosus*: `10.1038/s41597-023-02357-y`).

### Decisions baked into the merge

- **Rfam family types come from Rfam's `family` table, not from `Rfam.cm`.**
  cmscan says which family a hit belongs to, not what kind of thing that family
  is, and the CM models carry `ACC`/`NAME`/`DESC` but no type.
  `rfam-download-types.sh` fetches the table (4,227 families; all 236 in the
  filtered set found).

- **100 Rfam hits are held out of the gene set**, into
  `$release.cis-reg.gff3`. Their Rfam type is `Cis-reg`, not `Gene`: Histone 3'UTR
  stem-loop (35), K_chan_RES (31), IRE (12), GABA3 (9), SECIS (3), a riboswitch
  (3), an antizyme frameshift element (3), four others. Four independent lines of
  evidence say this is standard: Rfam itself distinguishes RNA genes from mRNA
  cis-regulatory elements by design; Ensembl filters non-gene biotypes out
  explicitly; RefSeq does not annotate them at all (`GCF_040054535.1` has zero
  `regulatory`/`stem_loop`/`misc_feature` entries, and EGAP takes only rRNA,
  snoRNA and snRNA from Rfam); and our own data agrees without being told — the
  elements that live inside coding sequence overlap a protein-coding exon at 100%
  (K_chan_RES 31/31, GABA3 9/9, Antizyme_FSE 2/3) against 8/1,455 (0.5%) for the
  ncRNA genes. They are kept in their own file rather than dropped, because the
  hits are real and the 3'UTR elements become locatable once UTRs exist. The file
  is typed the way INSDC types such elements (`regulatory` with a
  `/regulatory_class`, or `stem_loop`), driven by the Rfam type string rather than
  a hand-written list, with `note=` quoting Rfam's description verbatim. They get
  their own stable IDs (`OACA_REG_*`) in the same `id-map.tsv`.

- **8 Rfam ncRNA genes that overlap a protein-coding exon are dropped** (1 U1,
  1 Metazoa_SRP, 1 NBR2, 1 bZIP, 4 miRNAs), as Ensembl does: inside a coding exon
  a structural match is far more likely to be the exon's own structure.
  `--keep_ncrna_in_cds` turns this off.

- **The 491 miRNAs are kept**, following Ensembl rather than NCBI. EGAP imports
  miRNAs from miRBase and takes only rRNA/snoRNA/snRNA from Rfam, which is why
  `GCF_040054535.1` has no miRNA at all.

- **The 2,935 5'-incomplete transcripts are kept and tagged `cds_start_NF`**, the
  GENCODE/Ensembl attribute meaning "the coding region start could not be
  confirmed". NCBI's `partial=true` + `start_range=` is the wrong instrument: NCBI
  uses it to mean the feature runs off the end of the sequence (all 36 partial
  mRNAs in `GCF_040054535.1` carry a range), whereas only 2 of our 2,935 sit
  within 10 kb of a contig end. The sequence is there; it is the prediction that
  stops short. The builder finds them by reading the first codon from the genome
  rather than trusting a source label, and the set it tags is identical,
  transcript for transcript, to the set `gffread -J -V` rejects. 0 transcripts
  needed `cds_end_NF` — every model ends in a stop codon.

- **One gene model is excluded outright** via `config/exclude-genes.txt`:
  `gene_016971`, a shadow ORF antisense to `ddx19a` (§8). Models are listed by the
  tool's own `orig_id`, because release IDs are assigned only after the drop.

---

## 7. Evaluation of the gene set

> Compleasm on the assembly: 7,145/7,207 = **99.1%** complete.
> BUSCO on the longest-isoform proteome: **95.5%**.
> ⇒ ~3.6 points lost in gene prediction, which is what having no RNA-seq costs.

| Measure (one protein per gene) | Angler | *A. striatus* RefSeq |
| ------------------------------ | ------ | -------------------- |
| BUSCO actinopterygii_odb12, C  | 95.5%  | 98.2%                |
| BUSCO duplicated               | 1.0%   | 0.9%                 |
| OMArk conserved HOGs, S+D      | 93.5%  | 96.7%                |
| psauron (all isoforms)         | 98.4   | 98.9                 |

**Compare like with like — one protein per gene on both sides.** BUSCO on all
40,111 *A. striatus* isoforms gives C 98.6% but D 38.8%. All four odb12 runs:

   | Species       | all isoforms | one per gene | cost |
   | ------------- | ------------ | ------------ | ---- |
   | Angler        | 97.7%        | 95.5%        | −2.2 |
   | *A. striatus* | 98.6%        | 98.2%        | −0.4 |

Reducing to one protein per gene costs our annotation five times what it costs
RefSeq: 133 markers go Complete/Duplicated → Missing, i.e. for those genes the
*longest* transcript is not the best model and a shorter sibling is — the same
picture as the 2,936 miniprot models with no start codon (§4.2).

---

## 8. Functional annotation

### What this phase adds

| Attribute       | Example              | Where it comes from                                           |
| --------------- | -------------------- | ------------------------------------------------------------- |
| `Name` / `gene` | `myh7`               | gene symbol, transferred from a teleost RefSeq donor          |
| `product`       | `myosin-7`           | protein name, transferred from a donor or built from a domain |
| `Ontology_term` | `GO:0003774`         | eggNOG orthologous group, InterProScan                        |
| `Dbxref`        | `InterPro:IPR001609` | InterProScan, UniProt                                         |
| `ec_number`     | `4.1.1.15`           | eggNOG                                                        |

### Evidence sources, and what each is allowed to contribute

| Source | May contribute | May not contribute | Why |
| --- | --- | --- | --- |
| *A. striatus* RefSeq (`GCF_040054535.1`) | symbol, product | — | best-annotated close relative: same suborder as *B. hirsutus*, but RNA-seq supported |
| Zebrafish RefSeq (`GCF_052040795.1`) | symbol, product | — | the reference teleost nomenclature (ZFIN) |
| Swiss-Prot | product, UniProt xref | **symbol** | reviewed, but its symbols are dominated by upper-case mammalian nomenclature, which is not teleost nomenclature |
| eggNOG 7 (v3.0.0-beta6) | GO, KEGG, EC, PFAM, COG | product, symbol | v3 dropped `Description`; `Preferred_name` is recorded but not asserted |
| InterProScan 5.78-109.0 | InterPro/PFAM xrefs, GO, a last-resort product | symbol | a domain says what a protein contains, not which gene it is |
| AntiFam (within InterProScan) | a flag on the gene | anything positive | a hit means the model resembles a known family of non-proteins |

Donor tables: *A. striatus* 40,111 proteins / 21,475 genes / 14,314 named;
zebrafish 94,003 proteins / 28,415 genes / 22,238 named. The two RefSeq donors
are searched in that order, so a name from the same-order relative wins over one
from zebrafish; Swiss-Prot is third and supplies a product only where neither
produced one. InterProScan matched 31,078 proteins with ≥ 1 signature. eggNOG
offered a name for 10,138 transcripts that was deliberately **not** used.

### The transfer rules

Implemented in `scripts/merge-func-annot.py`.

**Reciprocal best hits, not best hits.** Every donor is searched both ways with
DIAMOND (`--sensitive`, E ≤ 1e-5), and `scripts/rbh.py` labels each of our
proteins `RBH` when the donor's best hit comes back to it and `forward_best` when
it does not. This matters more in fish than elsewhere: the teleost-specific
duplication left most genes in two copies, and a one-way best hit cannot tell
which copy it found. Floors for a hit to count at all: 30% identity, 50% query
coverage in a single HSP, E ≤ 1e-5.

**A symbol is a claim of identity.** Asserted only from an `RBH` to a RefSeq
donor, at ≥ 50% identity, covering ≥ 70% of **both** proteins.

**One symbol, one gene.** When two genes claim the same symbol the better hit
keeps it and the others are left unnamed, with the collision recorded
(`symbol_status=dropped_collision`). No `a`/`b` suffixes are invented: which copy
is `myh7a` and which is `myh7b` needs a phylogeny, not a best hit.

**A product is a description**, so weaker evidence is allowed, in this order:
RefSeq donor `RBH` → RefSeq donor one-way best hit → Swiss-Prot → an InterPro
domain name (`<X> domain-containing protein`) → `hypothetical protein`. The tier
beats the donor order deliberately: a reciprocal hit to zebrafish is better
evidence than a one-way hit to *A. striatus*.

**Placeholders are not names.** RefSeq `LOC*` and "uncharacterized protein", ZFIN
clone-derived `zgc:`/`si:dkey-`/`wu:` symbols, bare accessions and Ensembl IDs are
recognised and dropped rather than transferred. The **product** is still taken —
RefSeq gives `LOC137595544` the product "golgin subfamily A member 6-like protein
7", which is informative even though the symbol is not. `isoform X2` suffixes and
`LOW QUALITY PROTEIN:` prefixes are stripped, since they describe the donor's own
model.

**Isoforms inherit.** A transcript with no evidence of its own takes its gene's
product, which is what RefSeq does with its own isoforms.

**eggNOG is filtered by its own confidence.** Fields whose
`annotation_confidence` character is worse than `m` are dropped; `-` means the
tool recorded no confidence, and those are kept and counted separately.

**An EC number on an unnamed protein is dropped** from the GFF3 (and kept in the
table): if we cannot say what the protein is, we should not assert which reaction
it catalyses. NCBI's validator objects to it too.

### Outputs and counts

Two GFF3s come out of the merge: the full one, with the source of every decision
recorded in extra attributes (`symbol_source`, `product_source`), and a submission
subset reduced to the attributes and databases INSDC accepts, with `/product` on
every tRNA and ncRNA feature (INSDC requires one, and the bare Rfam family name —
`U2`, `mir-430` — is an identifier rather than a product name, so the class word is
prefixed). The submission subset is not the release file; it is the `table2asn`
input if the assembly goes to GenBank. The wrap-up diffs every attribute in it
against the allowlist the Python script prints with `--print_submission_attrs`, and
the job fails on anything not on the list, so the two cannot drift apart.

| File | Contents |
| --- | --- |
| `Oacanthias_v1.0.func.gff3` | the release annotation, with functional attributes and their sources |
| `Oacanthias_v1.0.func.submission.gff3` | the same, reduced to INSDC-safe attributes and databases |
| `Oacanthias_v1.0.func.tsv` | one row per transcript: what every source said, and what was used |
| `Oacanthias_v1.0.func.genes.tsv` | one row per gene: symbol, product, sources, collisions, AntiFam flags |
| `Oacanthias_v1.0.func.report.txt` | counts per source and per decision, AntiFam list, over-long product names |

> - Protein-coding genes: **23,590**
> - Genes with a symbol: **14,316 (60.7%)**
> - Genes with a product name: **21,615 (91.6%)**
> - Genes left as `hypothetical protein`: **1,975**
> - Genes with an AntiFam hit: **0**

### The one AntiFam hit, and why it was removed

The first pass flagged `OACA_167100` / `ANF00149`. An AntiFam hit means the
protein matches a family of things that are *not* proteins, so these are
candidates for removal rather than annotation. This one is a shadow ORF on the
antisense strand of its neighbour, on four independent lines of evidence:

1. **Position.** `ptg000016l_1:29,913,686-29,914,348` on the minus strand,
   entirely inside `OACA_167090` = `ddx19a` (plus strand), an ATP-dependent RNA
   helicase, with its three exons mirroring ddx19a's exons 6–8.
2. **The AntiFam family is the matching one**, not a chance cross-kingdom hit:
   ANF00149 is "Shadow ORF (opposite *cshA*)", and *cshA* is a bacterial DEAD-box
   RNA helicase — so the family is antisense-of-a-DEAD-box-helicase, which is
   exactly this locus (E = 3.9e-10 over residues 2–88 of 154).
3. **psauron agrees without being told:** in-frame score 0.006 and
   `reverse_frame1` 0.999 for the shadow ORF, against 0.997 in-frame for ddx19a.
4. **No homology support:** 0 DIAMOND hits at `--sens sensitive`, E ≤ 1e-5 against
   *A. striatus*, zebrafish or Swiss-Prot; no start codon; no symbol, product or
   GO term.

It is now in `config/exclude-genes.txt` and dropped by `build-release-gff3.sh`,
which is why the release has 23,590 coding genes rather than 23,591.

---

## 9. Limits worth stating in the methods

- **No RNA-seq.** The 3.6 pp gap between genome-level Compleasm (99.1%) and
  protein-level BUSCO (95.5%) is not all of it attributable: a genome-mode score
  runs higher than an annotation-derived one whatever the evidence. The like-for-like
  figure is 95.5% against 98.2% for the RNA-seq-supported *A. striatus* RefSeq
  proteome, so 2.7 pp. There are no UTRs, and isoform structure is limited to what
  miniprot alignments support.
- **Every functional name is transferred by similarity** from a species that
  diverged tens of millions of years ago. Conserved genes are well served; the
  fast-evolving and lineage-specific families — for a deep-sea anglerfish, vision,
  immunity, and anything to do with the bioluminescent esca — are exactly the ones
  where the transfer fails, and where `hypothetical protein` is the honest answer.
- **The a/b assignment within a teleost duplicate pair is not resolved.** Symbols
  are assigned per gene from a best-hit relationship; §8 quantifies the rate
  (157 of 10,888 scoreable genes in the *A. striatus* test).
- **eggNOG-mapper 3.0.0-beta6 is a beta release.** The version, the eggNOG data
  version and the per-field confidence filter are recorded with the output.
- **`Unknown` is a large share of the Earl Grey library**, so an overlap with an
  unclassified de-novo consensus is weaker evidence than one with a named element;
  the TE filter treats the two differently for that reason.

---

## 10. Other ceratioid data in the public archives

Checked 2026-09-01: NCBI Datasets `genome/taxon/Ceratioidei`, and the ENA portal
`tax_tree(206105)` over `assembly`, `wgs_set`, `analysis` and `read_run`.

- **Assemblies: none.** Zero Ceratioidei assemblies at NCBI, zero
  assembly/WGS-set/analysis records at ENA. Nor is there a published one: a Europe
  PMC abstract search for anglerfish plus genome assembly returns only
  *Lophius litulon* (Lophioidei).
- **WGS reads: 77 runs over 22 species**, in five studies. Eleven of those species
  carry 60–500 Gb of Illumina each:

  | Species                    | Gb  | Species                   | Gb  |
  | -------------------------- | --- | ------------------------- | --- |
  | *Ceratias holboelli*       | 498 | *Ceratias tentaculatus*   | 116 |
  | *Haplophryne mollis*       | 420 | *Gigantactis cheni*       | 99  |
  | *Cryptopsaras couesii*     | 296 | *Melanocetus johnsonii*   | 94  |
  | *Photocorynus spiniceps*   | 270 | *Diceratias pileatus*     | 73  |
  | *Ceratias uranoscopus*     | 190 | *Himantolophus appelii*   | 60  |
  | *Gigantactis vanhoeffeni*  | 159 |                           |     |

  51 of the 77 runs are PRJNA578585 (Swann et al. 2020, Science 369:1608), covering
  ten of those eleven species; *G. cheni* and most of *G. vanhoeffeni* are
  PRJNA996492. Swann et al. reported pseudogenization of *rag1*, *rag2* and *aicda*
  from these reads but deposited no assemblies anywhere, and their Zenodo record
  (3835870) holds only aligned amino acid sequences of 946 exon loci for 13
  anglerfish species. The other 11 species are 0.1–10 Gb skims (PRJNA720393,
  PRJNA1211801, PRJNA348720).
- **Target capture: 146 UCE runs**, from the anglerfish phylogenomic projects,
  including SRR27929476 for *O. acanthias* itself (0.93 Gb, PRJNA1074427).
- **RNA: nothing.** Zero runs with `biomol_rna`, zero TSA transcriptome assemblies.

For downstream work: the Swann et al. reads are deep enough to assemble against
this genome as a reference, which is the route to gene-family comparisons
(immunity, vision, esca) inside Ceratioidei rather than across the order. They are
Illumina, so those would be short-read contig assemblies compared against a HiFi
one, and repeat-rich or recently expanded gene families will not be comparable.
