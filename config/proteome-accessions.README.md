# Donor proteomes for evidence-based gene annotation

Accessions in `proteome-accessions.txt`, downloaded by Part D step 1 in `run/run_annot.md`,
where the `Tag` below is prefixed onto every header of that proteome.

There is no ceratioid genome or transcriptome anywhere, so the closest
available protein evidence is a single other Lophiiformes suborder, Antennarioidei.

## Lophiiformes (same order, suborder Antennarioidei)

| Accession         | Tag      | Species                                       | Annotation                                                        |
| ----------------- | -------- | --------------------------------------------- | ----------------------------------------------------------------- |
| `GCF_040054535.1` | `ANTSTR` | *Antennarius striatus* (striated frogfish)    | RefSeq RS_2024_09, RNA-seq supported, 21,475 protein-coding genes |
| `GCA_013358685.2` | `ANTMAC` | *Antennarius maculatus* (warty frogfish)      | Vertebrate Genome Laboratory, GB_2025_09_20, 21,277 genes         |
| `GCF_040956055.2` | `BRAHIR` | *Brachionichthys hirsutus* (spotted handfish) | RefSeq RS_2026_04, 20,655 protein-coding genes                    |

The first two are congeners (Antennariidae); *Brachionichthys* is the sister
family Brachionichthyidae. There is no annotated donor from any other suborder.

*Chaunax* spp., *Halieutopsis* and *Solocisquama* are phylogenetically closer,
and *Lophius* is the outgroup to the rest of the order, but none of these assemblies has a proteome:

| Accession         | Species                    | Submitter                     |
| ----------------- | -------------------------- | ----------------------------- |
| `GCA_037577475.1` | *Chaunax* sp. Z400         | Inst. of Oceanology, CAS      |
| `GCA_977071325.1` | *Chaunax flavomaculatus*   | Genoscope (ATLASea)           |
| `GCA_058705565.1` | *Halieutopsis* sp. Z572    | Inst. of Oceanology, CAS      |
| `GCA_058705505.1` | *Solocisquama* sp. Z669    | Inst. of Oceanology, CAS      |
| `GCA_037951165.2` | *Lophius americanus*       | Canada (CBP)                  |
| `GCA_009660295.1` | *Lophius piscatorius*      | (contig-level)                |

## Percomorph outgroups (well-curated RefSeq annotations)

| Accession         | Tag      | Species                                             | Protein-coding genes | Annotation  |
| ----------------- | -------- | --------------------------------------------------- | -------------------- | ----------- |
| `GCF_901000725.3` | `TAKRUB` | *Takifugu rubripes* (torafugu)                      | 22,090               | RS_2026_03  |
| `GCF_964276395.1` | `GASACU` | *Gasterosteus aculeatus* (three-spined stickleback) | 22,899               | RS_2025_12  |
| `GCF_053564925.1` | `ORYLAT` | *Oryzias latipes* (medaka)                          | 23,581               | RS_2026_01  |

Listed closest-first. *Takifugu* is the best available outgroup: Tetraodontiformes
is the sister order of Lophiiformes. Stickleback and medaka are progressively more
distant, but both carry unusually deeply curated, RNA-seq-supported annotations.
A marginally closer percomorph (*Sparus*, *Larimichthys*) would trade that curation
depth for a small gain in divergence, so neither is worth substituting in.

## Why six and not just the closest one

The GALBA benchmark measured a ~4 percentage-point drop in gene-level F1 when a
single protein donor is used instead of a set, and used a minimum of three donor
proteomes per target species. The Tiberius evidence pipeline additionally merges
in the OrthoDB v12 `Vertebrata` partition, which it downloads itself.

## Why the headers are tagged

That OrthoDB partition is 6.2 GB gzipped, so the combined protein DB crosses the
1M-protein threshold at which the pipeline's `PREPROCESS_PROTEINDB` step runs a
DIAMOND filter that keeps only the top 13 *species* - identified as everything
before the first `_` in the header, i.e. OrthoDB's `101020_0:000003` format. Raw
NCBI accessions are mis-parsed by that rule: `XP_`/`NP_` proteins collapse into
two pseudo-species, and *A. maculatus*'s `KAN...` accessions have no `_` at all,
which makes every one of its proteins its own "species" and drops the whole
proteome. The per-species tag added in step D1 makes all six parse correctly.
