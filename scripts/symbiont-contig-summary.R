#!/usr/bin/env Rscript
# Summarize the evidence for each candidate bacterial contig in one table:
# length, GC, circularity, HiFi read depth, FCS-GX and Kraken2 calls,
# best skani ANI hit, best BLAST hit (query coverage and identity), and group.
#
# BLAST identity is computed over a non-redundant set of HSPs: per contig and
# reference genome, HSPs are accepted in order of bitscore and skipped if they
# overlap an accepted HSP on the query. This keeps repeated elements (e.g. IS
# copies) from lowering the identity of the orthologous alignment.
#
# Usage:
#   Rscript scripts/symbiont-contig-summary.R \
#     --contigs results/symbionts/candidate-contigs.fasta \
#     --groups config/symbiont-groups.tsv \
#     --fcs results/fcs-gx/angler.bp.p_ctg.fcs_gx_report.txt \
#     --kraken results/kraken-asm/angler.main.txt \
#     --kraken_report results/kraken-asm/angler.report.txt \
#     --coverage results/minimap/angler.bp.p_ctg.coverage.tsv \
#     --skani results/symbionts/skani/per-contig.tsv \
#     --blast results/symbionts/blast/candidates-vs-refs.tsv \
#     --ref_meta_dir results/symbionts/refs \
#     -o results/symbionts/contig-summary.tsv

suppressPackageStartupMessages(library(tidyverse))

# ---- Parse options ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt_names <- c(
  "--contigs",
  "--groups",
  "--fcs",
  "--kraken",
  "--kraken_report",
  "--coverage",
  "--skani",
  "--blast",
  "--ref_meta_dir",
  "--outfile"
)
opts <- list()
i <- 1
while (i <= length(args)) {
  key <- if (args[i] == "-o") "--outfile" else args[i]
  if (!key %in% opt_names) {
    stop("Unknown option: ", args[i])
  }
  opts[[sub("^--", "", key)]] <- args[i + 1]
  i <- i + 2
}
missing_opts <- setdiff(sub("^--", "", opt_names), names(opts))
if (length(missing_opts) > 0) {
  stop("Missing options: ", paste(missing_opts, collapse = ", "))
}

# ---- Contig lengths and GC ---------------------------------------------------
fasta <- read_lines(opts$contigs)
is_header <- str_starts(fasta, ">")
seq_id <- str_remove(fasta[is_header], "^>") |> str_remove("\\s.*")
contigs <- tibble(
  contig = rep(seq_id, diff(c(which(is_header), length(fasta) + 1))),
  line = fasta
) |>
  filter(!str_starts(line, ">")) |>
  summarise(
    length_bp = sum(nchar(line)),
    gc_pct = round(100 * sum(str_count(line, "[GCgc]")) / length_bp, 1),
    .by = contig
  ) |>
  mutate(circular = if_else(str_ends(contig, "c"), "yes", "no"))

# ---- Read depth, FCS-GX and Kraken2 calls ------------------------------------
depth <- read_tsv(opts$coverage, show_col_types = FALSE) |>
  select(contig = `#rname`, read_depth = meandepth, mean_mapq = meanmapq)

fcs <- read_tsv(
  opts$fcs,
  comment = "#",
  col_names = FALSE,
  col_types = cols(.default = "c")
) |>
  select(contig = X1, fcs_gx_taxon = X8, fcs_gx_cov_pct = X7)

kraken_names <- read_tsv(
  opts$kraken_report,
  col_names = FALSE,
  col_types = cols(.default = "c")
) |>
  transmute(taxid = X7, kraken_taxon = str_trim(X8))
kraken <- read_tsv(
  opts$kraken,
  col_names = FALSE,
  col_types = cols(.default = "c")
) |>
  select(contig = X2, taxid = X3) |>
  left_join(kraken_names, by = "taxid") |>
  select(contig, kraken_taxon)

# ---- Reference genome organism names -----------------------------------------
meta_files <- list.files(
  opts$ref_meta_dir,
  pattern = "^meta_all.tsv$",
  recursive = TRUE,
  full.names = TRUE
)
ref_meta <- map(
  meta_files,
  \(f) read_tsv(f, col_types = cols(.default = "c"))
) |>
  list_rbind() |>
  distinct(acc = `Assembly Accession`, .keep_all = TRUE) |>
  select(acc, organism = `Organism Name`, host = `Assembly BioSample Host`)

# ---- Best skani hit per contig -----------------------------------------------
skani <- read_tsv(opts$skani, show_col_types = FALSE) |>
  transmute(
    contig = str_remove(Query_name, "\\s.*"),
    acc = basename(Ref_file) |> str_remove("\\.fna$"),
    skani_ani = ANI,
    skani_af_query = Align_fraction_query
  ) |>
  slice_max(skani_ani, n = 1, with_ties = FALSE, by = contig) |>
  left_join(ref_meta, by = "acc") |>
  select(
    contig,
    skani_ani,
    skani_af_query,
    skani_ref = acc,
    skani_organism = organism,
    skani_host = host
  )

# ---- Best BLAST hit per contig -----------------------------------------------
# Accept HSPs in bitscore order, skipping any that overlap an accepted one
nonredundant <- function(qstart, qend, bitscore) {
  ord <- order(bitscore, decreasing = TRUE)
  covered <- logical(max(qend))
  keep <- logical(length(qstart))
  for (j in ord) {
    if (!any(covered[qstart[j]:qend[j]])) {
      covered[qstart[j]:qend[j]] <- TRUE
      keep[j] <- TRUE
    }
  }
  keep
}

blast <- read_tsv(
  opts$blast,
  col_names = c(
    "contig",
    "sseqid",
    "pident",
    "length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen"
  ),
  show_col_types = FALSE
) |>
  mutate(acc = str_remove(sseqid, "\\|.*")) |>
  mutate(keep = nonredundant(qstart, qend, bitscore), .by = c(contig, acc)) |>
  filter(keep) |>
  summarise(
    blast_cov_pct = round(100 * sum(qend - qstart + 1) / first(qlen), 1),
    blast_identity = round(weighted.mean(pident, length), 1),
    .by = c(contig, acc)
  ) |>
  slice_max(blast_cov_pct, n = 1, with_ties = FALSE, by = contig) |>
  left_join(ref_meta, by = "acc") |>
  select(
    contig,
    blast_cov_pct,
    blast_identity,
    blast_ref = acc,
    blast_organism = organism
  )

# ---- Combine and write -------------------------------------------------------
groups <- read_tsv(opts$groups, show_col_types = FALSE)

summary_tbl <- contigs |>
  left_join(depth, by = "contig") |>
  left_join(fcs, by = "contig") |>
  left_join(kraken, by = "contig") |>
  left_join(skani, by = "contig") |>
  left_join(blast, by = "contig") |>
  left_join(groups, by = "contig") |>
  arrange(group, desc(length_bp))

write_tsv(summary_tbl, opts$outfile, na = "")
summary_tbl |>
  select(
    contig,
    length_bp,
    read_depth,
    skani_ani,
    blast_cov_pct,
    blast_identity,
    group
  ) |>
  print(n = Inf)
