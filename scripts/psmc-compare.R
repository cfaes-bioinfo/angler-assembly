#!/usr/bin/env Rscript
# Compare PSMC runs, e.g. with different atomic time interval patterns (-p)
# or bin sizes.
#
# Reads the psmc-history.tsv files written by psmc-plot.R (one per pattern)
# and plots Ne over generations for the main mutation rate, one panel per
# run set: its bootstrap replicates (grey) and main run (red),
# plus the main run of the first (reference) pattern as a dashed black line.
#
# Usage:
#   Rscript scripts/psmc-compare.R \
#     --history results/psmc/plot/psmc-history.tsv,results/psmc/plot_split2/psmc-history.tsv \
#     --labels "4+25*2+4+6,2+2+25*2+4+6" \
#     -o results/psmc/plot/psmc-pattern-comparison.png
#
# --label_prefix (default "-p ") is put in front of each label in the panel
# titles and the caption.
# --no_reference (a flag, without a value) omits the dashed reference line.

suppressPackageStartupMessages(library(tidyverse))

# ---- Parse options ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt_names <- c("--history", "--labels", "--label_prefix", "--outfile")
opts <- list(label_prefix = "-p ")
draw_reference <- TRUE
i <- 1
while (i <= length(args)) {
  # Flag without a value
  if (args[i] == "--no_reference") {
    draw_reference <- FALSE
    i <- i + 1
    next
  }
  key <- if (args[i] == "-o") "--outfile" else args[i]
  if (!key %in% opt_names) {
    stop("Unknown option: ", args[i])
  }
  opts[[sub("^--", "", key)]] <- args[i + 1]
  i <- i + 2
}
missing_opts <- setdiff(sub("^--", "", opt_names), names(opts))
if (length(missing_opts) > 0) {
  stop("Missing option(s): ", paste0("--", missing_opts, collapse = ", "))
}

# ---- Inputs and outputs -------------------------------------------------------
history_files <- str_split_1(opts$history, ",")
labels <- str_split_1(opts$labels, ",")
label_prefix <- opts$label_prefix
outfile <- opts$outfile
if (length(history_files) != length(labels)) {
  stop("--history and --labels must have the same number of entries")
}
dir.create(dirname(outfile), showWarnings = FALSE, recursive = TRUE)

# ---- Read ---------------------------------------------------------------------
# Main mutation rate only. The first interval starts at time 0, which a log
# axis cannot show: draw it from a tenth of the start time of the second interval
history <- map2(history_files, labels, \(file, label) {
  read_tsv(file, show_col_types = FALSE) |>
    filter(mu_type == "main") |>
    mutate(
      generations = if_else(
        generations == 0,
        0.1 * min(generations[generations > 0]),
        generations
      ),
      .by = run
    ) |>
    mutate(pattern = label)
}) |>
  list_rbind() |>
  mutate(
    pattern = factor(pattern, levels = labels),
    curve = if_else(run == "main", "main run", "bootstrap")
  )
mu_main <- unique(history$mu)

# Main run of the reference (first) pattern, repeated in every panel
reference <- history |>
  filter(pattern == labels[1], run == "main") |>
  select(-pattern) |>
  cross_join(tibble(pattern = factor(labels, levels = labels)))

# ---- Plot ---------------------------------------------------------------------
# Format numbers as "5 × 10⁻⁹" (Unicode superscript exponent), for legends
fmt_sci <- function(x) {
  exponent <- floor(log10(x))
  mantissa <- signif(x / 10^exponent, 3)
  superscript <- chartr(
    "-0123456789",
    "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079",
    as.character(exponent)
  )
  paste0(mantissa, " \u00d7 10", superscript)
}

label_short <- scales::label_number(scale_cut = scales::cut_short_scale())
history <- history |>
  mutate(curve = factor(curve, levels = c("bootstrap", "main run"))) |>
  arrange(curve)

# Dashed reference line and its caption text, unless --no_reference
reference_layer <- NULL
reference_caption <- ""
if (draw_reference) {
  reference_layer <- geom_step(
    data = reference,
    color = "black",
    linetype = "dashed",
    linewidth = 0.5,
    direction = "hv"
  )
  reference_caption <- sprintf(
    "; dashed: main run with %s%s",
    label_prefix,
    labels[1]
  )
}

p <- ggplot(history, aes(x = generations, y = Ne, group = run)) +
  geom_step(
    aes(color = curve, linewidth = curve),
    direction = "hv"
  ) +
  reference_layer +
  facet_wrap(
    vars(pattern),
    ncol = 1,
    labeller = as_labeller(\(x) paste0(label_prefix, x))
  ) +
  scale_x_log10(labels = label_short) +
  scale_y_continuous(
    labels = label_short,
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  scale_color_manual(
    values = c(bootstrap = "grey70", `main run` = "firebrick")
  ) +
  scale_linewidth_manual(values = c(bootstrap = 0.3, `main run` = 0.9)) +
  labs(
    x = "Generations ago",
    y = expression("Effective population size (" * italic(N)[e] * ")"),
    color = NULL,
    linewidth = NULL,
    caption = sprintf(
      "\u00b5 = %s per bp per generation%s",
      fmt_sci(mu_main),
      reference_caption
    )
  ) +
  theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(outfile, p, width = 8, height = 9, dpi = 300)

message("Wrote: ", outfile)
