#!/usr/bin/env Rscript
# Scale PSMC output to generations, years and effective population size (Ne),
# and plot the main run with its bootstrap replicates: for the main mutation rate
# only, for all mutation rates, and in years for each generation time.
# Also checks the fit
# criterion of Li & Durbin (2011): at least ~10 recombinations inferred in the
# intervals that each free parameter spans.
#
# Scaling follows utils/psmc_plot.pl from the PSMC repository:
#   N0          = theta0 / bin_size / (4 * mu)
#   generations = 2 * N0 * t_k
#   years       = generations * gen_time
#   Ne          = lambda_k * N0
# where theta0 is from the TR line and t_k and lambda_k from the RS lines of
# the chosen iteration (psmc_plot.pl default: iteration 20).
# Ne and generations depend on mu only; the generation time only converts
# generations to years.
#
# The main mutation rate (--mu) is used for all runs; the alternative rates
# (--mu_alt) only for the main run, to show how the curve shifts with mu.
#
# RS line fields (psmc aux.c): k, t_k, lambda_k, expected number of
# recombinations in interval k (n_recomb * a0[k]), sigma_k, posterior sigma_k.
# The recombination counts are summed over the atomic intervals of each free
# parameter for the fit check (Li & Durbin: >= ~10 per parameter).
#
# Usage:
#   Rscript scripts/psmc-plot.R \
#     --main results/psmc/psmc/angler.psmc \
#     --boot_dir results/psmc/psmc/bootstrap \
#     --mu 5e-9 \
#     --mu_alt 2e-9,1e-8 \
#     --gen_times 3,5,11 \
#     --pattern "4+25*2+4+6" \
#     -o results/psmc/plot

suppressPackageStartupMessages(library(tidyverse))

# ---- Parse options ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt_names <- c(
  "--main",
  "--boot_dir",
  "--mu",
  "--mu_alt",
  "--gen_times",
  "--pattern",
  "--iteration",
  "--bin_size",
  "--outdir"
)
opts <- list(iteration = "20", bin_size = "100")
i <- 1
while (i <= length(args)) {
  key <- if (args[i] == "-o") "--outdir" else args[i]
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
main_file <- opts$main
boot_files <- list.files(opts$boot_dir, pattern = "\\.psmc$", full.names = TRUE)
mu_main <- as.numeric(opts$mu)
mu_alt <- as.numeric(str_split_1(opts$mu_alt, ","))
gen_times <- as.numeric(str_split_1(opts$gen_times, ","))
pattern <- opts$pattern
iteration <- as.integer(opts$iteration)
bin_size <- as.numeric(opts$bin_size)
outdir <- opts$outdir

history_out <- file.path(outdir, "psmc-history.tsv")
fit_out <- file.path(outdir, "psmc-fit-check.tsv")
plot_main_out <- file.path(outdir, "psmc-main.png")
plot_gen_out <- file.path(outdir, "psmc-generations.png")
plot_years_out <- file.path(outdir, "psmc-years.png")

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ---- Functions ----------------------------------------------------------------
# Read the TR and RS lines of one iteration from a .psmc file
read_psmc <- function(file, iteration) {
  lines <- read_lines(file)
  # Iteration number of each line: the RD line opens each iteration block
  rd <- cumsum(str_starts(lines, "RD\t"))
  rd_values <- as.integer(str_remove(lines[str_starts(lines, "RD\t")], "RD\t"))
  line_iter <- c(NA_integer_, rd_values)[rd + 1]
  block <- lines[!is.na(line_iter) & line_iter == iteration]
  if (length(block) == 0) {
    stop("Iteration ", iteration, " not found in ", file)
  }

  theta0 <- as.numeric(str_split_1(block[str_starts(block, "TR\t")], "\t")[2])
  block[str_starts(block, "RS\t")] |>
    I() |>
    read_tsv(
      col_names = c(
        "tag",
        "k",
        "t_k",
        "lambda_k",
        "n_recomb_k",
        "sigma_k",
        "post_sigma_k"
      ),
      col_types = "ciddddd"
    ) |>
    select(-tag) |>
    mutate(theta0 = theta0)
}

# Map each atomic interval to its free parameter, e.g. "4+25*2+4+6" gives
# one parameter for intervals 0-3, then 25 parameters of 2 intervals each, etc.
pattern_to_param <- function(pattern) {
  sizes <- str_split_1(pattern, "\\+") |>
    map(\(term) {
      parts <- as.integer(str_split_1(term, "\\*"))
      if (length(parts) == 1) parts else rep(parts[2], parts[1])
    }) |>
    unlist()
  rep(seq_along(sizes), times = sizes)
}

# Scale one set of PSMC parameters with mutation rate mu
scale_psmc <- function(psmc, mu) {
  psmc |>
    mutate(
      mu = mu,
      N0 = theta0 / bin_size / (4 * mu),
      generations = 2 * N0 * t_k,
      Ne = lambda_k * N0
    )
}

# ---- Scale --------------------------------------------------------------------
psmc_files <- c(main = main_file, set_names(boot_files, basename(boot_files)))
message("Main run: ", main_file, "; bootstrap replicates: ", length(boot_files))

psmc <- psmc_files |>
  map(read_psmc, iteration = iteration) |>
  list_rbind(names_to = "run")

# All runs with the main mu, plus the main run with each alternative mu
history <- bind_rows(
  scale_psmc(psmc, mu_main) |> mutate(mu_type = "main"),
  map(mu_alt, \(mu) scale_psmc(filter(psmc, run == "main"), mu)) |>
    list_rbind() |>
    mutate(mu_type = "alternative")
)

# One years column per generation time, e.g. years_g5
for (gen_time in gen_times) {
  history[[paste0("years_g", gen_time)]] <- history$generations * gen_time
}
write_tsv(history, history_out)

# ---- Fit check ----------------------------------------------------------------
param_map <- pattern_to_param(pattern)
fit <- psmc |>
  filter(run == "main") |>
  mutate(param = param_map[k + 1]) |>
  summarize(
    intervals = paste(min(k), max(k), sep = "-"),
    n_recomb = sum(n_recomb_k),
    .by = param
  ) |>
  mutate(pass = n_recomb >= 10)
write_tsv(fit, fit_out)
message(
  "Parameters with < 10 inferred recombinations: ",
  sum(!fit$pass),
  " of ",
  nrow(fit)
)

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

# The first interval starts at time 0, which a log axis cannot show:
# draw it from a tenth of the start time of the second interval
plot_data <- history |>
  mutate(
    across(
      c(generations, starts_with("years_g")),
      \(time) if_else(time == 0, 0.1 * min(time[time > 0]), time)
    ),
    .by = c(run, mu)
  ) |>
  mutate(
    curve = case_when(
      mu_type == "alternative" ~ sprintf("main run, \u00b5 = %s", fmt_sci(mu)),
      run == "main" ~ sprintf("main run, \u00b5 = %s", fmt_sci(mu_main)),
      .default = "bootstrap"
    ),
    group = paste(run, mu)
  )
curve_levels <- c(
  sprintf("main run, \u00b5 = %s", fmt_sci(mu_main)),
  sprintf("main run, \u00b5 = %s", fmt_sci(sort(mu_alt))),
  "bootstrap"
)
curve_colors <- set_names(
  c(
    "firebrick",
    c("steelblue", "darkgoldenrod", "darkgreen", "purple")[seq_along(mu_alt)],
    "grey70"
  ),
  curve_levels
)
curve_widths <- set_names(
  c(0.9, rep(0.6, length(mu_alt)), 0.3),
  curve_levels
)
plot_data <- plot_data |>
  mutate(curve = factor(curve, levels = rev(curve_levels))) |>
  arrange(curve)

label_short <- scales::label_number(scale_cut = scales::cut_short_scale())
y_scale <- scale_y_continuous(
  labels = label_short,
  limits = c(0, NA),
  expand = expansion(mult = c(0, 0.05))
)

# Figure 1: main mutation rate only, time in generations
main_levels <- curve_levels[c(1, length(curve_levels))]
p_main <- ggplot(
  filter(plot_data, mu_type == "main"),
  aes(x = generations, y = Ne, group = group, color = curve, linewidth = curve)
) +
  geom_step(direction = "hv") +
  scale_x_log10(labels = label_short) +
  y_scale +
  scale_color_manual(values = curve_colors, breaks = main_levels) +
  scale_linewidth_manual(values = curve_widths, breaks = main_levels) +
  labs(
    x = "Generations ago",
    y = expression("Effective population size (" * italic(N)[e] * ")"),
    color = NULL,
    linewidth = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(plot_main_out, p_main, width = 8, height = 5.5, dpi = 300)

# Figure 2: time in generations, all three mutation rates
p_gen <- ggplot(
  plot_data,
  aes(x = generations, y = Ne, group = group, color = curve, linewidth = curve)
) +
  geom_step(direction = "hv") +
  scale_x_log10(labels = label_short) +
  y_scale +
  scale_color_manual(values = curve_colors, breaks = curve_levels) +
  scale_linewidth_manual(values = curve_widths, breaks = curve_levels) +
  # Two legend rows, so the four entries fit the plot width
  guides(
    color = guide_legend(nrow = 2),
    linewidth = guide_legend(nrow = 2)
  ) +
  labs(
    x = "Generations ago",
    y = expression("Effective population size (" * italic(N)[e] * ")"),
    color = NULL,
    linewidth = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(plot_gen_out, p_gen, width = 8, height = 5.5, dpi = 300)

# Figure 3: time in years, one panel per generation time, main mutation rate only
years_data <- plot_data |>
  filter(mu_type == "main") |>
  select(run, group, curve, Ne, starts_with("years_g")) |>
  pivot_longer(
    starts_with("years_g"),
    names_to = "gen_time",
    names_prefix = "years_g",
    names_transform = as.numeric,
    values_to = "years"
  ) |>
  mutate(
    gen_time = factor(
      sprintf("Generation time %g years", gen_time),
      levels = sprintf("Generation time %g years", gen_times)
    )
  )
p_years <- ggplot(
  years_data,
  aes(x = years, y = Ne, group = group, color = curve, linewidth = curve)
) +
  geom_step(direction = "hv") +
  facet_wrap(vars(gen_time), ncol = 1) +
  scale_x_log10(labels = label_short) +
  y_scale +
  scale_color_manual(values = curve_colors, guide = "none") +
  scale_linewidth_manual(values = curve_widths, guide = "none") +
  labs(
    x = "Years ago",
    y = expression("Effective population size (" * italic(N)[e] * ")"),
    caption = sprintf("\u00b5 = %s per bp per generation", fmt_sci(mu_main))
  ) +
  theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank())
ggsave(plot_years_out, p_years, width = 8, height = 9, dpi = 300)

message(
  "Wrote: ",
  paste(history_out, fit_out, plot_main_out, plot_gen_out, plot_years_out, sep = ", ")
)
