#!/usr/bin/env Rscript
# Module B plots (rule `summary`). For each target set:
#   1. real sites vs decoy sites (per candidate) passing each energy threshold
#      (fdr_curves.tsv): where the real curve does not rise above the decoys, energies do not
#      separate real sites from chance;
#   2. rank of each candidate-gene pair by energy vs by number of seed sites (targets_scored.tsv):
#      module B ranks targets, and the site count is the baseline the energy has to beat;
#   3. genes called (q <= fdr) per candidate, from candidates_summary.tsv.
# Then, with precursors: MFEI and shuffle p-value of the best window of each candidate.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript plot_targets.R <targets.pdf> <candidates_summary.tsv> <precursors.tsv|-> [SET=DIR ...]")
}
out_pdf <- args[1]
summary <- read.delim(args[2], stringsAsFactors = FALSE, check.names = FALSE,
                      na.strings = c("", "NA"))
precursors_path <- args[3]
sets <- args[-(1:3)]

RED <- "#DC3220"
BLUE <- "#005AB5"
GREY <- "grey40"

read_if <- function(path) {
  if (file.exists(path)) {
    read.delim(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
  } else {
    NULL
  }
}

empty_page <- function(title, text) {
  print(ggplot() + annotate("text", x = 0, y = 0, label = text) + theme_void() +
          labs(title = title))
}

pdf(out_pdf, onefile = TRUE, width = 11, height = 8)

if (length(sets) == 0) {
  empty_page("Module B", "No target sets configured")
}

for (item in sets) {
  name <- sub("=.*$", "", item)
  dir <- sub("^[^=]*=", "", item)

  curves <- read_if(file.path(dir, "fdr_curves.tsv"))
  if (is.null(curves) || nrow(curves) == 0) {
    empty_page(paste0(name, ": real vs decoy sites"), "No scored sites (scoring off or no sites)")
  } else {
    long <- bind_rows(
      curves %>% transmute(predictor, site_class, threshold, sites = real_sites, kind = "real"),
      curves %>% transmute(predictor, site_class, threshold,
                           sites = decoy_sites_per_candidate, kind = "decoys (per candidate)"))
    p <- ggplot(long, aes(threshold, sites + 1, colour = kind)) +
      geom_step() +
      facet_wrap(~ predictor + site_class, scales = "free") +
      scale_y_log10(labels = comma) +
      scale_colour_manual(name = NULL, values = c("real" = RED, "decoys (per candidate)" = GREY)) +
      labs(title = paste0(name, ": sites at or below each energy threshold"),
           subtitle = "Lower energy is stronger. A real curve close to the decoys means the energy does not separate real sites from chance.",
           x = "energy threshold (kcal/mol)", y = "sites + 1 (log scale)") +
      theme_bw() + theme(legend.position = "bottom")
    print(p)
  }

  scored <- read_if(file.path(dir, "targets_scored.tsv"))
  if (!is.null(scored) && nrow(scored) > 0 && all(c("energy_percentile", "site_percentile") %in% names(scored))) {
    ranked <- scored %>% filter(!is.na(energy_percentile), !is.na(site_percentile))
    if (nrow(ranked) > 0) {
      p <- ggplot(ranked, aes(site_percentile, energy_percentile)) +
        geom_bin2d(bins = 40) +
        scale_fill_viridis_c(name = "pairs", trans = "log10", labels = comma) +
        coord_equal() +
        labs(title = paste0(name, ": rank of each candidate-gene pair"),
             subtitle = "Percentile among the candidate's genes (low = strong). Pairs in the lower left rank high on both.",
             x = "by number of seed sites (percentile)", y = "by best energy (percentile)") +
        theme_bw()
      print(p)
    }
  }

  called_col <- paste0(name, "_genes_called")
  sites_col <- paste0(name, "_genes_with_sites")
  if (called_col %in% names(summary) && any(!is.na(summary[[called_col]]))) {
    per <- summary %>%
      transmute(candidate, called = .data[[called_col]], with_sites = .data[[sites_col]]) %>%
      filter(!is.na(with_sites)) %>%
      arrange(desc(called), desc(with_sites)) %>%
      head(40)
    per$candidate <- factor(per$candidate, levels = rev(per$candidate))
    p <- ggplot(per) +
      geom_col(aes(candidate, with_sites), fill = "grey80") +
      geom_col(aes(candidate, called), fill = RED) +
      coord_flip() +
      labs(title = paste0(name, ": genes per candidate (top 40)"),
           subtitle = "Grey: genes with at least one site; red: genes with a call (q <= fdr in a counted predictor).",
           x = NULL, y = "genes") +
      theme_bw()
    print(p)
  }
}

if (precursors_path != "-") {
  prec <- read_if(precursors_path)
  if (is.null(prec) || nrow(prec) == 0) {
    empty_page("Precursors", "No folded windows")
  } else {
    best <- prec %>%
      filter(best == 1, !is.na(pvalue)) %>%
      mutate(hairpin = ifelse(single_hairpin == 1, "single hairpin", "other structure"))
    p <- ggplot(best, aes(mfei, -log10(pvalue), colour = hairpin)) +
      geom_point(alpha = 0.7) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = GREY) +
      geom_vline(xintercept = 0.85, linetype = "dotted", colour = GREY) +
      scale_colour_manual(name = NULL, values = c("single hairpin" = RED, "other structure" = BLUE)) +
      labs(title = "Precursors: best window of each candidate",
           subtitle = "Dashed: p = 0.05 (shuffled windows; best of two, so about 10% of random sequences pass). Dotted: MFEI 0.85, typical of pre-miRNAs.",
           x = "MFEI", y = "-log10 p-value") +
      theme_bw() + theme(legend.position = "bottom")
    print(p)
  }
}

invisible(dev.off())
