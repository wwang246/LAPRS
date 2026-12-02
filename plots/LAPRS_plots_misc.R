library(tidyverse)
library(data.table)
library(patchwork)

method_levels <- c("LAPRS", "Lassosum2", "LDpred2", "PRS-CS", "SBayesR", "VIPRS")
method_colors <- c(LAPRS = "#7570b3", Lassosum2 = "gold", LDpred2 = "lightblue", `PRS-CS` = "red", SBayesR = "#66a61e", VIPRS = "blue")

runtime_long <- function(dat, x_var, levels){
  x_var <- rlang::ensym(x_var)
  dat %>%
    select(!!x_var, seed, LAPRS = laprs_time, Lassosum2 = lassosum2_time, LDpred2 = ldpred2_time,
           `PRS-CS` = prscs_time, SBayesR = sbayesr_time, VIPRS = viprs_time) %>%
    pivot_longer(-c(!!x_var, seed), names_to = "method", values_to = "runtime") %>%
    mutate(!!x_var := factor(!!x_var, levels = levels), method = factor(method, levels = method_levels))
}

runtime_summary <- function(dat, x_var){
  x_var <- rlang::ensym(x_var)
  dat %>% group_by(!!x_var, method) %>%
    summarise(median_time = median(runtime, na.rm = TRUE), q25 = quantile(runtime, 0.25, na.rm = TRUE),
              q75 = quantile(runtime, 0.75, na.rm = TRUE), .groups = "drop")
}

plot_runtime <- function(dat, x_var, title, x_label){
  x_var <- rlang::ensym(x_var)
  ggplot(dat, aes(!!x_var, median_time, group = method, color = method)) +
    geom_line(linewidth = 0.8) + geom_point(size = 2) +
    geom_errorbar(aes(ymin = q25, ymax = q75), width = 0.08) +
    scale_color_manual(values = method_colors) +
    labs(title = title, x = x_label, y = "Runtime", color = NULL) +
    theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
}

# Runtime by sample size and number of variants
time_n_long <- runtime_long(results_n, n, c(2000, 5000, 10000, 20000))
time_n_summary <- runtime_summary(time_n_long, n)
p_time_n <- plot_runtime(time_n_summary, n, "Computation time across sample sizes", "Sample size (n)")

results_p <- read.csv("/path/to/local/Downloads/LAPRS_results_all_p_total.csv")
time_p_long <- runtime_long(results_p, p, c(500, 1000, 2000, 5000))
time_p_summary <- runtime_summary(time_p_long, p)
p_time_p <- plot_runtime(time_p_summary, p, "Computation time across numbers of variants", "Number of SNPs (p)")
p_time_p

# Variants per LD block
proteins_use <- c("gdf15", "shbg", "pcsk9")
framework_dir <- "/path/to/project/Protein_PRS/methods/main_framework"
for(i in proteins_use){
  cat(i, "\n")
  env <- new.env()
  load(file.path(framework_dir, paste0("prep_", i, ".Rdata")), envir = env)
  prep <- env$prep
  block_sizes_hm3 <- tibble(block = seq_along(prep$blocks), n_snps = vapply(prep$blocks, function(z) length(z$x_col), integer(1)))
  print(summary(block_sizes_hm3$n_snps))
  print(quantile(block_sizes_hm3$n_snps, probs = c(0, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99, 1)))
  write.csv(block_sizes_hm3, file.path(framework_dir, paste0("HM3_LAPRS_block_sizes_", i, ".csv")), row.names = FALSE)
  p <- ggplot(block_sizes_hm3, aes(n_snps)) + geom_histogram(bins = 40) +
    geom_vline(xintercept = 2000, linetype = "dashed") +
    labs(title = "Distribution of HM3 SNP counts across LAPRS blocks", x = "SNPs per block", y = "Number of blocks") +
    theme_bw(base_size = 12)
  ggsave(file.path(framework_dir, paste0("LAPRS_LDblock_p_", i, "_100.pdf")), p, width = 10, height = 6.18047, dpi = 300)
}

# Figure 8
architecture_summary <- data.frame(
  protein = c("GDF15", "IL6R", "PCSK9", "SHBG", "ANGPTL3", "APOE", "CCL4"),
  train_r2 = c(0.07407207, 0.65086740, 0.10660690, 0.10773740, 0.07885227, 0.17755970, 0.11504130),
  test_r2 = c(0.04769829, 0.64213140, 0.07634793, 0.07485809, 0.05818084, 0.15135310, 0.08394066),
  expected_nonnull = c(97.44535, 106.60760, 118.61710, 110.89260, 97.75491, 95.44519, 95.72596),
  expected_cis = c(4.977173, 8.441454, 5.829995, 3.053563, 1.027963, 8.894129, 6.538725),
  expected_trans = c(92.46818, 98.16613, 112.78710, 107.83900, 96.72695, 86.55107, 89.18724),
  pct_expected_cis = c(5.107656, 7.918249, 4.914972, 2.753622, 1.051572, 9.318571, 6.830670),
  n_high_pip_local = c(5, 17, 7, 13, 2, 9, 22), n_independent_local = c(4, 7, 7, 5, 2, 6, 11),
  strongest_local_beta = c(0.2406226, 0.4242459, 0.2049057, 0.1457406, 0.2026456, 0.2717433, 0.1024951))
protein_levels <- c("GDF15", "IL6R", "PCSK9", "SHBG", "ANGPTL3", "APOE", "CCL4")
architecture_summary$protein <- factor(architecture_summary$protein, levels = protein_levels)
color_trans <- "#F8766D"; color_cis <- "#00BFC4"

figure_theme <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "grey90", linewidth = 0.35),
        axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1), axis.title = element_text(size = 10),
        plot.title = element_text(face = "bold", size = 11, hjust = 0), plot.tag = element_text(face = "bold", size = 12),
        legend.title = element_blank(), legend.position = "top", legend.key.height = unit(0.4, "cm"),
        legend.key.width = unit(0.4, "cm"), plot.margin = margin(5, 7, 5, 7))

plot_prediction <- ggplot(architecture_summary, aes(protein, test_r2)) +
  geom_col(width = 0.68, fill = "white", color = "black", linewidth = 0.65) +
  geom_text(aes(label = sprintf("%.3f", test_r2)), vjust = -0.45, size = 3) +
  scale_y_continuous(limits = c(0, 0.70), breaks = seq(0, 0.6, 0.2), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "Out-of-sample prediction", x = NULL, y = expression("Test " * R^2)) + figure_theme + theme(legend.position = "none")

architecture_long <- architecture_summary %>%
  select(protein, expected_trans, expected_cis) %>%
  pivot_longer(c(expected_trans, expected_cis), names_to = "component", values_to = "expected_count") %>%
  mutate(component = factor(component, levels = c("expected_trans", "expected_cis"), labels = c("Trans", "Cis")))
plot_architecture <- ggplot(architecture_long, aes(protein, expected_count, fill = component)) +
  geom_col(width = 0.68, color = "black", linewidth = 0.55) +
  scale_fill_manual(values = c(Trans = color_trans, Cis = color_cis)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(title = "Estimated latent genetic architecture", x = NULL, y = "Expected number of active variants", fill = NULL) + figure_theme

local_signal_long <- architecture_summary %>%
  select(protein, n_high_pip_local, n_independent_local) %>%
  pivot_longer(c(n_high_pip_local, n_independent_local), names_to = "signal_type", values_to = "count") %>%
  mutate(signal_type = factor(signal_type, levels = c("n_high_pip_local", "n_independent_local"),
                              labels = c("High-PIP local variants", "Independent local signals")))
plot_local <- ggplot(local_signal_long, aes(protein, count, fill = signal_type)) +
  geom_col(position = position_dodge(width = 0.76), width = 0.68, color = "black", linewidth = 0.55) +
  scale_fill_manual(values = c("High-PIP local variants" = color_trans, "Independent local signals" = color_cis)) +
  scale_y_continuous(breaks = seq(0, 25, 5), expand = expansion(mult = c(0, 0.06))) +
  labs(title = "High-confidence local architecture", x = NULL, y = "Number of variants or signals", fill = NULL) + figure_theme

figure8 <- (plot_prediction | plot_architecture | plot_local) +
  plot_layout(widths = c(1, 1.08, 1.08), guides = "keep") +
  plot_annotation(title = "LAPRS reveals heterogeneous protein genetic architectures", tag_levels = "a",
                  theme = theme(plot.title = element_text(face = "bold", size = 12, hjust = 0),
                                plot.tag = element_text(face = "bold", size = 12)))
print(figure8)
ggsave("figure8_laprs_architecture_seven_proteins.pdf", figure8, width = 13.5, height = 4.8, units = "in", device = cairo_pdf)
ggsave("figure8_laprs_architecture_seven_proteins.png", figure8, width = 13.5, height = 4.8, units = "in", dpi = 600, bg = "white")
