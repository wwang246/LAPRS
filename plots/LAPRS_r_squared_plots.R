library(tidyverse)

BASE <- "/path/to/local/Downloads"
method_levels <- c("LAPRS", "Lassosum2", "LDpred2", "PRS-CS", "SBayesR", "VIPRS")
method_colors <- c(LAPRS = "#7570b3", Lassosum2 = "gold", LDpred2 = "lightblue", `PRS-CS` = "red", SBayesR = "#66a61e", VIPRS = "blue")

make_r2_long <- function(dat, facet_var, facet_levels = NULL, facet_labels = NULL){
  facet_var <- rlang::ensym(facet_var)
  out <- dat %>%
    select(!!facet_var, seed, LAPRS = laprs_y_r2, Lassosum2 = lassosum2_y_r2,
           LDpred2 = ldpred2_y_r2, `PRS-CS` = prscs_y_r2, SBayesR = sbayesr_y_r2, VIPRS = viprs_y_r2) %>%
    pivot_longer(all_of(method_levels), names_to = "method", values_to = "r2") %>%
    mutate(method = factor(method, levels = method_levels))
  if(!is.null(facet_levels)){
    if(is.null(facet_labels)) facet_labels <- facet_levels
    out <- out %>% mutate(!!facet_var := factor(!!facet_var, levels = facet_levels, labels = facet_labels))
  }
  out
}

plot_r2 <- function(dat, facet_var, title, nrow = 1){
  facet_var <- rlang::ensym(facet_var)
  ggplot(dat, aes(method, r2, color = method)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.6) +
    facet_wrap(vars(!!facet_var), nrow = nrow) +
    scale_color_manual(values = method_colors) +
    labs(title = title, x = NULL, y = expression(R^2 ~ "with" ~ y[test])) +
    theme_bw(base_size = 12) +
    theme(legend.position = "none", strip.background = element_blank(), strip.text = element_text(face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank())
}

run_r2_plot <- function(file, facet_var, levels, labels, title, outfile, height = 6){
  dat <- read.csv(file.path(BASE, file))
  long <- make_r2_long(dat, {{facet_var}}, levels, labels)
  p <- plot_r2(long, {{facet_var}}, title)
  ggsave(file.path(BASE, outfile), p, width = 14, height = height)
  list(data = dat, long = long, plot = p)
}

# Number of variants
obj_p <- run_r2_plot("LAPRS_results_all_p_total.csv", p, c(500, 1000, 2000, 5000),
                     c("p = 500", "p = 1000", "p = 2000", "p = 5000"),
                     "PRS prediction across methods: h² = 0.25, LD scale = 0.25",
                     "LAPRS_sensitivity_R2_variants_100.pdf")
results_p <- obj_p$data; r2_p <- obj_p$long; p_r2 <- obj_p$plot

# Heritability
obj_h <- run_r2_plot("LAPRS_results_all_h_total.csv", h2, c(0.10, 0.25, 0.50, 0.75),
                     c("h² = 0.10", "h² = 0.25", "h² = 0.50", "h² = 0.75"),
                     "PRS prediction across methods: p = 2000, LD scale = 0.25",
                     "LAPRS_sensitivity_R2_heritability_100.pdf")
results_h <- obj_h$data; r2_h <- obj_h$long; p_r2_h <- obj_h$plot

# LD scale
obj_ld <- run_r2_plot("LAPRS_results_all_ld_total.csv", ld_decay_scale, c(0, 0.10, 0.25, 0.50),
                      c("LD scale = 0", "LD scale = 0.10", "LD scale = 0.25", "LD scale = 0.50"),
                      "PRS prediction across methods: p = 2000, h² = 0.25",
                      "LAPRS_sensitivity_R2_LD_100.pdf")
results_ld <- obj_ld$data; r2_ld <- obj_ld$long; p_r2_ld <- obj_ld$plot

# Sample size
obj_n <- run_r2_plot("LAPRS_results_all_n_total.csv", n, c(2000, 5000, 10000, 20000),
                     c("n = 2000", "n = 5000", "n = 10000", "n = 20000"),
                     "PRS prediction across methods: p = 2000, h² = 0.25, LD scale = 0.25",
                     "LAPRS_sensitivity_R2_N_100.pdf")
results_n <- obj_n$data; r2_n <- obj_n$long; p_r2_n <- obj_n$plot

# Polygenicity scenarios
results_poly <- read.csv(file.path(BASE, "LAPRS_results_all_poly_total.csv")) %>%
  mutate(poly_scenario = case_when(
    mean_n_causal_cis == 5 & mean_n_causal_trans == 50 & cis_effect_sd == 0.50 & trans_effect_sd == 0.15 ~ "5 cis / 50 trans\nSD = 0.50 / 0.15",
    mean_n_causal_cis == 5 & mean_n_causal_trans == 50 & cis_effect_sd == 0.50 & trans_effect_sd == 0.30 ~ "5 cis / 50 trans\nSD = 0.50 / 0.30",
    mean_n_causal_cis == 10 & mean_n_causal_trans == 100 & cis_effect_sd == 0.35 & trans_effect_sd == 0.20 ~ "10 cis / 100 trans\nSD = 0.35 / 0.20",
    TRUE ~ NA_character_),
    poly_scenario = factor(poly_scenario, levels = c("5 cis / 50 trans\nSD = 0.50 / 0.15",
                                                     "5 cis / 50 trans\nSD = 0.50 / 0.30",
                                                     "10 cis / 100 trans\nSD = 0.35 / 0.20")))
r2_poly <- make_r2_long(results_poly, poly_scenario)
p_r2_poly <- plot_r2(r2_poly, poly_scenario,
                     "PRS prediction across genetic architecture scenarios: p = 2000, n = 10000, h² = 0.25, LD scale = 0.25") +
  theme(strip.text = element_text(face = "bold", size = 10))

ggsave(file.path(BASE, "LAPRS_sensitivity_R2_poly_100.pdf"), p_r2_poly, width = 14, height = 6)

# Prior sensitivity
results_sens <- read.csv(file.path(BASE, "LAPRS_results_all_sensitivity_total.csv"))
r2_sens <- results_sens %>%
  select(alpha_cis, kappa, seed, LAPRS = laprs_y_r2, Lassosum2 = lassosum2_y_r2,
         LDpred2 = ldpred2_y_r2, `PRS-CS` = prscs_y_r2, SBayesR = sbayesr_y_r2, VIPRS = viprs_y_r2) %>%
  pivot_longer(all_of(method_levels), names_to = "method", values_to = "r2") %>%
  mutate(alpha_cis = factor(alpha_cis, levels = c(0.5, 1.5, 2.2), labels = c("alpha == 0.5", "alpha == 1.5", "alpha == 2.2")),
         kappa = factor(kappa, levels = c(50000, 150000, 300000), labels = c("kappa == 50~kb", "kappa == 150~kb", "kappa == 300~kb")),
         method = factor(method, levels = method_levels))

p_r2_sens <- ggplot(r2_sens, aes(method, r2, color = method)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.6) +
  facet_grid(kappa ~ alpha_cis) + scale_color_manual(values = method_colors) +
  labs(title = "PRS prediction across LAPRS prior sensitivity settings", x = NULL, y = expression(R^2 ~ "with" ~ y[test])) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none", strip.background = element_blank(), strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank())

ggsave(file.path(BASE, "LAPRS_sensitivity_R2_sens_100.pdf"), p_r2_sens, width = 14, height = 9)
