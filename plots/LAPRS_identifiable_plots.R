library(tidyverse)
library(ggh4x)

BASE <- "/path/to/local/Downloads"
recovery_metric_levels <- c("Active causal", "Cis assignment probability", "Trans assignment probability")

make_recovery_long <- function(dat, x_var, x_levels = NULL, x_labels = NULL){
  x_var <- rlang::ensym(x_var)
  out <- dat %>%
    select(!!x_var, seed, `Active causal` = mean_nonnull_prob_causal,
           `Cis assignment probability` = mean_phi_cis_on_cis_causal,
           `Trans assignment probability` = mean_phi_trans_on_trans_causal) %>%
    pivot_longer(all_of(recovery_metric_levels), names_to = "metric", values_to = "posterior_probability") %>%
    mutate(metric = factor(metric, levels = recovery_metric_levels))
  if(!is.null(x_levels)) out <- out %>% mutate(!!x_var := factor(!!x_var, levels = x_levels, labels = x_labels))
  out
}

plot_recovery <- function(dat, x_var, x_label, title = "LAPRS recovery of latent genetic architecture",
                          active_limits = c(0, 1.01), cis_limits = c(0, 1.01), trans_limits = c(0.94, 1.01),
                          active_breaks = seq(0, 1, 0.2), cis_breaks = seq(0, 1, 0.2), trans_breaks = seq(0.94, 1, 0.01),
                          x_angle = 0){
  x_var <- rlang::ensym(x_var)
  ggplot(dat, aes(!!x_var, posterior_probability)) +
    geom_hline(yintercept = 1, color = "red", linetype = "dashed", linewidth = 0.6) +
    geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.5) +
    facet_wrap(~metric, nrow = 1, scales = "free_y") +
    facetted_pos_scales(y = list(
      metric == "Active causal" ~ scale_y_continuous(limits = active_limits, breaks = active_breaks),
      metric == "Cis assignment probability" ~ scale_y_continuous(limits = cis_limits, breaks = cis_breaks),
      metric == "Trans assignment probability" ~ scale_y_continuous(limits = trans_limits, breaks = trans_breaks))) +
    labs(title = title, x = x_label, y = "Mean posterior probability") +
    theme_bw(base_size = 12) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          axis.text.x = element_text(angle = x_angle, hjust = ifelse(x_angle == 0, 0.5, 1)),
          panel.grid.minor = element_blank())
}

save_recovery <- function(dat, x_var, levels = NULL, labels = NULL, x_label, outfile,
                          title = "LAPRS recovery of latent genetic architecture", trans_limits = c(0.94, 1.01),
                          trans_breaks = seq(0.94, 1, 0.01), active_limits = c(0, 1.01), active_breaks = seq(0, 1, 0.2),
                          cis_limits = c(0, 1.01), cis_breaks = seq(0, 1, 0.2), x_angle = 0){
  long <- make_recovery_long(dat, {{x_var}}, levels, labels)
  p <- plot_recovery(long, {{x_var}}, x_label, title, active_limits, cis_limits, trans_limits,
                     active_breaks, cis_breaks, trans_breaks, x_angle)
  ggsave(file.path(BASE, outfile), p, width = 14, height = 6)
  list(long = long, plot = p)
}

obj <- save_recovery(results_p, p, c(500, 1000, 2000, 5000), c("500", "1000", "2000", "5000"),
                     "Number of SNPs (p)", "LAPRS_latent_recovery_variants_100.pdf")
recovery_p <- obj$long; p_recovery <- obj$plot

obj <- save_recovery(results_h, h2, c(0.10, 0.25, 0.50, 0.75), c("0.10", "0.25", "0.50", "0.75"),
                     expression("Heritability (" * h^2 * ")"), "LAPRS_latent_recovery_heritability_100.pdf")
recovery_h <- obj$long; p_recovery_h <- obj$plot

obj <- save_recovery(results_ld, ld_decay_scale, c(0, 0.10, 0.25, 0.50), c("0", "0.10", "0.25", "0.50"),
                     "LD scale", "LAPRS_latent_recovery_LD_100.pdf")
recovery_ld <- obj$long; p_recovery_ld <- obj$plot

obj <- save_recovery(results_n, n, c(2000, 5000, 10000, 20000), c("2000", "5000", "10000", "20000"),
                     "Sample size (n)", "LAPRS_latent_recovery_N_100.pdf")
recovery_n <- obj$long; p_recovery_n <- obj$plot

recovery_poly <- make_recovery_long(results_poly, poly_scenario)
p_recovery_poly <- plot_recovery(recovery_poly, poly_scenario, "Genetic architecture scenario",
                                 "LAPRS recovery across genetic architecture scenarios",
                                 trans_limits = c(0.90, 1.01), trans_breaks = seq(0.90, 1, 0.02), x_angle = 25)
ggsave(file.path(BASE, "LAPRS_latent_recovery_poly_100.pdf"), p_recovery_poly, width = 14, height = 6)

results_sens_plot <- results_sens %>%
  mutate(alpha_label = factor(alpha_cis, levels = c(0.5, 1.5, 2.2), labels = c("0.5", "1.5", "2.2")),
         kappa_label = factor(kappa, levels = c(50000, 150000, 300000), labels = c("50 kb", "150 kb", "300 kb")),
         sensitivity_setting = interaction(kappa_label, alpha_label, sep = "\n", lex.order = TRUE))

recovery_sens <- make_recovery_long(results_sens_plot, sensitivity_setting)
p_recovery_sens <- plot_recovery(recovery_sens, sensitivity_setting, expression(alpha[cis] ~ "/" ~ kappa),
                                 "LAPRS latent-state recovery across prior sensitivity settings",
                                 active_limits = c(0.4, 1.01), cis_limits = c(0, 1.01), trans_limits = c(0.90, 1.01),
                                 active_breaks = seq(0.4, 1, 0.1), cis_breaks = seq(0, 1, 0.1), trans_breaks = seq(0.90, 1, 0.02), x_angle = 35)
ggsave(file.path(BASE, "LAPRS_latent_recovery_sens_100.pdf"), p_recovery_sens, width = 14, height = 6)
