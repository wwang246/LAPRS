library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(cowplot)
library(scales)
library(grid)

protein_name <- "IL6R"
gene_chr_i <- 1L
gene_pos_i <- 154377669
postfit_file <- "/path/to/work/protein_temp/postfit_IL6R_covadj.rds"
fit_file <- "/path/to/work/protein_temp/fit_IL6R_covadj.Rdata"
hm3_file <- "/path/to/project/Protein_PRS/methods/main_framework/hm3_prep.Rdata"
out_pdf <- "/path/to/work/protein_temp/LAPRS_motivating_example_IL6R_covadj_final.pdf"
out_png <- "/path/to/work/protein_temp/LAPRS_motivating_example_IL6R_covadj_final.png"

load_named_object <- function(file, pattern){
  e <- new.env()
  nms <- load(file, envir = e)
  nm <- nms[grepl(pattern, nms, ignore.case = TRUE)][1L]
  if(is.na(nm)) stop("No object matching '", pattern, "' in ", file)
  get(nm, envir = e)
}

make_pip_group <- function(r){
  out <- rep("0.70 and below", length(r))
  out[r >= 0.80] <- "0.80"
  out[r >= 0.90] <- "0.90"
  out[r >= 0.95] <- "0.95"
  out[r >= 0.999] <- "1.00"
  factor(out, levels = c("0.70 and below", "0.80", "0.90", "0.95", "1.00"))
}

add_posterior_fields <- function(dat, gene_pos = NULL){
  dat[, `:=`(pos = as.numeric(pos), beta = as.numeric(beta), r = as.numeric(r),
             cis_post = as.numeric(cis_post), trans_post = as.numeric(trans_post))]
  dat[, cis_membership := fifelse(is.finite(r) & r > 1e-8 & is.finite(cis_post), cis_post / r, 0)]
  dat[, cis_membership := pmin(pmax(cis_membership, 0), 1)]
  dat[, pip_group := make_pip_group(r)]
  if(!is.null(gene_pos)) dat[, distance_mb := (pos - gene_pos) / 1e6]
  dat
}

pip_sizes <- c("0.70 and below" = 1.5, "0.80" = 3.0, "0.90" = 4.8, "0.95" = 6.5, "1.00" = 8.5)

posterior_scales <- function(effect_limit){
  list(
    scale_size_manual(values = pip_sizes, limits = names(pip_sizes), drop = FALSE),
    scale_alpha_continuous(limits = c(0, 1), range = c(0.65, 1.00)),
    scale_fill_gradient2(low = "#c44e52", mid = "white", high = "#4c5fc1",
                         midpoint = 0, limits = c(-effect_limit, effect_limit), oob = scales::squish),
    guides(size = "none", alpha = "none", fill = "none")
  )
}

postfit_results <- readRDS(postfit_file)
fit <- load_named_object(fit_file, "fit")
hm3_prep <- load_named_object(hm3_file, "hm3")
variant_map <- as.data.table(hm3_prep$variant_map)

fit_map <- variant_map[match(fit$x_col, variant_map$x_col)]
stopifnot(nrow(fit_map) == length(fit$x_col), !anyNA(fit_map$chr), !anyNA(fit_map$pos), !anyNA(fit_map$rsID))

fit_df <- data.table(
  x_col = fit$x_col, chr = as.integer(fit_map$chr), pos = as.numeric(fit_map$pos),
  rsID = as.character(fit_map$rsID), beta = as.numeric(fit$beta), r = as.numeric(fit$r),
  cis_post = as.numeric(fit$gamma[, "cis"]), trans_post = as.numeric(fit$gamma[, "trans"])
)
fit_df[, cis_membership := fifelse(is.finite(r) & r > 1e-8 & is.finite(cis_post), cis_post / r, 0)]
fit_df[, cis_membership := pmin(pmax(cis_membership, 0), 1)]
fit_df[, pip_group := make_pip_group(r)]
fit_df[, is_local := chr == gene_chr_i & abs(pos - gene_pos_i) <= 1e6]

local_dat <- add_posterior_fields(as.data.table(copy(postfit_results$local_all)), gene_pos_i)
peak_dat <- add_posterior_fields(as.data.table(copy(postfit_results$independent_peaks)), gene_pos_i)
peak_label_dat <- peak_dat[r >= 0.50]
setorder(peak_label_dat, distance_mb)
if(nrow(peak_label_dat)){
  peak_label_dat[, label_side := rep(c("above", "below"), length.out = .N)]
  peak_label_dat[, label_y := fifelse(label_side == "above", r + 0.11, r - 0.11)]
}

# Panel A: distance-informed prior
alpha_cis <- 1.5
kappa <- 1.5e5
prior_dat <- data.frame(distance_mb = seq(0, 2, length.out = 1000))
prior_dat$pi_cis <- plogis(alpha_cis - prior_dat$distance_mb * 1e6 / kappa)

p1 <- ggplot(prior_dat, aes(distance_mb, pi_cis)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.5) +
  geom_vline(xintercept = 1, linetype = "dotted", linewidth = 0.5) +
  annotate("text", x = 1.04, y = 0.82, label = "1 Mb reference", hjust = 0, size = 3.5) +
  labs(tag = "a", x = "Distance from protein-coding gene (Mb)", y = expression(pi[j*", cis"]),
       title = "Distance-informed prior probability") +
  coord_cartesian(ylim = c(0, 1.05)) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), plot.tag = element_text(size = 14), legend.position = "none")

# Genome-wide coordinates
chr_info <- fit_df[, .(chr_min = min(pos, na.rm = TRUE), chr_max = max(pos, na.rm = TRUE)), by = chr]
setorder(chr_info, chr)
chr_info[, `:=`(chr_len = chr_max - chr_min, offset = c(0, cumsum(chr_max - chr_min + 1e7)[-.N]))]
fit_df <- merge(fit_df, chr_info[, .(chr, chr_min, offset)], by = "chr", all.x = TRUE, sort = FALSE)
fit_df[, cum_pos := pos - chr_min + offset]
axis_df <- fit_df[, .(axis_pos = (min(cum_pos, na.rm = TRUE) + max(cum_pos, na.rm = TRUE)) / 2), by = chr]
setorder(axis_df, chr)

gene_chr_min <- chr_info[chr == gene_chr_i, chr_min]
gene_offset <- chr_info[chr == gene_chr_i, offset]
gene_cum_pos <- gene_pos_i - gene_chr_min + gene_offset
genome_range <- diff(range(fit_df$cum_pos, na.rm = TRUE))
candidate_nonlocal <- fit_df[!is_local & r >= 0.50]
setorder(candidate_nonlocal, -r)
effect_limit <- max(max(abs(c(candidate_nonlocal$beta, peak_dat$beta)), na.rm = TRUE), 0.05)

# Panel B
p2 <- ggplot() +
  geom_point(data = fit_df[r < 0.70], aes(cum_pos, r), size = 0.45, color = "grey75", alpha = 0.25) +
  geom_point(data = fit_df[r >= 0.70], aes(cum_pos, r, size = pip_group, fill = beta, alpha = cis_membership),
             shape = 21, color = "black", stroke = 0.55) +
  geom_vline(xintercept = gene_cum_pos, linetype = "dashed", linewidth = 0.6) +
  annotate("text", x = gene_cum_pos + 0.012 * genome_range, y = 1.20, label = protein_name,
           hjust = 0, vjust = 0, size = 3.5) +
  scale_x_continuous(breaks = axis_df$axis_pos, labels = axis_df$chr) +
  posterior_scales(effect_limit) +
  labs(tag = "b", x = "Chromosome", y = "Posterior inclusion probability",
       title = paste0("Genome-wide posterior evidence for ", protein_name)) +
  coord_cartesian(ylim = c(0, 1.25), clip = "off") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), plot.tag = element_text(size = 14),
        axis.text.x = element_text(size = 7), legend.position = "none")

# Panel C
p3 <- ggplot() +
  geom_point(data = local_dat[r < 0.70], aes(distance_mb, r), size = 0.45, color = "grey75", alpha = 0.25) +
  geom_point(data = local_dat[r >= 0.70], aes(distance_mb, r, size = pip_group, fill = beta, alpha = cis_membership),
             shape = 21, color = "black", stroke = 0.55) +
  geom_text_repel(data = peak_label_dat, aes(distance_mb, label_y, label = rsID), inherit.aes = FALSE,
                  size = 2.9, box.padding = 0.35, point.padding = 0.30, force = 2, force_pull = 0.10,
                  direction = "both", max.overlaps = Inf, min.segment.length = 0, seed = 123,
                  ylim = c(0.78, 1.16)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6) +
  annotate("text", x = 0.035, y = 0.25, label = protein_name, angle = 90,
           hjust = 0, vjust = -0.4, size = 3.2) +
  posterior_scales(effect_limit) +
  labs(tag = "c", x = paste0("Position relative to ", protein_name, " (Mb)"),
       y = "Posterior inclusion probability", title = paste0(protein_name, " locus: +/- 1 Mb zoom")) +
  coord_cartesian(xlim = c(-1.05, 1.05), ylim = c(0, 1.18), clip = "off") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), plot.tag = element_text(size = 14), legend.position = "none")

# Legend
legend_plot <- ggplot() +
  geom_point(data = data.frame(pip_group = factor(names(pip_sizes), levels = names(pip_sizes)),
                               x = seq_along(pip_sizes), y = 1),
             aes(x, y, size = pip_group), shape = 21, fill = "grey90", color = "black", stroke = 0.6) +
  geom_point(data = data.frame(cis_membership = c(0, .25, .5, .75, 1), x = 1:5, y = 1),
             aes(x, y, alpha = cis_membership), shape = 16, size = 5, color = "#4c5fc1") +
  geom_point(data = data.frame(beta = c(-effect_limit, 0, effect_limit), x = 1:3, y = 1),
             aes(x, y, fill = beta), shape = 21, size = 5, color = NA) +
  scale_size_manual(name = "Posterior inclusion\nprobability", values = pip_sizes,
                    limits = names(pip_sizes), breaks = names(pip_sizes), drop = FALSE) +
  scale_alpha_continuous(name = "Posterior cis\nmembership", limits = c(0, 1), range = c(.65, 1),
                         breaks = c(0, .25, .5, .75, 1)) +
  scale_fill_gradient2(name = "Effect size", low = "#c44e52", mid = "white", high = "#4c5fc1",
                       midpoint = 0, limits = c(-effect_limit, effect_limit),
                       breaks = c(-effect_limit, 0, effect_limit), labels = function(x) sprintf("%.2f", x),
                       oob = scales::squish) +
  guides(size = guide_legend(order = 1), alpha = guide_legend(order = 2),
         fill = guide_colorbar(order = 3, barheight = unit(2.2, "cm"))) +
  theme_void() +
  theme(legend.position = "right", legend.box = "vertical", legend.justification = "center",
        legend.title = element_text(face = "bold", size = 11), legend.text = element_text(size = 9),
        legend.background = element_rect(fill = "white", color = NA),
        legend.box.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

legend_grob <- cowplot::get_legend(legend_plot)
main_plot <- (p1 | p2) / p3 + plot_layout(widths = c(1, 1.15), heights = c(1, 1))
legend_column <- cowplot::plot_grid(NULL, legend_grob, NULL, ncol = 1, rel_heights = c(0.6, 2, 0.6))
final_plot <- cowplot::plot_grid(main_plot, legend_column, nrow = 1, rel_widths = c(1, 0.20), align = "h")

ggsave(out_pdf, final_plot, width = 14, height = 8, bg = "white")
ggsave(out_png, final_plot, width = 14, height = 8, dpi = 300, bg = "white")
