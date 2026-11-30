# fig_irw.R -- Figure 7, fig/irw.pdf
# Inputs: report/data/phase4_tables.csv (Phase 4, the 1,566 tables with usable results);
#   report/data/partA_replication_summary.rds (Phase 3 Part A replications, grey cloud).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
tb <- read.csv(rd("phase4_tables.csv"), stringsAsFactors = FALSE)
tb <- tb[tb$n_folds_ok_grm >= 3 & is.finite(tb$mean_ctt_grm_c1), ]
cmp <- c(ctt_grm = "CTT → GRM", gpcm_grm = "GPCM → GRM", grm_nrm = "GRM → NRM")
a <- do.call(rbind, lapply(names(cmp), function(k) rbind(
  data.frame(comparison = cmp[[k]], index = "omega[c]", value = tb[[paste0("mean_", k, "_c1")]]),
  data.frame(comparison = cmp[[k]], index = "omega[t]", value = tb[[paste0("mean_", k, "_t")]]))))
a$comparison <- factor(a$comparison, cmp)
# per-facet x windows: GPCM -> GRM on [-0.01, 0.03]; GRM -> NRM on its 1st-99th percentile range
# (a few outlying tables otherwise stretch the axis until the density is a spike); values outside are dropped
gn <- a$value[a$comparison == "GRM → NRM"]
win <- list("GPCM → GRM" = c(-0.01, 0.03), "GRM → NRM" = unname(stats::quantile(gn, c(0.01, 0.99), na.rm = TRUE)))
for (k in names(win)) {
  drop <- a$comparison == k & (a$value < win[[k]][1] | a$value > win[[k]][2])
  message(sprintf("%s facet: %d of %d table values outside [%.3f, %.3f] not shown", k, sum(drop), sum(a$comparison == k), win[[k]][1], win[[k]][2]))
  a <- a[!drop, ]
}
vl <- data.frame(comparison = factor(cmp, cmp), x = c(0.075, 0, 0), lt = c("dashed", "dotted", "dotted"))
pa <- ggplot(a, aes(value, color = index, fill = index)) +
  geom_density(alpha = 0.3) +
  geom_vline(data = vl, aes(xintercept = x, linetype = lt), show.legend = FALSE, color = ROLE$ref) +
  geom_text(data = vl[1, ], aes(x = x, y = Inf, label = "dichotomous\nreference"), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.2, size = 2.6, color = ROLE$ref) +
  scale_linetype_identity() +
  facet_wrap(~comparison, scales = "free") +
  scale_x_continuous(n.breaks = 3) +
  scale_color_manual(values = unname(ROLE$index[c("omega_c", "omega_t")]), labels = c(expression(omega[c]), expression(omega[t]))) +
  scale_fill_manual(values = unname(ROLE$index[c("omega_c", "omega_t")]), labels = c(expression(omega[c]), expression(omega[t]))) +
  labs(x = "Table mean IMV", y = "Density", color = NULL, fill = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
w <- readRDS(rd("partA_replication_summary.rds"))
cloud <- data.frame(imv = abs(w$t.wrong_true), absBIC = abs(w$dBIC))
pts <- data.frame(imv = abs(tb$mean_gpcm_grm_t), absBIC = abs(tb$dBIC))
n_ul <- sum(pts$absBIC > 10 & pts$imv < 0.001, na.rm = TRUE)
# panel (b) plots the tables with full-data GRM and GPCM fits (a finite dBIC), so the
# count is out of those, not out of every usable table
n_full <- sum(is.finite(tb$dBIC))
xmax <- unname(stats::quantile(c(cloud$imv, pts$imv), 0.99, na.rm = TRUE))
pb <- ggplot(pts, aes(imv, pmax(absBIC, 0.01))) +
  geom_point(data = cloud, color = ROLE$sim_cloud, size = 0.5) +
  geom_point(alpha = 0.5, size = 0.9, color = ROLE$irw_tables) +
  geom_vline(xintercept = 0.001, linetype = "dashed", color = ROLE$ref) + geom_hline(yintercept = 10, linetype = "dashed", color = ROLE$ref) +
  annotate("label", x = 0.03 * xmax, y = 3 * max(pts$absBIC, na.rm = TRUE), hjust = 0, vjust = 1, size = 2.6,
           border.colour = NA, alpha = 0.85, color = ROLE$ref,
           label = sprintf("%s of %s tables", format(n_ul, big.mark = ","), format(n_full, big.mark = ","))) +
  scale_y_log10(breaks = log_breaks_bic, labels = log_labels_bic) + coord_cartesian(xlim = c(0, xmax)) +
  labs(x = "IMV of the GRM\nover the GPCM", y = "|ΔBIC|") +
  theme_bw(base_size = 11)
p <- (pa | pb) + plot_layout(widths = c(2.1, 1)) + plot_annotation(tag_levels = "a")
save_fig(p, "irw", 6.5, 3.6)
message(sprintf("panel (b): %d of %d tables with full-data fits have |dBIC| > 10 and IMV < 0.001 (%d usable tables)", n_ul, n_full, nrow(tb)))
