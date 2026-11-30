# fig_selection_byJ.R -- candidate replacement for Figure 5, fig/selection_byJ.pdf
# (fig/selection is unchanged). As fig_selection.R, with test length J in the
# facet rows and K, which explains the most variance in both outcomes within
# each N (s23/fig5_clusters.R), by colour; generating model by shape. The panel
# percentages are computed per panel; pooled over J they must equal those of
# Figure 5.
# Input: report/data/partA_replication_summary.rds (S2, 96 cells x 200 replications).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
w <- readRDS(rd("partA_replication_summary.rds"))
stopifnot(nrow(w) == 19200)
d <- data.frame(dgm = factor(c(grm = "GRM", gpcm = "GPCM")[w$dgm], c("GRM", "GPCM")), N = w$N, K = factor(w$K),
                J = factor(paste("J =", w$J), paste("J =", sort(unique(w$J)))), imv = w$t.wrong_true, absBIC = abs(w$dBIC))
small <- function(x) mean(x$absBIC > 10 & x$imv < 0.001)
pooled <- round(100 * vapply(split(d, d$N), small, 0))
stopifnot(identical(unname(pooled), c(19, 23, 24, 27)))   # Figure 5's panel percentages
xmax <- max(unname(stats::quantile(d$imv, 0.99)), 0.0105)
nlab <- function(n) paste("N =", formatC(n, format = "d", big.mark = ","))
d$Nl <- factor(nlab(d$N), nlab(sort(unique(d$N))))
ann <- do.call(rbind, lapply(split(d, list(d$Nl, d$J), drop = TRUE), function(x)
  data.frame(Nl = x$Nl[1], J = x$J[1], lab = sprintf("%.0f%%", 100 * small(x)))))
bench <- data.frame(x = c(0.01, 0.0005), lab = c("2PL over 1PL", "3PL over 2PL"))
p <- ggplot(d, aes(imv, pmax(absBIC, 0.01), color = K, shape = dgm)) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_vline(xintercept = 0.001, linetype = "dashed", color = ROLE$ref) + geom_hline(yintercept = 10, linetype = "dashed", color = ROLE$ref) +
  geom_vline(data = bench, aes(xintercept = x), linetype = "dotted", color = ROLE$ref) +
  geom_text(data = bench, aes(x = x, y = 0.01, label = lab), inherit.aes = FALSE, angle = 90, hjust = 0, vjust = -0.4, size = 2.3, color = ROLE$ref) +
  geom_text(data = ann, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = -0.15, vjust = 1.4, size = 3, color = ROLE$ref) +
  scale_y_log10(breaks = log_breaks_bic, labels = log_labels_bic) +
  coord_cartesian(xlim = c(-0.002, xmax)) +
  facet_grid(J ~ Nl) +
  scale_color_manual(values = ROLE$K) +
  scale_shape_manual(values = c(GRM = 16, GPCM = 17)) +
  labs(x = "IMV of the generating model over the other ordered model", y = "|ΔBIC|", color = "K", shape = "DGM") +
  guides(color = guide_legend(order = 1, override.aes = list(alpha = 1, size = 2)),
         shape = guide_legend(order = 2, override.aes = list(alpha = 1, size = 2))) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
save_fig(p, "selection_byJ", 6.5, 6.5)
message("panel percentages: ", paste(sprintf("%s, %s: %s", ann$J, ann$Nl, ann$lab), collapse = "; "))
