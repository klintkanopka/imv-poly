# fig_selection.R -- Figure 4, fig/selection.pdf
# Input: report/data/partA_replication_summary.rds (Phase 3 Part A, 200 replications per cell; the data of
#   the Phase 4 Part 0 item 3 redraw).
# selection: with dotted benchmarks from the dichotomous IMV paper (2PL over 1PL, 3PL over 2PL);
# selection_plain: without them.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
w <- readRDS(rd("partA_replication_summary.rds"))
d <- data.frame(dgm = factor(c(grm = "GRM", gpcm = "GPCM")[w$dgm], c("GRM", "GPCM")), N = w$N, K = factor(w$K),
                imv = w$t.wrong_true, absBIC = abs(w$dBIC))
xmax <- max(unname(stats::quantile(d$imv, 0.99)), 0.0105)  # keeps the 0.01 benchmark inside the panels
nlab <- function(n) paste("N =", formatC(n, format = "d", big.mark = ","))
d$Nl <- factor(nlab(d$N), nlab(sort(unique(d$N))))
ann <- do.call(rbind, lapply(split(d, d$Nl), function(x) data.frame(Nl = x$Nl[1],
  lab = sprintf("%.0f%%", 100 * mean(x$absBIC > 10 & x$imv < 0.001)))))
p <- ggplot(d, aes(imv, pmax(absBIC, 0.01), color = dgm, shape = K)) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_vline(xintercept = 0.001, linetype = "dashed", color = ROLE$ref) + geom_hline(yintercept = 10, linetype = "dashed", color = ROLE$ref) +
  geom_text(data = ann, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = -0.15, vjust = 1.4, size = 3, color = ROLE$ref) +
  scale_y_log10(breaks = log_breaks_bic, labels = log_labels_bic) +
  coord_cartesian(xlim = c(-0.002, xmax)) +
  facet_wrap(~Nl, nrow = 1) +
  scale_color_manual(values = ROLE$model[c("GRM", "GPCM")]) +
  labs(x = "IMV of the generating model over the other ordered model", y = "|ΔBIC|", color = "DGM", shape = "K") +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 2)), shape = guide_legend(override.aes = list(alpha = 1, size = 2))) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
save_fig(p, "selection_plain", 6, 4.5)
bench <- data.frame(x = c(0.01, 0.0005), lab = c("2PL over 1PL", "3PL over 2PL"))
p <- p + geom_vline(data = bench, aes(xintercept = x), linetype = "dotted", color = ROLE$ref) +
  geom_text(data = bench, aes(x = x, y = 0.01, label = lab), inherit.aes = FALSE, angle = 90, hjust = 0, vjust = -0.4, size = 2.3, color = ROLE$ref)
save_fig(p, "selection", 6, 4.5)
