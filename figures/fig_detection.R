# fig_detection.R -- Figure 5, fig/detection.pdf, and fig/detection_fpr.pdf, the same
# figure with each diagnostic's false-positive rate on clean items (dashed), so the
# dotted line at 0.05 is not read as every series' rate
# Inputs: report/tables/p3b_detection.csv (Phase 3 Part B: Index 5, Index 6, premium); report/data/partB0_boot_grm.rds
#   (Phase 4 Part 0: negative GRM boundary, bootstrap rule); report/data/partB_items.rds (weak NRM boundary,
#   absolute rule omega_{k,k+1} < 0.01). Detection rate = share of target items flagged.
#   report/tables/p3b_fpr_old_new.csv (rate_new): false-positive rate on clean items
#   (items 4-15, every departure) by N, for detection_fpr.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
det <- read.csv(rt("p3b_detection.csv"), stringsAsFactors = FALSE)
q <- c("Index 5 (negated)" = "Index 5", "Index 6 (negated)" = "Index 6", "premium omega_c(1) (GRM -> NRM)" = "Premium (ωc)")
a <- det[det$quantity %in% names(q) & det$departure != "D0", ]
a <- data.frame(departure = a$departure, N = a$N, quantity = q[a$quantity], rate = a$TPR)
bg <- readRDS(rd("partB0_boot_grm.rds")); bg <- bg[bg$item <= 3 & bg$departure != "D0", ]
b <- aggregate(cbind(rate = hi < 0) ~ departure + N, bg, mean); b$quantity <- "Negative GRM boundary (bootstrap)"
B <- readRDS(rd("partB_items.rds")); B <- B[B$target & B$departure != "D0", ]
B$weak <- apply(B[, c("sep_nrm_01", "sep_nrm_12", "sep_nrm_23", "sep_nrm_34")], 1, function(v) any(v < 0.01))
w <- aggregate(cbind(rate = weak) ~ departure + N, B, mean); w$quantity <- "Weak NRM boundary (absolute)"
d <- rbind(a, b[, names(a)], w[, names(a)])
d$quantity <- factor(d$quantity, c("Index 5", "Index 6", "Premium (ωc)", "Negative GRM boundary (bootstrap)", "Weak NRM boundary (absolute)"))
dl <- c(D1 = "D1 swapped labels", D2 = "D2 indistinct neighbours", D3 = "D3 severe mislabeling")
d$departure <- factor(dl[d$departure], dl)
p <- ggplot(d, aes(N, rate, color = quantity)) +
  geom_hline(yintercept = 0.05, linetype = "dotted", color = ROLE$ref) +
  geom_line() + geom_point(size = 1.3) +
  scale_x_log10(breaks = c(250, 500, 1000, 2500), labels = c("250", "500", "1,000", "2,500"),
                expand = expansion(mult = 0.12)) +
  scale_y_continuous(limits = c(0, 1)) +
  facet_wrap(~departure, nrow = 1) +
  scale_color_manual(values = ROLE$diagnostic) +
  labs(y = "Detection rate", color = NULL) +
  guides(color = guide_legend(ncol = 3, byrow = TRUE)) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
save_fig(p, "detection", 6.5, 3.2)

# the same figure with the false-positive rate on clean items of each diagnostic (dashed);
# the rate is over every departure, so each panel shows the same dashed lines
fq <- c("Index 5 (negated)" = "Index 5", "Index 6 (negated)" = "Index 6", "premium omega_c(1) (GRM -> NRM)" = "Premium (ωc)",
        "negative GRM boundary (bootstrap)" = "Negative GRM boundary (bootstrap)", "weak NRM boundary (absolute)" = "Weak NRM boundary (absolute)")
fp <- read.csv(rt("p3b_fpr_old_new.csv"), stringsAsFactors = FALSE)
fp <- fp[fp$quantity %in% names(fq), ]
stopifnot(nrow(fp) == 20)
f <- do.call(rbind, lapply(levels(d$departure), function(dp) data.frame(departure = dp, N = fp$N, quantity = fq[fp$quantity], rate = fp$rate_new)))
f$quantity <- factor(f$quantity, levels(d$quantity)); f$departure <- factor(f$departure, dl)
d$what <- "Detection rate (target items)"; f$what <- "False-positive rate (clean items)"
p2 <- ggplot(rbind(d, f), aes(N, rate, color = quantity, linetype = what, group = interaction(quantity, what))) +
  geom_hline(yintercept = 0.05, linetype = "dotted", color = ROLE$ref_grey) +
  geom_line() + geom_point(aes(shape = what), size = 1.3) +
  scale_x_log10(breaks = c(250, 500, 1000, 2500), labels = c("250", "500", "1,000", "2,500"),
                expand = expansion(mult = 0.12)) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_linetype_manual(values = c("solid", "dashed")) +
  scale_shape_manual(values = c(16, 1)) +
  facet_wrap(~departure, nrow = 1) +
  scale_color_manual(values = ROLE$diagnostic) +
  labs(y = "Rate", color = NULL, linetype = NULL, shape = NULL) +
  guides(color = guide_legend(ncol = 3, byrow = TRUE, order = 1), linetype = guide_legend(nrow = 1, order = 2),
         shape = guide_legend(nrow = 1, order = 2)) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.key.width = grid::unit(1.5, "lines"), legend.text = element_text(size = 9),
        legend.spacing.y = grid::unit(0, "pt"), legend.margin = margin(0, 0, 0, 0))
save_fig(p2, "detection_fpr", 6.5, 3.7)
