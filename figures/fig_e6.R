# fig_e6.R -- E6: fig/e6_shift_cost.pdf. (a) IMV of the true
# item over a copy with every location parameter shifted by delta, on omega_t
# (the dichotomous IMV for the 2PL; log scale, delta >= 0.02), with the Part A targets marked; (b) N x the
# mean IMV of the true item over its maximum likelihood fit from N responses,
# with Monte Carlo 95 percent intervals, and the Claim 2 prediction (dotted),
# which is constant in N. Symmetric items (c = 0, b = 0); ability known.
# Inputs: report_v3/tables/e6_shift_curves.csv (e6/part_a.R),
# e6_estimation_cost.csv (e6/collect_b.R).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
pick <- c("2PL a=1 b=0", "GRM K=3 c=0", "GPCM K=3 c=0", "GRM K=5 c=0", "GPCM K=5 c=0", "GRM K=7 c=0", "GPCM K=7 c=0")
lab <- c("2PL (a = 1)", "GRM, K = 3", "GPCM, K = 3", "GRM, K = 5", "GPCM, K = 5", "GRM, K = 7", "GPCM, K = 7")
key <- function(d) { d <- d[d$item %in% pick & d$index %in% c("imv", "omega_t"), ]; d$Item <- factor(lab[match(d$item, pick)], lab); d }
sc <- key(utils::read.csv(rt("e6_shift_curves.csv"), stringsAsFactors = FALSE))
sc <- sc[sc$perturbation == "common" & sc$sign == 1 & sc$delta >= 0.02, ]   # log scale: from delta = 0.02
ec <- key(utils::read.csv(rt("e6_estimation_cost.csv"), stringsAsFactors = FALSE))
ec <- ec[!ec$excluded, ]
targets <- data.frame(y = c(0.0004, 0.0005, 0.001, 0.0044, 0.0057, 0.01),
                      lab = c("0.0004", "0.0005", "0.001", "0.0044", "0.0057", "0.01"),
                      x = c(0.02, 0.35, 0.02, 0.02, 0.35, 0.02), hj = c(0, 1, 0, 0, 1, 0))   # close pairs labelled on opposite sides
cols <- scale_color_manual(values = c(ROLE$dich, rep(unname(ROLE$K), each = 2)))
lts <- scale_linetype_manual(values = c("solid", rep(c("solid", "dashed"), 3)))
pa <- ggplot(sc, aes(delta, imv, color = Item, linetype = Item)) +
  geom_hline(data = targets, aes(yintercept = y), color = ROLE$ref_grey_light, linewidth = 0.3) +
  geom_text(data = targets, aes(x = x, y = y, label = lab, hjust = hj), inherit.aes = FALSE, vjust = -0.3, size = 2.3, color = ROLE$ref_grey) +
  geom_line() + cols + lts + scale_y_log10(breaks = c(1e-4, 1e-3, 1e-2), labels = c("0.0001", "0.001", "0.01")) +
  labs(x = "Shift of every location parameter (logits)", y = "IMV of the true item over the shifted copy") +
  theme_bw(base_size = 10) + theme(legend.position = "none")
pb <- ggplot(ec, aes(N, N_x_mean, color = Item, linetype = Item)) +
  geom_hline(aes(yintercept = predicted * N, color = Item), linetype = "dotted") +
  geom_pointrange(aes(ymin = N_x_mean - 1.96 * N_x_se, ymax = N_x_mean + 1.96 * N_x_se), size = 0.2, linetype = "solid") +
  geom_line() + cols + lts +
  scale_x_log10(breaks = c(100, 250, 500, 1000, 2500, 5000, 10000), labels = c("100", "250", "500", "1,000", "2,500", "5,000", "10,000")) +
  labs(x = "Responses N", y = "N x IMV of the true item over its fit", color = NULL, linetype = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "right")
p <- (pa | pb) + plot_layout(widths = c(1, 1.25)) + plot_annotation(tag_levels = "a")
save_fig(p, "e6_shift_cost", 8, 3.6)
