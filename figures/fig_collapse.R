# fig_collapse.R -- Figure 1, fig/collapse.pdf, and its appendix version, fig/collapse_alternatives.pdf
# Inputs: report/tables/collapse_convergence.csv (K = 3 -> 2) and collapse_convergence_k5.csv
# (K = 5 -> 4); Phase 0, test_weights.R; oracle, N = 200,000. Each line is an index divided by
# the same index of the collapsed item: the dichotomous omega at K = 3, the merged four-category
# item at K = 5. A line tending to 1 means the index is continuous across the collapse.
# collapse: the adopted weights only, one line per vanishing category.
# collapse_alternatives: the adopted weights against pairs only (omega_t) and count-based weights.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
d3 <- read.csv(rt("collapse_convergence.csv"), stringsAsFactors = FALSE)
d3 <- d3[d3$sequence %in% c("middle", "top", "bottom"), ]
d5 <- read.csv(rt("collapse_convergence_k5.csv"), stringsAsFactors = FALSE)
W <- c(adopted = "Adopted", pairs = "Pairs only", draft = "Count-based")
series <- function(d, K) rbind(
  data.frame(K = K, sequence = d$sequence, f = d$f, index = "omega[c]", weights = W[["adopted"]], ratio = d$r_omega_c_pairs),
  data.frame(K = K, sequence = d$sequence, f = d$f, index = "omega[c]", weights = W[["draft"]], ratio = d$r_omega_c_either_2s),
  data.frame(K = K, sequence = d$sequence, f = d$f, index = "omega[t]", weights = W[["adopted"]], ratio = d$r_omega_t_varadj),
  data.frame(K = K, sequence = d$sequence, f = d$f, index = "omega[t]", weights = W[["pairs"]], ratio = d$r_omega_t_pairs),
  data.frame(K = K, sequence = d$sequence, f = d$f, index = "omega[t]", weights = W[["draft"]], ratio = d$r_omega_t_category))
long <- rbind(series(d3, "K == 3 %->% 2"), series(d5, "K == 5 %->% 4"))
lev <- c(bottom = "Bottom", middle = "Middle", top = "Top")
long$sequence <- factor(lev[long$sequence], lev)
long$weights <- factor(long$weights, unname(W))
long$panel <- factor(paste0(long$K, "~~", long$index),
                     c("K == 3 %->% 2~~omega[c]", "K == 3 %->% 2~~omega[t]", "K == 5 %->% 4~~omega[c]", "K == 5 %->% 4~~omega[t]"))
x_lab <- "Proportion of responses in the vanishing category"
y_lab <- "Ratio to the same index of the merged item"
x_log <- scale_x_log10(breaks = c(0.1, 0.01, 0.001), labels = c("0.1", "0.01", "0.001"))

p1 <- ggplot(long[long$weights == W[["adopted"]], ], aes(f, ratio, color = sequence, shape = sequence)) +
  geom_hline(yintercept = 1, linetype = "dotted", color = ROLE$ref) +
  geom_line() + geom_point(size = 1.4) +
  x_log +
  facet_grid(. ~ panel, labeller = labeller(panel = label_parsed)) +
  scale_color_manual(values = ROLE$vanishing) +
  scale_shape_manual(values = c(Bottom = 16, Middle = 17, Top = 15)) +
  labs(x = x_lab, y = sub(" of the", "\nof the", y_lab), color = "Vanishing category", shape = "Vanishing category") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
save_fig(p1, "collapse", 8, 3.3)

lev_long <- c(Bottom = "Bottom category", Middle = "Middle category", Top = "Top category")
long$sequence <- factor(lev_long[as.character(long$sequence)], lev_long)
p2 <- ggplot(long, aes(f, ratio, color = weights)) +
  geom_hline(yintercept = 1, linetype = "dotted", color = ROLE$ref) +
  geom_line() + geom_point(size = 1.1) +
  x_log +
  facet_grid(sequence ~ panel, labeller = labeller(panel = label_parsed)) +
  scale_color_manual(values = ROLE$weights) +
  labs(x = x_lab, y = y_lab, color = "Weights") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
save_fig(p2, "collapse_alternatives", 8, 5.5)
