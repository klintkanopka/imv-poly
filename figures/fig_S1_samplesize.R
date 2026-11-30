# fig_S1_samplesize.R -- Appendix E, fig/S1_samplesize.pdf
# Input: report/tables/e4_summary.csv (Phase 1-2, E4; 1,000 replications per N). Symmetric item = GRM K = 5,
#   c = 0; skewed item = GRM K = 5, c = 1.5. The mean is relative to the N = 20,000 oracle mean of the same index.
#   The dichotomous reference is the split I(x >= 2): oracle cumulative probability, or a fitted 2PL.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
s <- read.csv(rt("e4_summary.csv"), stringsAsFactors = FALSE)
s <- s[s$item %in% c("grm_c0", "grm_c1.5") & s$index != "omega_c(2)", ]
s$item <- factor(c(grm_c0 = "Symmetric item", grm_c1.5 = "Skewed item")[s$item], c("Symmetric item", "Skewed item"))
s$index <- factor(c("omega_c(1)" = "omegac", omega_t = "omegat", "dichotomous ref (x >= 2)" = "dich")[s$index], c("omegac", "omegat", "dich"))
s$condition <- factor(c(oracle = "Oracle", fitted = "Fitted")[s$condition], c("Oracle", "Fitted"))
d <- rbind(data.frame(s[, c("item", "index", "condition", "N")], measure = "Mean relative to the\nlarge-sample value", value = s$rel_bias),
           data.frame(s[, c("item", "index", "condition", "N")], measure = "SD", value = s$sd))
d$measure <- factor(d$measure, c("Mean relative to the\nlarge-sample value", "SD"))
anc <- s[s$index == "dich" & s$condition == "Oracle" & s$N == 20000, c("item", "sd")]
Ns <- exp(seq(log(100), log(20000), length.out = 50))
ref <- do.call(rbind, lapply(seq_len(nrow(anc)), function(i) data.frame(item = anc$item[i], measure = factor("SD", levels(d$measure)),
                                                                       N = Ns, value = anc$sd[i] * sqrt(20000 / Ns))))
zero <- data.frame(measure = factor("Mean relative to the\nlarge-sample value", levels(d$measure)), y = 0)
p <- ggplot(d, aes(N, value, color = index, linetype = condition)) +
  geom_hline(data = zero, aes(yintercept = y), linetype = "dotted", color = ROLE$ref) +
  geom_line(data = ref, aes(N, value), inherit.aes = FALSE, color = ROLE$ref_grey, linewidth = 0.3) +
  geom_line() + geom_point(size = 1) +
  scale_x_log10(breaks = c(100, 500, 2500, 20000), labels = c("100", "500", "2,500", "20,000")) +
  facet_grid(measure ~ item, scales = "free_y") +
  scale_color_manual(values = unname(c(ROLE$index[c("omega_c", "omega_t")], ROLE$dich)), labels = c(expression(omega[c]), expression(omega[t]), "Dichotomous")) +
  scale_linetype_manual(values = c(Oracle = "solid", Fitted = "dashed")) +
  guides(color = guide_legend(order = 1), linetype = guide_legend(order = 2)) +
  labs(y = NULL, color = NULL, linetype = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
save_fig(p, "S1_samplesize", 6.5, 5)
