# fig_S0_information.R -- Appendix D, fig/S0_information.pdf
# Input: e0_info_curves.rds (Phase 1-2, E0; report_v3/inputs in the final rerun): GRM items (a = 1, span 2, c = 0) and matched GPCM items.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
cv <- readRDS(rd("e0_info_curves.rds"))
cv <- cv[cv$c == 0 & cv$theta >= -3 & cv$theta <= 3, ]
cv$model <- factor(ifelse(cv$model == "GRM", "GRM", "Matched GPCM"), c("GRM", "Matched GPCM"))
cv$Kl <- factor(paste("K =", cv$K), paste("K =", c(3, 5, 7)))
p <- ggplot(cv, aes(theta, info, color = model)) +
  geom_line() +
  facet_wrap(~Kl, nrow = 1) +
  scale_color_manual(values = unname(ROLE$model[c("GRM", "GPCM")])) +
  labs(x = "θ", y = "Item information I(θ)", color = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
save_fig(p, "S0_information", 6.5, 2.6)
