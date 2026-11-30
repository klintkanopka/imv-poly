# fig_profiles.R -- Figure 6, fig/profiles.pdf
# Input: report/data/partB_items.rds (Phase 3 Part B), N = 2,500. Clean = target positions (items 1-3) under D0;
#   D1-D3 = target items. Points: mean over replications (items 1-3 pooled); bars: 2.5 and 97.5 percentiles.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
B <- readRDS(rd("partB_items.rds")); B <- B[B$N == 2500 & B$target, ]
bl <- c("01" = "0|1", "12" = "1|2", "23" = "2|3", "34" = "3|4")
d <- do.call(rbind, lapply(c("grm", "nrm"), function(m) do.call(rbind, lapply(names(bl), function(k) {
  v <- paste0("sep_", m, "_", k)
  s <- aggregate(B[[v]], list(departure = B$departure), function(x) c(mean = mean(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975))))
  data.frame(departure = s$departure, fit = toupper(m), boundary = bl[[k]], s$x)
}))))
d$departure <- factor(c(D0 = "Clean", D1 = "D1", D2 = "D2", D3 = "D3")[d$departure], c("Clean", "D1", "D2", "D3"))
d$fit <- factor(d$fit, c("GRM", "NRM"))
pd <- position_dodge(width = 0.45)
p <- ggplot(d, aes(boundary, mean, color = fit)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = ROLE$ref) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, position = pd) +
  geom_point(position = pd, size = 1.6) +
  facet_wrap(~departure, nrow = 1) +
  scale_color_manual(values = ROLE$model[c("GRM", "NRM")]) +
  labs(x = "Boundary", y = expression("Boundary IMV " * omega[k*","*k+1]), color = "Fit") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
save_fig(p, "profiles", 6.5, 3.4)
