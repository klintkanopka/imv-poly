# fig_prevalence.R -- Figure 3, fig/prevalence.pdf
# Inputs: report/tables/e2_items.csv and report/tables/e2_components.csv (Phase 1-2, E2; oracle, N = 200,000).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
it <- read.csv(rt("e2_items.csv"), stringsAsFactors = FALSE)
cp <- read.csv(rt("e2_components.csv"), stringsAsFactors = FALSE)
dg <- c(grm = "GRM", gpcm = "GPCM")
a <- rbind(
  data.frame(it[, c("dgm", "K", "c")], row = "Index", series = "omega[c]", value = it$omega_c1),
  data.frame(it[, c("dgm", "K", "c")], row = "Index", series = "omega[t]", value = it$omega_t),
  data.frame(it[, c("dgm", "K", "c")], row = "Difference", series = "omega[c] - omega[t]", value = it$omega_c1 - it$omega_t))
a$dgm <- factor(dg[a$dgm], dg); a$row <- factor(a$row, c("Index", "Difference"))
a$Kl <- factor(paste("K =", a$K), paste("K =", c(3, 5, 7)))
a$series <- factor(a$series, c("omega[c]", "omega[t]", "omega[c] - omega[t]"))
zero <- data.frame(row = factor("Difference", levels(a$row)), y = 0)
pa <- ggplot(a, aes(c, value, color = dgm, linetype = series, group = interaction(dgm, series))) +
  geom_hline(data = zero, aes(yintercept = y), linetype = "dotted", color = ROLE$ref) +
  geom_line() + geom_point(size = 1.2) +
  facet_grid(row ~ Kl, scales = "free_y") +
  scale_color_manual(values = ROLE$model[c("GRM", "GPCM")]) +
  scale_linetype_manual(values = c("solid", "dashed", "dotdash"),
                        labels = c(expression(omega[c]), expression(omega[t]), expression(omega[c] - omega[t]))) +
  guides(linetype = guide_legend(order = 1), color = guide_legend(order = 2)) +
  labs(x = "Threshold center c", y = "IMV against CTT", color = "DGM", linetype = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.spacing.y = unit(0.9, "lines"))
cp$dgm <- factor(dg[cp$dgm], dg)
cp$type <- factor(ifelse(cp$component_type == "pair", "Pair", "Threshold"), c("Pair", "Threshold"))
cp <- cp[cp$weight > 0, ]
pb <- ggplot(cp, aes(minority_prev, imv, color = dgm)) +
  geom_point(aes(shape = type), alpha = 0.5, size = 1.1) +
  geom_smooth(aes(linetype = type, group = interaction(dgm, type)), method = "loess", se = FALSE, formula = y ~ x, linewidth = 0.8) +
  scale_shape_manual(values = c(Pair = 16, Threshold = 17)) +
  guides(linetype = guide_legend(order = 1, override.aes = list(color = ROLE$ref)),
         shape = guide_legend(order = 1, override.aes = list(color = ROLE$ref, alpha = 1)), color = guide_legend(order = 2)) +
  scale_linetype_manual(values = c(Pair = "solid", Threshold = "dashed")) +
  scale_x_continuous(limits = c(0, 0.5)) +
  scale_color_manual(values = ROLE$model[c("GRM", "GPCM")]) +
  labs(x = "Minority prevalence of the indicator, min(p, 1 - p)", y = "Component IMV",
       color = "DGM", shape = "Component", linetype = "Component") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
p <- pa / pb + plot_annotation(tag_levels = "a")
save_fig(p, "prevalence", 6.5, 6)
