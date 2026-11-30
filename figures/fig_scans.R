# fig_scans.R -- Figure 2, fig/scans.pdf
# Inputs: GRM panel -- report/tables/scan_summary.csv (Phase 0, Section 5.4: N = 500, 500 replications,
#   1PL dichotomous fits, a fixed at 1); GPCM panel -- report/tables/e5_summary.csv (Phase 1-2, E5:
#   information-matched GPCM, N = 2,000, 500 replications, 2PL dichotomous fits).
# GRM_SOURCE = "e5" draws the GRM panel from E5's GRM scan instead (same design as the GPCM panel, N = 2,000).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
GRM_SOURCE <- Sys.getenv("GRM_SOURCE", "phase0")
lab <- c(omega_01 = "omega01", omega_02 = "omega02", c = "omegac", t = "omegat")
e5 <- read.csv(rt("e5_summary.csv"), stringsAsFactors = FALSE)
pick_e5 <- function(dg) {
  x <- e5[e5$dgm == dg & e5$quantity %in% c("omega_01", "omega_02", "true_c1", "true_t"), ]
  x$series <- c(omega_01 = "omega01", omega_02 = "omega02", true_c1 = "omegac", true_t = "omegat")[x$quantity]
  x[, c("b2", "series", "mean", "lo", "hi")]
}
if (GRM_SOURCE == "phase0") {
  s0 <- read.csv(rt("scan_summary.csv"), stringsAsFactors = FALSE)
  g <- s0[s0$dgm == "grm" & s0$index %in% c("omega_01", "omega_02", "grm_omega_c", "grm_omega_t"), ]
  g$series <- c(omega_01 = "omega01", omega_02 = "omega02", grm_omega_c = "omegac", grm_omega_t = "omegat")[g$index]
  g <- g[, c("b2", "series", "mean", "lo", "hi")]
} else g <- pick_e5("grm")
panels <- c("GRM data", "GPCM data (information matched)")
d <- rbind(cbind(panel = panels[1], g), cbind(panel = panels[2], pick_e5("gpcm")))
d$panel <- factor(d$panel, panels)
ser <- c("omega01", "omega02", "omegac", "omegat")
d$series <- factor(d$series, ser)
labs_ser <- c(expression(omega[0*","*1]), expression(omega[0*","*2]), expression(omega[c]), expression(omega[t]))
shade <- data.frame(panel = factor(panels[2], panels), xmin = -0.5, xmax = -0.25)
vref <- data.frame(panel = factor(panels, panels), x = c(0, -0.25))
p <- ggplot(d, aes(b2, mean, color = series, fill = series, linetype = series)) +
  geom_rect(data = shade, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = ROLE$shade) +
  geom_vline(data = vref, aes(xintercept = x), linetype = "dotted", color = ROLE$ref_grey) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, color = NA) +
  geom_line() +
  facet_wrap(~panel) +
  scale_color_manual(values = unname(ROLE$index[c("omega_01", "omega_02", "omega_c", "omega_t")]), labels = labs_ser) +
  scale_fill_manual(values = unname(ROLE$index[c("omega_01", "omega_02", "omega_c", "omega_t")]), labels = labs_ser) +
  scale_linetype_manual(values = c("dotted", "dotted", "solid", "dashed"), labels = labs_ser) +
  labs(x = expression(b[2]), y = "IMV against CTT", color = NULL, fill = NULL, linetype = NULL) +
  guides(color = guide_legend(nrow = 1)) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
save_fig(p, "scans", 6.5, 3.8)
message("GRM panel source: ", GRM_SOURCE)
