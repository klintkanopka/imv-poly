# palette.R -- the only place a figure script takes a color from.
# Sourced by common.R, so every figure script has it.
#
# The nine colors are okabeito_colors() of the see package (0.12.0), hard-coded here so
# see is not a dependency. Amber (#F5C710) is see's, not the yellow of the original
# Okabe-Ito palette (#F0E442) that ggplot2 and palette.colors("Okabe-Ito") supply.
PAL <- c(orange = "#E69F00", `light blue` = "#56B4E9", green = "#009E73", amber = "#F5C710",
         blue = "#0072B2", red = "#D55E00", purple = "#CC79A7", grey = "#999999", black = "#000000")
if (requireNamespace("see", quietly = TRUE) && !identical(unname(see::okabeito_colors()), unname(PAL)))
  stop("figures/palette.R: PAL differs from see::okabeito_colors()")

#' A palette color made lighter by transparency (the only way a lighter version is made).
pal_alpha <- function(col, alpha) grDevices::adjustcolor(col, alpha.f = alpha)

# Role-to-color mapping for the whole paper. Names are the
# factor levels the scripts use; colors are always looked up here by role.
ROLE <- list(
  model     = c(GRM = PAL[["orange"]], GPCM = PAL[["light blue"]], NRM = PAL[["green"]]),   # generating or fitted model
  index     = c(omega_c = PAL[["orange"]], omega_t = PAL[["light blue"]],
                omega_01 = PAL[["amber"]], omega_02 = PAL[["blue"]]),
  dich      = PAL[["black"]],                                                                 # dichotomous reference series (S1, the 2PL in E6)
  profile   = c(symmetric = PAL[["blue"]], skewed = PAL[["red"]]),
  profile_fill = c(symmetric = PAL[["blue"]], skewed = NA),                                  # open points for skewed: no fill
  K         = c("3" = PAL[["green"]], "5" = PAL[["amber"]], "7" = PAL[["purple"]]),
  vanishing = c(Bottom = PAL[["orange"]], Middle = PAL[["light blue"]], Top = PAL[["green"]]),
  weights   = c(Adopted = PAL[["orange"]], `Pairs only` = PAL[["green"]], `Count-based` = PAL[["light blue"]]),
  diagnostic = unname(PAL[c("orange", "light blue", "green", "amber", "blue")]),               # the five Figure 5 diagnostics, in legend order
  irw_tables = PAL[["black"]],                                                                # IRW tables in Figure 7b
  ref       = PAL[["black"]],                                                                 # reference lines and annotations drawn in black
  ref_grey  = PAL[["grey"]],                                                                  # reference lines, curves and labels drawn in grey
  # lighter greys keep their former lightness over white by transparency:
  ref_grey_light = pal_alpha(PAL[["grey"]], 0.75),                                            # was grey70
  sim_cloud = pal_alpha(PAL[["grey"]], 0.15),                                                 # was grey80 at alpha 0.3 (Figure 7b)
  shade     = pal_alpha(PAL[["grey"]], 0.13)                                                  # was ggplot's default rect fill grey35 at alpha 0.08 (Figure 2)
)
