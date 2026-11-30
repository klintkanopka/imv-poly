# make_v3.R -- build the manuscript figures and tables of the final rerun
# into manuscript/fig/ and manuscript/tab/.
#
# Usage: Rscript figures/make_v3.R section3      (from any directory)
#        Rscript figures/make_v3.R section45
#        Rscript figures/make_v3.R section6
#        Rscript figures/make_v3.R appendixD
#        Rscript figures/make_v3.R s6
#        Rscript figures/make_v3.R appendix
#        Rscript figures/make_v3.R s8
#        Rscript figures/make_v3.R all          (every set above)
# section3: Figures 1-3 and S1, Tables 1, S1 and S4 from report_v3/tables
# (study S1). Figure 2 takes both panels from E5 (GRM_SOURCE=e5).
# section45: Figures 4-6, Tables 2, 3, S2 and S3 from studies S2 and S3
# (report_v3/data from s23/collect.R, report_v3/tables from s23/analyze.R).
# section6: Figure 7, Tables 4, 5 and the sign-by-K table, Tables S5-S7 from
# S4 and S5 (report_v3/data and report_v3/tables from s5/analyze.R).
# appendixD: Figure S0 (information curves of E0) from report_v3/inputs.
# s6: the plug-in against marginal table of study S6 from report_v3/tables
# (s6/collect.R); tables only, so it also builds on Torch.
# appendix: the appendix tables added after S6 (tab_A_*), from report_v3/tables
# (and report_v3/s4_pilot/d4_counts.csv); tables only.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
what <- commandArgs(trailingOnly = TRUE)[1]
sets <- list(
  section3 = list(env = c(FIG_RT = "report_v3/tables", GRM_SOURCE = "e5"),
                  scripts = c("fig_collapse.R", "fig_scans.R", "fig_prevalence.R", "fig_S1_samplesize.R",
                              "tab_merging.R", "tab_S1_E2grid.R", "tab_S4_relabel.R")),
  # Section 4-5 outputs from S2 and S3 (s23/collect.R into report_v3/data, s23/analyze.R into report_v3/tables)
  section45 = list(env = c(FIG_RD = "report_v3/data", FIG_RT = "report_v3/tables"),
                   scripts = c("fig_selection.R", "fig_detection.R", "fig_profiles.R",
                               "tab_benchmark.R", "tab_selection.R", "tab_S2_benchmark_full.R", "tab_S3_signK_sim.R",
                               "fig_selection_byJ.R", "tab_ordering.R")),   # revision candidates (s23/fig5_clusters.R, s23/ordering_table.R)
  # Section 6 outputs from S4 and S5 (s5/analyze.R writes the Phase 4 and 5 layout into report_v3/data)
  section6 = list(env = c(FIG_RD = "report_v3/data", FIG_RT = "report_v3/tables"),
                  scripts = c("fig_irw.R", "tab_funnel.R", "tab_exemplars.R", "tab_signK.R", "tab_S5_index5_null.R",
                              "tab_S6_appendixB.R", "tab_S7_irw_tables.R")),
  # Appendix D information curves from E0, an input copied unchanged to report_v3/inputs
  appendixD = list(env = c(FIG_RD = "report_v3/inputs"), scripts = "fig_S0_information.R"),
  # Study S6, plug-in against marginal predictions (s6/collect.R into report_v3/tables)
  s6 = list(env = c(FIG_RT = "report_v3/tables"), scripts = "tab_marginal.R"),
  # E6: shift curves and estimation cost (e6/part_a.R, e6/collect_b.R into report_v3/tables)
  e6 = list(env = c(FIG_RT = "report_v3/tables"), scripts = "fig_e6.R"),
  # S8: ability estimates in the fully crossed 96 S2 cells (s8/collect_truth.R --design all)
  s8 = list(env = c(FIG_RT = "report_v3/tables"), scripts = c("fig_ability_agreement.R", "fig_ability_link_grid.R", "tab_ability.R")),
  # Appendix tables from stored S2, S3, S4, S5 and S6 results
  appendix = list(env = c(FIG_RT = "report_v3/tables"),
                  scripts = c("tab_scheme.R", "tab_A_scheme.R", "tab_A_mechanism.R", "tab_A_merge.R", "tab_A_fpr.R", "tab_A_estimation.R",
                              "tab_A_marginal_models.R", "tab_A_stress.R", "tab_A_marginal_irw.R", "tab_A_pooled_irw.R", "tab_A_d4.R")))
if (is.na(what) || !what %in% c(names(sets), "all"))
  stop("usage: Rscript figures/make_v3.R ", paste(c(names(sets), "all"), collapse = " | "))
rscript <- file.path(R.home("bin"), "Rscript")
n <- 0
for (w in if (what == "all") names(sets) else what) {
  s <- sets[[w]]
  env <- c(FIG_OUT = "manuscript/fig", TAB_OUT = "manuscript/tab", s$env)
  for (f in s$scripts) {
    message("== ", w, ": ", f)
    status <- system2(rscript, file.path(here, f), env = paste0(names(env), "=", env))
    if (status != 0) stop(f, " failed (exit status ", status, ")")
    n <- n + 1
  }
}
message("all ", n, " scripts done")
