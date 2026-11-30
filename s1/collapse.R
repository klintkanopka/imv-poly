# collapse.R -- S1, Figure 1: collapse convergence on the package engine, out
# of sample (s1/collapse_lib.R). The prevalence baseline comes from a first
# draw of 200,000 (the Phase 0 draw, same seeds) and a second, independent
# draw of 200,000 is scored. The adopted series are imv_c() and imv_t() at
# their defaults, the count-based comparison series weights = "legacy", and
# the pairs-only omega_t series is recomputed from imv_t()'s components.

TEST <- "S1 collapse"
tabs <- collapse_tables(oos = TRUE, cores = N_CORES)
lim <- collapse_limits(tabs)
save_table(tabs$k3, "collapse_convergence")
save_table(tabs$k5, "collapse_convergence_k5")
save_table(lim, "collapse_limits")
for (i in seq_len(nrow(lim))) {
  check(TEST, sprintf("%s: %s (%s)", lim$sequence[i], lim$quantity[i], lim$expected[i]), lim$pass[i],
        sprintf("extrapolated %.4f, limit %.4f", lim$extrapolated_limit[i], lim$limit[i]))
}
