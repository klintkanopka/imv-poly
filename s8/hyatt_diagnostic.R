# hyatt_diagnostic.R -- S8 Stage 1 diagnostic: refit the GPCM to hyatt_2023_aggression_aeq, whose fit stopped at the
# 2,000-cycle limit (aligned r with the GRM 0.53), with a 20,000-cycle limit, and
# report whether it converges and the correlations with the GRM EAPs. Diagnostic
# only: the main result keeps the 2,000-cycle fit, as Section 2.3 states.
# Usage: Rscript s8/hyatt_diagnostic.R    Output: report_v3/tables/s8_hyatt_diagnostic.csv
S6_ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(S6_ROOT, "s6", "common.R"))
source(file.path(S6_ROOT, "R", "multi_item.R"))
source(file.path(S6_ROOT, "s8", "common.R"))
table <- "hyatt_2023_aggression_aeq"
st <- readRDS(file.path(P4_DATA, paste0(table, ".rds")))
sr <- apply_sparse_rule(st$X, st$items$K, S6_THRESHOLD)   # as s8/irw_tables.R
X <- sr$X
if (all(colnames(X) %in% seq_len(ncol(X)))) colnames(X) <- paste0("item_", colnames(X))
X <- as.data.frame(X)
main <- readRDS(file.path(S6_ROOT, "report_v3", "data", "tasks_s8", paste0(table, ".rds")))
f <- fit_mirt(X, "gpcm", 20000)
sc <- s8_score(f$model)
grm <- main$eap$eap_grm
al <- sign(stats::cor(sc[, 1], grm)) * sc[, 1]
out <- data.frame(table = table, ncycles = c(2000, 20000),
                  converged = c(main$fits$converged[2], f$converged), iterations = c(main$fits$iterations[2], f$iterations),
                  logLik_gpcm = c(main$fits$logLik[2], f$logLik), logLik_grm = main$fits$logLik[1],
                  pearson_aligned = c(abs(stats::cor(main$eap$eap_gpcm, grm)), stats::cor(al, grm)),
                  spearman_aligned = c(abs(stats::cor(main$eap$eap_gpcm, grm, method = "spearman")), stats::cor(al, grm, method = "spearman")),
                  seconds = c(main$fits$seconds[2], f$seconds))
utils::write.csv(out, file.path(S6_ROOT, "report_v3", "tables", "s8_hyatt_diagnostic.csv"), row.names = FALSE)
print(out, digits = 6, row.names = FALSE)
