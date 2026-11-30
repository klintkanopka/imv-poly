# imv-poly

Replication code and results for "How much better is 'better'? The InterModel Vigorish for polytomous item response models".

The repository contains the code of every study in the paper, the collected results those studies produced, and the scripts that turn the results into the paper's figures, tables and in-text numbers.

There are two ways to replicate:

1. **From the stored results** (one computer). Rebuild every figure, table and number in the paper from the collected results in `report_v3/`. No model is refit. The rebuilt outputs are identical to those in the paper.
2. **From scratch.** Rerun the simulations and the analysis of the Item Response Warehouse (IRW). Several studies need a Slurm cluster (`hpc/README.md`).

## Layout

| Path | Contents |
|---|---|
| `R/` | Shared functions: IMV computations (`imv_core.R`, `imv_poly.R`), the cross-validated IMV (`cv_imv.R`), simulators, mirt fitting, the sparse-category rule (`sparse_merge.R`), and the loader that checks the `imv` package version (`imv_pkg.R`) |
| `s1/` | Study S1: single-item properties (collapse, relabeling, prevalence, merging, sample size, scans; Section 3) |
| `s23/` | Studies S2 and S3: multi-item simulations (benchmarks and model selection; planted departures; Section 4) |
| `s4/` | Study S4: the 1,568 IRW tables (Section 5), and the Index 5 null re-simulation |
| `s5/` | Study S5: analysis of S4 (Section 5 and appendices) |
| `s6/` | Study S6: plug-in against marginal predictions (appendix) |
| `s8/` | Study S8: ability estimates under the GRM and GPCM (appendix) |
| `e6/` | Study E6: parameter shift and estimation cost, the scale for IMV magnitudes (appendix) |
| `gates/` | Checks of our code against the `imv` package (G1, G1b, G2), the identities (G3), and clipping sensitivity (G4) |
| `figures/` | Scripts that build the figures, the tables and the in-text numbers (`values_v3*.R`) |
| `hpc/` | Slurm scripts for the cluster studies; see `hpc/README.md` |
| `phase3/design.R`, `phase4/`, `phase5/` | Design, preprocessing and task lists of earlier runs that the final studies reuse unchanged (cells and seeds, IRW preprocessing and table seeds, `phase4/manifest.csv`, `phase5/tasks_null.csv`) |
| `tests/helpers.R` | Helpers sourced by S1 |
| `report_v3/tables/` | Collected result tables of every study (CSV) |
| `report_v3/data/` | The collected results the figure and values scripts read (replicate-level files are not included; see below) |
| `report_v3/inputs/` | Fixed inputs carried over from earlier runs (matched GPCM items, planted targets, Index 5 null sample, warehouse funnel, information curves) |
| `report_v3/gates/`, `report_v3/clip_1e-6/` | Gate results |
| `report_v3/index5_null/` | Per-table results of the Index 5 null re-simulation |
| `report/` | Six result files from the run before the final rerun, which the analysis compares against and the paper cites |
| `renv.lock` | Package versions used on the cluster |

## Software

- R 4.5 (the cluster runs used 4.5.1, local runs 4.5.2).
- `imv` 0.4.0 at commit `ff9cb6779f74314fda54d385c085eabfa2ff36a5`. `R/imv_pkg.R` stops if any other version is installed.
  ```r
  remotes::install_github("ben-domingue/imv@ff9cb6779f74314fda54d385c085eabfa2ff36a5")
  ```
- `mirt` 1.47, pinned:
  ```r
  remotes::install_version("mirt", version = "1.47")
  ```
- For figures: `ggplot2` 4.0.3, `patchwork` 1.3.2, `see` 0.12.0.
- To fetch the IRW tables (from scratch only): `irw` 1.4.0 and `redivis` 0.12.4, with a Redivis account.

`renv.lock` lists the full set of packages used on the cluster (72). Scripts that load `imv` also look for a project library in `env/Rlib-local/` if one exists.

## 1. Rebuild the paper's outputs from the stored results

Run from the repository root:

```bash
git clone https://github.com/klintkanopka/imv-poly.git
cd imv-poly
Rscript figures/make_v3.R all     # every figure (PDF and PNG) and table (LaTeX) into manuscript/fig/ and manuscript/tab/
Rscript figures/values_v3.R       # manuscript/values_v3.tex and values_v3.md: 586 in-text numbers
Rscript s6/values.R               # manuscript/values_s6.tex and values_s6.md: 119 numbers of study S6
```

Each `.md` companion lists every macro with its value, the unrounded value, the source file and column, and how it is computed. Numbers that the text uses as bounds ("at most", "exceeds") are rounded in the safe direction, and the `.md` says so.

The outputs go to `manuscript/`, which the scripts create and git ignores. `values_v3.tex` and `values_s6.tex` define one LaTeX macro per number cited in the text.

`figures/make_v3.R` also builds single sets: `section3`, `section45`, `section6`, `appendixD`, `s6`, `e6`, `s8` and `appendix`. The header of each script under `figures/` names its inputs.

## 2. Replicate from scratch

Every task has a fixed seed, set from its study, cell and replication (or, for IRW tables, from the table name). Steps 2 to 7 write to `report_v3/data/` and `report_v3/tables/`; step 8 then rebuilds the outputs as in section 1. Studies marked **cluster** are run with the scripts in `hpc/` (see `hpc/README.md`); the others run locally.

### Data

The empirical studies use tables of the Item Response Warehouse, fetched from Redivis and preprocessed locally into `data/irw/` (not included in this repository):

```bash
Rscript phase4/stage.R --workers 4
```

`phase4/manifest.csv` lists the 1,568 tables analyzed. `report_v3/inputs/phase4_funnel.csv` records why every other table in the warehouse was excluded.

### Steps

1. **Gates** (local, after staging the data). Run each of `gates/g1_cv_imv.R`, `gates/g2_engine.R <path to the imv source at ff9cb67>` and `gates/g3_identities.R` with `Rscript`. G1 checks that `R/cv_imv.R` returns the values of `imv()` on IRW tables; G1b repeats it on tables with merged categories and runs after `s4/d4_counts.R` (step 4); G4 runs in step 2.
2. **S1** (local).
   ```bash
   Rscript s1/run_s1.R
   IMV_SIGMA=1e-6 IMV_REPORT_DIR=report_v3/clip_1e-6 Rscript s1/run_s1.R && Rscript gates/g4_clip.R
   Rscript s1/worked_example_k3.R
   Rscript s1/onecoin.R
   ```
3. **S2 and S3** (cluster): `hpc/s23_submit.sh S2 200` and `hpc/s23_submit.sh S3 200`. Copy back `report_v3/data/`, then run locally:
   ```bash
   Rscript s23/analyze.R
   Rscript s23/mechanism.R
   Rscript s23/stage3_checks.R
   Rscript s23/text_tables.R
   Rscript s23/fig5_clusters.R
   Rscript s23/ordering_table.R
   ```
4. **S4** (cluster): `hpc/s4_submit.sh`, then resubmit tables that timed out until `hpc/s4_status.sh` shows all 1,568. Copy back `report_v3/data/s4_*`. Then, locally:
   ```bash
   Rscript s4/d4_counts.R
   Rscript gates/g1b_merged_mixed.R
   Rscript s4/null_resim.R --cores 7
   Rscript s5/analyze.R
   Rscript s23/estimation_counts.R
   ```
5. **S6** (cluster): `hpc/s6_submit.sh gates`; when every gate passes, `hpc/s6_submit.sh A`, `B` and `C`. The collect jobs write `report_v3/tables/s6_*.csv`. `hpc/s6_wrapup_submit.sh check` compares every Part A replication with the stored S2 results.
6. **S8.** Stage 1, on the IRW tables of S6 Part C (local):
   ```bash
   Rscript s8/irw_tables.R --cores 8
   Rscript s8/collect_irw.R
   ```
   Stage 2b, all 96 cells of S2 (cluster): `hpc/s8b_submit.sh --all`. Then, locally:
   ```bash
   Rscript s8/agreement_crossed.R
   Rscript s8/advantage_identity.R
   ```
7. **E6** (local). Part B has 140 elements (20 items × 7 sample sizes); each writes one file and is skipped when that file exists.
   ```bash
   Rscript e6/part_a.R
   for e in $(seq 0 139); do Rscript e6/part_b.R --element "$e"; done
   Rscript e6/collect_b.R
   Rscript e6/part_c.R
   ```
8. **Outputs:** as in section 1.

### Fixed inputs

These files come from earlier runs and are read as given. None depends on the weighting or evaluation choices of the final studies.

| File | Read by | Content |
|---|---|---|
| `report_v3/inputs/e0_matches.rds` | `s1/common.R` | GPCM items matched to GRM items on category frequencies and information |
| `report_v3/inputs/partB_targets.rds` | `phase3/design.R` (S3) | the planted target items |
| `report_v3/inputs/e0_info_curves.rds` | `figures/fig_S0_information.R` | information curves |
| `report_v3/inputs/phase4_funnel.csv` | `s5/analyze.R` | the warehouse funnel |
| `report_v3/inputs/null_sample.csv`, `null_sims.csv` | `s4/null_resim.R` | the Index 5 null sample and its earlier simulations |
| `phase4/manifest.csv` | S4, S6, gates | the IRW tables analyzed, with their Slurm tiers |
| `phase5/tasks_null.csv` | `s4/null_resim.R`, `s4/d4_counts.R` | tables of the Index 5 null sample |
| `report/data/partA_replication_summary.rds`, `partB_items.rds`, `partB0_boot_grm.rds`, `report/tables/p3b_detection.csv` | `s23/analyze.R`, `s23/stage3_checks.R` | results before the final rerun; the paper reports some changes against them |
| `report/data/phase5/index5_null_items.csv` | `s4/null_resim.R` | Index 5 null values before the re-simulation |
| `report/tables/identities_old_vs_new.csv` | `gates/g2_engine.R` | identity values of the original engine |
| `report_v3/tables/stage3/` | `figures/values_v3_closeout.R` | the Index 5 null tables before the re-simulation |

### Not included

Replicate-level results (per-task files, and the collected S2, S3, S4, S6 and S8 replicate files) are not in this repository. Steps 3 to 7 regenerate them. The staged IRW tables (`data/irw/`) are regenerated by `phase4/stage.R`.
