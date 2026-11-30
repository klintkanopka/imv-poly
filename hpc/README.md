# Running the simulations on a Slurm cluster

Studies S2, S3, S4, S6 and S8 ran on NYU's Torch cluster. The scripts here submit them as Slurm arrays of short elements, each followed by a collect job (`--dependency afterany`) that combines the per-task files and posts a summary through `$KANOPKALAB/bin/notify-slack`. Every task has a fixed seed and writes its own file atomically, and existing files are skipped, so rerunning a submit script runs only what is missing.

Scripts that run on the login node (`*_submit.sh`, `*_status.sh`) are bash only. R runs only inside Slurm jobs, through `hpc/rscript.sh`.

## Setup

```bash
# on the cluster, from the repository copy at $P3_BASE
cp hpc/config.sh.example hpc/config.sh      # then set TORCH_ACCOUNT, KANOPKALAB, P3_BASE
source hpc/config.sh
srun --account="$TORCH_ACCOUNT" --cpus-per-task=8 --mem=16G --time=01:00:00 --pty /bin/bash
bash hpc/setup_env.sh                        # installs the pinned packages into $R_LIBS_DIR, smoke test
exit
```

`KANOPKALAB` must point to a folder with an executable `bin/notify-slack` that takes one message argument. Any script works, for example one that appends the message to a file.

S4 needs the staged IRW tables in `data/irw/` (see the main README, "Data"). Fetch them locally with `phase4/stage.R` and copy `data/irw/` to the cluster; the jobs need no network access.

## Studies

| Study | Submit | Progress | Collected output |
|---|---|---|---|
| S2 | `hpc/s23_submit.sh S2 200` | `hpc/s23_status.sh S2 200` | `report_v3/data/partA_replication_summary.rds`, `s2_*.rds` |
| S3 | `hpc/s23_submit.sh S3 200` | `hpc/s23_status.sh S3 200` | `report_v3/data/partB_items.rds`, `partB0_boot_*.rds`, `s3_*.rds` |
| S4 | `hpc/s4_submit.sh`, then `hpc/s4_submit.sh --resubmit TIMEOUT --time-minutes 720` until complete | `hpc/s4_status.sh` (1,568 tables) | `report_v3/data/s4_*` |
| S6 | `hpc/s6_submit.sh gates`; when every gate passes, `hpc/s6_submit.sh A`, `B`, `C` | `hpc/s6_status.sh A` (or `B`, `C`) | `report_v3/tables/s6_*.csv` |
| S6 checks | `hpc/s6_wrapup_submit.sh check` | | `report_v3/tables/s6_partA_s2check*.csv` |
| S8, Stage 2b | `hpc/s8b_submit.sh --all` (needs S2's `s2_*.rds`) | `hpc/s8b_status.sh --all` | `report_v3/data/s8_truth_crossed.rds`, `report_v3/tables/s8_*crossed*.csv` |
| S8, Stage 2 | `hpc/s8_submit.sh` (needs S2's `s2_*.rds`) | `hpc/s8_status.sh` | `report_v3/data/s8_sim.rds`, `report_v3/tables/s8_ability_cells.csv` |

Every submit script accepts `--dry-run`, which prints what it would submit. Per-task files and Slurm logs go to `$SCRATCH_BASE`; only collected tables are written under `$P3_BASE/report_v3`. Copy those back to the local repository before running the analysis steps of the main README:

```bash
# local
rsync -av 'cluster:imv-poly/report_v3/data/' report_v3/data/
rsync -av 'cluster:imv-poly/report_v3/tables/' report_v3/tables/
```

## Array shapes

| Study | Tasks | Array |
|---|---|---|
| S2 | 96 cells × 200 replications | 80 elements of 8 CPUs, 2 GB per CPU, 2-hour limit (defaults in `hpc/s23_submit.sh`) |
| S3 | 16 cells × 200 replications | 10 elements of 8 CPUs |
| S4 | 1,568 IRW tables | one array per tier of `phase4/manifest.csv`, one table per element |
| S6 | Part A 24 cells × 200 replications; Part B 20 replications; Part C 108 tables | see `hpc/s6_submit.sh` |
| S8 | 96 cells × 200 replications (`--all`) | one element per cell |
