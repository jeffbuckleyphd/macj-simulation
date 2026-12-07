# Multidimensional Adaptive Comparative Judgement (mACJ) Simulation

Production simulation, uncertainty analysis, and figure/table pipeline evaluating seven pairwise-comparison pairing policies across discrete judging camps (2D/3D), continuous trade-off spectra (2D/3D), and two 1D null models (`null_pooled` and `null_slopes`).

## Study Design (Frozen Production Grid)

- **Calibration set:** 199 independent `null_slopes` panels per `(N, K, budget)` cell (exact finite-sample $p \le .05$ threshold at $10/200 = .0500$).
- **Evaluation set:** 100 panels per cell (with retrospective 5-fold within-judge CV on the first 25 panels per cell).
- **Conditions:** `(N, K)` designs `(40, 20)`, `(40, 40)`, `(80, 40)` in 2D and 1D nulls (`10N, 15N, 20N, 30N, 40N`; overlap $r \in \{0.0, 0.4, 0.7\}$); `(40, 20)` and `(80, 40)` in 3D (`10N, 20N, 30N, 40N`; overlap $r \in \{0.0, 0.4\}$).
- **Scale:** 18,185 latent panels $\times$ 7 paired policies = **127,295 ACJ sessions** (26,600 with CV).
- **Load-balanced sharding:** Panels are distributed across shards using stratified snake ordering by `(N, 3D, budget, CV, K)` so every shard carries 9–10 heavy `(N=80, 40N)` panels and 20–23 3D panels.

## Files

- `macj_simulation.R` — Main simulation engine, atomic within-shard chunk checkpointing, strict key/version/numerical verification, exact finite-sample calibration, summaries, and paired contrasts.
- `macj_uncertainty_checks.R` — Base-R joint calibration + evaluation panel bootstrap (2,000 draws) producing `uncertainty_checks/rates.csv`, `paired.csv`, `ranking_and_recovery.csv`, and `observed_budgets.csv`.
- `make_macj_figures.R` — Generates all five output folders inside `macj_sim_results/`:
  - `figures_accessible/` — Plain-English figures (`A1`–`A4`) for non-specialist audiences.
  - `figures_manuscript/` — Technical journal figures (`Fig 1`–`Fig 9`, PDF + PNG).
  - `figures_slides/` — 16:9 widescreen PNGs for conference talks.
  - `figures_erc/` — Compact ERC B1/B2 hero figures (PDF + PNG).
  - `tables/` — APA-styled CSV, HTML, and Word (`.docx`) tables (`Table 1`, `Table 2`).
- `.github/workflows/run_macj_sim.yml` — GitHub Actions workflow (`pilot_2_shards` and `full_150_shards`).

## Running the Simulation

### Option A: GitHub Actions (Public Repository)
*Note: Confirm that running this simulation inside your OpenACJ/project repository complies with GitHub's hosted Actions permitted-use terms. If running as a standalone research compute workload, see Option B below.*

1. Push all files to a public repository keeping `.github/workflows/run_macj_sim.yml` in place.
2. Open **Actions → mACJ Production Simulation → Run workflow** and run **`pilot_2_shards`** (`n_shards = 150`) first to time Shards 1 and 150 on GitHub's 4-core Linux runners (expected ~1.7 hours per shard, comfortably under the 6-hour limit).
3. Once pilot timings look good, run **`full_150_shards`**. GitHub executes 20 shards concurrently, preserves the verified merged `.rds`/`.csv` files first (`macj-VERIFIED-DATA-ONLY`), then runs the 2,000-draw bootstrap checks and figure/table builder, posting **`macj-PRODUCTION-FINAL-RESULTS`**.

### Option B: Institutional HPC (ICHEC MeluXina / NAISS Tetralith)
The exact same command-line interface runs directly inside a Slurm job array without modifying a single line of R:

```bash
# Inside a Slurm array job (e.g. #SBATCH --array=1-150, --cpus-per-task=4):
Rscript macj_simulation.R --shard=${SLURM_ARRAY_TASK_ID} --n-shards=150 --cores=4

# After all 150 array tasks finish:
Rscript macj_simulation.R --merge-only --n-shards=150
Rscript macj_uncertainty_checks.R
Rscript make_macj_figures.R
```

## Regenerating Figures Locally
Unzip `macj_PRODUCTION_FINAL_RESULTS.zip` into `macj_sim_results/` alongside `make_macj_figures.R` and `macj_uncertainty_checks.R`, adjust any wording or dimensions, and source `make_macj_figures.R` in RStudio (~10 seconds).
