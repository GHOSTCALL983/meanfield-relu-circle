# Code and data for "Stationary States and Global Convergence of Mean-Field Training for Even ReLU Networks on the Circle"

This package contains everything needed to check the computational parts of the paper: the simulation code, the
raw logs of every run reported, the pre-registration files with their hashes, the written results, the scripts
that draw every figure, and a test that reruns the simulations and compares them with the logs. The theorems do
not depend on any of this code; their proofs are in the paper.

## Layout

| folder | contents |
|---|---|
| `experiments/` | the simulations: `wfr_e1.py` (Experiment E1), `wfr_e2.py` (E2), `wfr_wander.py` (wandering test), `dense_census.py` (stationary states of dense teachers), `wfr_highd.py` (exploratory run on S^2 and S^3) |
| `checks/` | `checks.py`, `checks2.py`: symbolic and numerical checks of the explicit formulas, and the search for stationary states of sparse teachers (Appendix B) |
| `analysis/` | `analyze_plateaus.py` (pre-registered plateau rule for E1 and E2), `verify_wander.py` (verdicts of the wandering test) |
| `figures/` | `fig_stationary.py` (Figure 2) and `make_figs.py` (all other figures) |
| `tests/` | `reproduce_check.py`: reruns every simulation to t = 3 and the formula checks, and compares them with the logs |
| `data/logs/` | raw outputs of every run (see "Data format") |
| `prereg/` | the five pre-registration files and `SHA256SUMS.txt` |
| `results/` | the written results of each pre-registered experiment, including untested and failed predictions and dated corrections |
| `provenance/` | byte-identical copies of the scripts as they were executed, one folder per Kaggle job, and `PROVENANCE.md` |

## Where each result of the paper comes from

| paper | script | raw output |
|---|---|---|
| Table 3, Figures 4-5 (E2) | `experiments/wfr_e2.py`, `analysis/analyze_plateaus.py` | `data/logs/e2/` |
| Figure 6 (E1) | `experiments/wfr_e1.py`, `analysis/analyze_plateaus.py` | `data/logs/e1/` |
| Figure 7 (wandering test) | `experiments/wfr_wander.py`, `analysis/verify_wander.py` | `data/logs/wander/` |
| Table 4 (computer checks) | `checks/checks.py` (Part A), `checks/checks2.py` | `data/logs/circle-relu-proof-checks*.log` |
| Table 5 (sparse teachers) | `checks/checks.py` (Part B) | `data/logs/circle-relu-proof-checks.log` |
| Figure 8, dense teachers | `experiments/dense_census.py` | `data/logs/dense-teacher-census.log` |
| Appendix C, run on S^2, S^3 | `experiments/wfr_highd.py` | `data/logs/highd/` |
| Figures 1, 2, 4-8 (Figure 3 is drawn in LaTeX) | `figures/fig_stationary.py`, `figures/make_figs.py` | reads `data/logs/` |

Figure and table numbers refer to the compiled paper.

## Installing and running

```
pip install -r requirements.txt
python experiments/wfr_e2.py --runs Q1 --t-end 3     # quick smoke test (seconds on a GPU)
python experiments/wfr_e2.py                         # all of E2 as in the paper (t = 1000)
python experiments/wfr_e1.py                         # all of E1 (t = 5000)
python experiments/wfr_wander.py                     # wandering test (t = 10^4)
python experiments/dense_census.py                   # about 30 minutes on 4 CPU cores
python checks/checks2.py                             # about a minute
python checks/checks.py                              # about 2 hours (Part B is time-capped)
python analysis/analyze_plateaus.py data/logs/e1/*/*.log data/logs/e2/*/*.log
python analysis/verify_wander.py
python figures/make_figs.py && python figures/fig_stationary.py
python tests/reproduce_check.py                      # needs a CUDA GPU
```

All simulations use float64. The paper's runs were executed on Kaggle (GPU for the simulations, CPU for the
checks and searches); the full E1, E2 and wandering runs take a few GPU hours in total.

## Verification

`tests/reproduce_check.py` reruns all 17 simulation runs of E1, E2 and the wandering test from the scripts in
`experiments/` up to t = 3, compares the energy at every logged checkpoint with the raw logs (relative tolerance
1e-9), and reruns `checks/checks2.py` and compares all of its outputs with its log. It was run on a Kaggle GPU on
2026-10-17; the result is in `tests/reproduce_check_kaggle.log`.

## Model and discretization

The simulations integrate the WFR flow of Section 3 with alpha = 4 (the ReLU case): positions follow
k <- k - dt * Psi'(k) and masses m <- m * exp(-4 dt Psi(k)), with 3000 particles, dt = 0.02 and 4096 input grid points.
Dense teachers, including the uniform one, are represented by 2048 weighted atoms. A plateau is a maximal run of at
least 3 consecutive log-spaced checkpoints t = 10^(j/16) with t >= 2 and local exponent p = t D / E < 0.2.

## Data format

- `data/logs/**/*.log`: Kaggle logs, a JSON list of `{"stream_name", "time", "data"}` records; the `data` fields
  concatenated give the program output, one JSON object per line.
- `data/logs/e1/*/P*.json`, `data/logs/e2/*/Q*.json`: one file per run with keys `run`, `teacher`, `seed`,
  `E_zero` (energy of the zero network), `series` (one record per checkpoint: `t`, `E`, `E_rel` = E / E(t=0),
  `p` = t D / E, `mass`, `nonmono` (count of energy increases), `peaks` and `peak_mass` (the at most eight heaviest
  peaks of a 0.5 degree histogram of the mass, as fractions of the total)), and the final particles `final_k`, `final_m`.

## Things to know

- Random starts use PyTorch's CUDA random generator, so bit-exact reproduction of the logged runs needs a GPU.
  Different GPU models can differ in the last digits of float64 reductions.
- The searches for stationary states (`dense_census.py`, Part B of `checks.py`) are capped in wall-clock time, so the
  number of starts completed, and possibly the states found, depend on the machine.
- The plateau analysis originally run took the upper middle value for windows of even length;
  `analysis/analyze_plateaus.py` uses the true median, as the pre-registration specifies and as the paper reports.
  The two differ only for Q1 and Q4 (Appendix C of the paper).
- The dense-census verdict line originally printed `false` for the uniform control because `0.0` was treated as
  missing; `experiments/dense_census.py` fixes this. The raw value satisfies the prediction (Appendix C).
- The pre-registration hashes were computed before each run but were not deposited with a third party, so their
  timing is self-reported.
- Kaggle account names were replaced by placeholders for privacy (2026-12-22). Because of this, two
  pre-registration files no longer match their original hashes; see `prereg/README_redaction.md`. `SHA256SUMS.txt` in this folder lists the hash of every file in the package.
- The files in `results/` are the working records written at the time, with later corrections appended and dated.
  They refer to some internal working files of the project that are not included.

## Licence and citation

The code is released under the MIT licence (see `LICENSE`). Please cite the paper if you use the code or data.
