# Provenance

`kaggle_as_run/` holds byte-identical copies of the scripts that were executed as Kaggle jobs, one folder per job. The jobs of one experiment differ only in which runs they execute (their `RUNS` list or final loop). The scripts in `experiments/` are these sources with the run lists merged and a command-line interface added; the build script asserted that their numerical code is unchanged.

`make_e2.py` generated the three E2 job scripts from the E1 script; `fig_e2_original.py` drew the first version of the E2 figure. Some headers refer to working files of the project (for example `world/prereg_*.md`); the pre-registrations themselves are in `prereg/`.

| as-run script | its output |
|---|---|
| `e1_job_a_P1_P2/wfr_paper.py` | `data/logs/e1/a` |
| `e1_job_b_P3_P4/wfr_paper.py` | `data/logs/e1/b` |
| `e1_job_c_P5/wfr_paper.py` | `data/logs/e1/c` |
| `e2_job_a_Q1_Q2/wfr_paper.py` | `data/logs/e2/a` |
| `e2_job_b_Q3_Q4/wfr_paper.py` | `data/logs/e2/b` |
| `e2_job_c_Q5_Q6/wfr_paper.py` | `data/logs/e2/c` |
| `wander_job_A_seeds_0_1/wfr_sym.py` | `data/logs/wander/wfr-symmetric-wander` |
| `wander_job_B_seeds_4_5/wfr_sym_b.py` | `data/logs/wander/wfr-symmetric-wander-b` |
| `wander_run2_seed_1/run2.py` | `data/logs/wander/wfr-sym-run2.log` |
| `wander_run3_seed_2/run3.py` | `data/logs/wander/r3` |
| `wander_run4_seed_3/run4.py` | `data/logs/wander/wfr-sym-run4.log` |
| `dense_census/dense_census.py` | `data/logs/dense-teacher-census.log` |
| `checks_part1/checks.py` | `data/logs/circle-relu-proof-checks.log` |
| `checks_part2/checks2.py` | `data/logs/circle-relu-proof-checks-2.log` |
| `highd_exploratory/wfr_highd.py` | `data/logs/highd` |


## Privacy redaction (2026-12-22)

The Kaggle account names in `kaggle_as_run/make_e2.py` (line 30, the list of kernel ids from which outputs were
downloaded) were replaced by the placeholders `kaggle-account-1`, `kaggle-account-2` and `kaggle-account-3`. This is
the only change; that file is otherwise byte-identical to the one that was run, and every other file in
`kaggle_as_run/` is unchanged. The same placeholders replace the account names in `results/`, `prereg/` and
`tests/reproduce_check_kaggle.log`.
