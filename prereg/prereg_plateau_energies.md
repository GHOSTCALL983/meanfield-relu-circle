# Pre-registration: training plateaus sit exactly at classified stationary energies (paper experiment E1, 2026-10-14)
Model: d = 1 circle ReLU WFR flow, alpha = 4 (eq. 1.15 of 2603.01977); same discretisation as wfr_sym.py (NX = 4096, M = 3000, DT = 0.02, float64). T_END = 5000.
Runs (init "randbumps", seeds as listed):

| run | teacher | seed |
|---|---|---|
| P1 | J1: one atom at 0.7 rad, mass 1 | 21 |
| P2 | J3: numpy default_rng(3): k = sort(U(0, pi, 3)), m = 0.5 + U(0, 1, 3) (teacher B2_J3_seed3 of results_proof_checks.md) | 22 |
| P3 | sym4 | 23 |
| P4 | uniform (2048 atoms) | 24 |
| P5 | dense seed 11 (a, b from numpy default_rng(11), rho on 2048 atoms) | 25 |

## Predicted stationary energies (E > 0), from theory and the censuses BEFORE these runs
- P1: E(0) = 0.25; E(f_A) = 0.148679 (Theorem B).
- P2: 0.00212206, 0.00219638, 0.02350312, 0.08232296, 0.57760062, plus E(0) (results_proof_checks.md).
- P3: 4.1407e-4, 4.5613e-4, 4.58e-4, 1.80852e-3, 2.21889e-3, 3.83181e-2, 3.865391e-2, plus E(0).
- P4: E(O_n) = (2/pi^2)(1 - n a_n), with a_n = (4/pi)(1 - cos(pi/n))/(pi/n + sin(pi/n)), for all n; plus E(0) = 2/pi^2.
- P5: 0.0322784, 0.0454034, 0.00211472, 0.00168499, 3.91533e-4, 3.10944e-4, 1.05202e-4, 1.09966e-4, 4.3028e-5, 4.44204e-5, 2.08505e-5, 2.11229e-5, plus E(0). The census is complete only for n <= 6, so the test is restricted to plateaus with E >= 1.5e-5.

## Plateau definition (fixed now)
- Checkpoints at t = 10^(j/16).
- Local exponent p(t) = t * D(t) / E(t).
- A plateau is a maximal run of >= 3 consecutive checkpoints with t >= 2 and p(t) < 0.2.
- Its energy is the median E over the run.

## Predictions
- H1 (classification): every plateau's energy is within 10% of some predicted stationary energy of its teacher (P5: only plateaus with E >= 1.5e-5).
- H2 (convergence): E(T_END)/E(0) < 1e-5 in all 5 runs (Theorems B, C (a.e.; P2 generic), U, D; P3 sym4 is NOT covered by a theorem and is predicted from runs 4-5).
- H3 (monotone): nonmono = 0 in all runs.

## Falsification
- Any plateau more than 10% away from every predicted energy falsifies H1 for that run.
- Report all plateaus, matched or not.
