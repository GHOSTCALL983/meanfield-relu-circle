# Results E1 (prereg_plateau_energies.md, SHA 05b7fbfb...; run 2026-10-14/15)
Kernels: kaggle-account-1/wfr-paper-e1a (P1, P2), kaggle-account-2/wfr-paper-e1b (P3, P4), kaggle-account-3/wfr-paper-e1c (P5). Logs and json: F:\research\meanfield\out_e1\.

| run | teacher | E(T_END)/E(0) | final local exponent t D/E | nonmono | plateaus (pre-registered definition) |
|---|---|---|---|---|---|
| P1 | J1 | 1.9e-8 | 2.04 | 0 | none (min p = 1.31) |
| P2 | J3 generic | 4.2e-8 | 1.62 | 0 | none (min p = 0.60) |
| P3 | sym4 | 1.1e-6 | 1.71 | 0 | none (min p = 0.18 at one checkpoint only) |
| P4 | uniform | 1.3e-8 | 2.37 | 0 | none (min p = 0.51) |
| P5 | dense seed 11 | 3.3e-8 | 2.36 | 0 | none (min p = 0.33) |

## Verdicts
- H2 (convergence, E(T_END)/E(0) < 1e-5): PASS, 5/5.
- H3 (monotone): PASS, 5/5.
- H1 (plateaus at classified energies): UNTESTED. No run produced a plateau meeting the pre-registered definition. The analysis script prints H1 = True vacuously; that is NOT evidence.

## Post-hoc observations (not pre-registered)
- With random 3-bump starts, the flow passes saddle neighbourhoods quickly.
- The slowest phases:
  - P4 (uniform): E = 3.7e-4 at t = 17.8, within about 4% of E(O_3) = 3.56e-4, with three clusters.
  - P5 (dense): E = 4.0e-4 at t = 15, between the census n = 3 energies 3.9e-4 and 3.1e-4.
- These are suggestive only.
- Follow-up: E2 (prereg_plateau_E2.md) starts near specific saddles to test H1 directly.
- Late-time local exponents are 1.6-2.4 at T = 5000, consistent with the t^{-2}-ish decay seen before. No rate claim is made.
