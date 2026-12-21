# Results: high-d stationary-state experiment (pre-registered: prereg_highd_stationary.md, SHA 837375b7...)
Run: Kaggle kaggle-account-1/wfr-relu-highd, completed 2026-10-14. Log: F:\research\meanfield\out_highd\wfr-relu-highd.log
## Pre-registered outcome
- Plateau checkpoints (D/E < 1e-3 and E > 1e-3 E(0)): NONE in any of the 6 runs.
- D/E fell below 1e-3 only at the last checkpoint (t ~ 2371), where E/E(0) ~ 1e-6 to 1e-5, i.e. converged and therefore excluded.
- By decision rule (C): INCONCLUSIVE. The runs never stalled, so the question "are stall states atomic?" was not tested.
## Descriptive (secondary, as pre-registered)
| run (d, J, seed) | E(0) | E(final)/E(0) | loss increases | final big clusters | final cluster rms (rad) |
|---|---|---|---|---|---|
| (2,3,0) | 0.222 | 7.6e-7 | 0 | 3 | 0.008-0.020 |
| (2,3,1) | 0.223 | 1.2e-6 | 0 | 3 | 0.009-0.011 |
| (2,6,2) | 0.059 | 7.5e-6 | 0 | 6 | 0.009-0.018 |
| (2,6,3) | 0.042 | 1.1e-5 | 0 | 6 | 0.008-0.019 |
| (3,4,4) | 0.405 | 1.3e-6 | 0 | 4 | 0.009-0.013 |
| (3,8,5) | 0.108 | 1.1e-5 | 0 | 8 | 0.009-0.016 |
- Every run converged, with mass collapsing into exactly J tight clusters (J = number of teacher neurons) holding >= 98.8% of mass. The clusters are still shrinking.
- Teacher-site potentials were negative throughout (consistent with identity (I2)).
- The transient "spread" fractions (t ~ 10-100) are mass still forming clusters while D/E ~ 0.02-0.1, not stalls.
## Post-hoc observation (NOT pre-registered; label as such)
- Universal rate. In all 6 runs, t * D/E is about 2.0 at t = 1000 and t = 2371 (e.g. (2,3,0): 2.06 and 2.08).
- Since d log E/dt = -D/E, this means E ~ C t^{-2}.
- This matches the heuristic prediction of effective_crowding_d1.md Section 3(c) (mean field ~ t^{-2}, slower than the finite-width t^{-3} of Xu-Du), here in d = 2, 3.
- Candidate theorem: E(mu_t) ~ C t^{-2} for sparse teachers in the WFR model, i.e. a sharp universal rate. Untested beyond these runs.
## Implications
- No evidence for non-atomic stall states. No evidence against either: with small initial mass and generic sparse teachers, the flow did not visit saddles.
- The math route (prove the stationary set is countable for generic targets) remains open and is not contradicted.
