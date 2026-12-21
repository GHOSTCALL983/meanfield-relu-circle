# Results: symmetric-teacher wandering test (partial, 2026-10-14)
Pre-registration: prereg_symmetric_wander.md (SHA 0da0a988...). Criteria, unchanged:
- Wandering means ALL of: (i) E/E0 > 1e-3 throughout [1e3, 1e4]; (ii) t*D/E < 0.1 at 1e4; (iii) monotone peak drift > 10 deg.
- Converged means E/E0 < 1e-5.
Note: the log grid is 10^(k/8), so the last logged time is t = 7498.94 (< T_END = 1e4). The verdicts use the last logged point in place of t = 1e4.

| run | teacher / init / seed | E_rel at t=1000 | E_rel at t=7499 | t*D/E at 7499 | nonmono | late peaks | verdict |
|---|---|---|---|---|---|---|---|
| 2 | uniform / randbumps / 1 | 1.36e-6 | 8.9e-9 | 2.19 | 0 | frozen from t~1300 | CONVERGED (E_rel < 1e-5 by t~420) |
| 3 | uniform / flat / 2 | ~1e-7 already at t=5.6 | 6.5e-13 | - | 0 | none | CONVERGED (sanity check) |
| 4 | sym4 / twobump / 3 | 8.3e-5 | 1.41e-6 | 2.81 | 0 | locked at 0, 45, 90, 135 deg | CONVERGED (E_rel < 1e-5 by t~3000) |
| 1 | uniform / twobump / 0 | 2.11e-6 | 4.08e-8 | 1.11 | 0 | frozen from t~1300 (29.75..122.25 deg) | CONVERGED (E_rel < 1e-5 by t~560) |
| 5 | sym4 / randbumps / 4 | 3.24e-5 | 5.75e-7 | 1.87 | 0 | locked at 0.25, 45.25, 90.25, 135.25 deg, masses 0.232-0.235 (teacher 0.25 each) | CONVERGED (E_rel < 1e-5 by t~2000) |
| 6 | generic4 / randbumps / 5 (control) | 1.83e-5 | 1.21e-6 at t=4217 (log pasted mid-run) | 1.81 at 4217 | 0 | 4 heavy clumps at 12.25, 38.75, 57.25, 58.75 deg, masses still growing | CONVERGED (E_rel < 1e-5 by t~1500) |

No run so far shows any of the three wandering criteria. ALL 5 symmetric runs (1-5) and the control (6) converged. VERDICT: no wandering found. The pre-registered prediction 'symmetric targets do not produce wandering in d=1' survives.
- Source of verdicts: runs 2, 4 from downloaded kernel logs; runs 1, 5, 6 from logs the user pasted from the Kaggle pages (2026-10-14). Run 1 numbers in the user's paste match my earlier reading exactly.
- Reproducibility: job A's copy of run 2 matches the separate run-2 kernel to all printed digits (E = 0.017414988934605226 at t = 1, ..., 4.2195e-10 at t = 5623). The float64 code is deterministic across accounts. The loss is monotone everywhere (nonmono = 0).

## Post-hoc observations (NOT pre-registered; label as such)
- Run 4 has a saddle plateau: E_rel stays at about 0.17 for t in [5, 20] (D/E ~ 0.01). In that window the two initial bumps sit near 30 and 123 deg, then split toward the four teacher atoms. Escape is clean.
- Run 2 has an exponential phase for t in [13, 100]: D/E is about 0.022 throughout, so E ~ e^{-0.022 t}. A power law follows from t ~ 300.
- Late-time rates: t*D/E is 2.2 (uniform teacher, dense target) and 2.8 (sym4, sparse target), trending down slowly. The t^{-2} law of rate_law_t2.md is consistent with sym4 only roughly. The exponent here is above 2, while the 1D interval obstruction allows up to 3. The 1D circle model may differ from d >= 2 (dust geometry). Do not cite this as evidence for T-up/T-low without a dedicated pre-registered run.
- Run 1 (uniform target, two-bump start) shows the same saddle plateau as run 4: E_rel stays at about 0.15-0.17 for t in [5, 20], then escapes.
- Rate slows down for the dense (uniform) target in run 1: t*D/E = 2.53 at t = 1000, 1.11 at t = 7499, i.e. the local exponent is falling. Run 2 (same target) goes 2.65 -> 2.19. For a dense target the late-time law may not be a clean power law (log factors, or an exponent < 2). This does not affect the convergence verdict. It is a caution for rate_law_t2.md, whose mechanism is for sparse targets.

## Provenance re-verification (2026-10-15)
- All six run logs were DOWNLOADED from Kaggle (supplementary/logs/wander, F:\research\meanfield\out_sym\) and the verdicts recomputed by verify_wander.py. Runs 1, 3, 5 and 6 had earlier been read from pasted text.
- All six: min E_rel over t >= 1000 is <= 1.4e-6 (criterion (i) needs > 1e-3), and nonmono = 0.
- First time with E_rel < 1e-5:

| run | t |
|---|---|
| 1 | 562 |
| 2 | 562 |
| 3 | 5.6 |
| 4 | 3162 |
| 5 | 2371 |
| 6 | 1778 |

- The run 6 log extends to t = 5623 (the job was cancelled afterwards); the earlier text said 4217 because of the mid-run paste.
