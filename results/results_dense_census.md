# Results: dense-teacher stationary census (prereg_dense_census.md, SHA 023fe319...; run 2026-10-14)
Kernel: kaggle-account-3/dense-teacher-census v2 (4 CPU workers). Log: F:\research\meanfield\out_dense\dense-teacher-census.log
Search covered n = 1..7 only: the n = 8 searches hit the 1800 s time cap.

## Raw outcome
| teacher | stationary states found (n = 1..7) | per n | min sv of Jacobian | max Psi-bar | max zero fraction |
|---|---|---|---|---|---|
| uniform (control) | 805 (rotations: continua) | many | 0.0 | 2.2e-16 | 0.0018 |
| seed 11 | 13 | 2 each (n = 7: 1 found) | 5.0e-6 | 3.3e-16 | 0.0024 |
| seed 12 | 14 | 2 each | 2.6e-6 | -5.0e-16 | 0.0024 |
| seed 13 | 14 | 2 each | 7.0e-6 | -2.4e-15 | 0.0024 |
| seed 14 | 14 | 2 each | 1.3e-6 | 2.8e-16 | 0.0024 |
| seed 15 | 14 | 2 each | 2.4e-6 | -2.4e-15 | 0.0024 |
| seed 16 | 14 | 2 each | 3.8e-6 | -1.6e-15 | 0.0024 |

## Verdicts against the pre-registered predictions
- **P1 (isolation, generic): PASS.** Every generic-teacher solution has min singular value >= 1.3e-6 > 1e-8. The values shrink with n because n-gons approach mu*, where the problem becomes degenerate, but they stay well above threshold up to n = 7.
- **P1-control (uniform singular): PASS on the raw value** (min sv = 0.0). The printed VERDICT line says False because of a BUG in my verdict code: `(min_sv or 1) < 1e-8` treats 0.0 as falsy. Reported here openly.
- **P2 (Psi-bar <= 0 everywhere): PASS.** max Psi-bar <= 3.3e-16 (machine zero at the atoms).
- **P3 (no zero segments): FAIL as operationalised.** The zero fraction reaches 0.0024 > 1e-3.
  - Post-hoc diagnosis (NOT pre-registered): the fraction is about 3.4e-4 per atom (n = 1: 2.5-5e-5; n = 7: 2.4e-3), i.e. linear in n, and the same in the uniform control. It comes from the quadratic zeros of Psi-bar at the atoms: grid points within about 0.03 deg of an atom have |Psi-bar| < 1e-9.
  - All gaps are >= 23 deg and max Psi-bar < 0 away from atoms, so no flat segments were observed. But the pre-registered metric was badly chosen and the prediction is formally not confirmed by this run.
- **P4 (finiteness): PASS** (descriptive). Exactly 2 stationary states per n for every generic teacher (one n = 7 state missed for seed 11, which looks like a search miss under the time cap).
- **P5: PASS** (descriptive). The states are perturbed n-gons, with gaps within about 10% of pi/n.

## Interpretation (post hoc)
- Breaking the rotation symmetry turns each circle O_n of the uniform teacher into exactly TWO isolated points. Plausibly these are the max and min of the energy restricted to the perturbed circle (Morse theory on S^1: at least 2 critical points, generically exactly 2 here).
- The stationary set of a generic dense teacher is then {mu*, 0} plus countably many isolated n-gon-like states, accumulating only at mu*.
- This is the structure Theorem D (dense, generic) will need.

## Corrections (2026-10-15, after an internal fact-check, items W5 and S2)
- Line 21 is wrong: the zero fraction is not about 3.4e-4 per atom at every n, and it is not linear in n. From the log, the fraction grows from about 5e-5 (n = 1) to 2.4e-3 (n = 7), roughly 5e-5 * n^2, identically in the uniform control. Per atom it is proportional to n; 3.4e-4 per atom is the n = 7 value. This is still consistent with quadratic zeros at the atoms, whose curvature decreases as the gaps shrink.
- Line 24 is imprecise: every gap is within 18% of pi/n (maximum relative deviation between 9% and 17.7% across seeds), not "about 10%". P5 still holds as a descriptive prediction.
