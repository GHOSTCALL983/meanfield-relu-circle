# Pre-registration: non-convergence (wandering) search for symmetric teachers, 1D circle model (2026-10-14)
Purpose: counterexample route (highd_program.md Section 7). Symmetric teachers have continua of stationary states, so the countability theorem does not apply.
Code: F:\research\meanfield\kaggle_sym\wfr_sym.py (Kaggle kaggle-account-1/wfr-symmetric-wander).
Setup:
- Model: eq. (1.15) of 2603.01977 with d = 1, alpha = 4; features |sin(th - k)| on T = R/(pi Z); grid of 4096 points.
- Particles: M = 3000. Integration: dt = 0.02 up to T = 10^4.
- Teachers:
  - uniform: dense, rotation invariant;
  - sym4: 4 equally spaced equal atoms;
  - generic4: random, as a control.
- Inits:
  - twobump: two asymmetric bumps plus 1e-6 dust;
  - randbumps: 3 random bumps plus 1e-6 dust;
  - flat: full uniform.
- Runs: (uniform, twobump), (uniform, randbumps), (uniform, flat), (sym4, twobump), (sym4, randbumps), (generic4, randbumps).
Definitions:
- Converged: E/E(0) < 1e-5 at T = 10^4.
- WANDERING signature (counterexample candidate), all of:
  - (i) E/E(0) > 1e-3 from t = 10^3 to 10^4 (stuck above the optimum, since E* = 0 for all teachers here, all being realisable);
  - (ii) t D/E at t = 10^4 is < 0.1 (slowing, not a power-law approach to 0);
  - (iii) the main peak angles drift monotonically, with cumulative drift > 10 degrees over [10^3, 10^4].
- STALL without drift: (i) and (ii) but not (iii). This would suggest convergence to a non-optimal state, contradicting the escape argument, and must be checked for numerical artefacts (dust underflow: dust mass 1e-6/M may hit float64 limits only after enormous decay, which is unlikely here).
Decision rule:
- If any symmetric run shows WANDERING, examine it: candidate counterexample. Follow up with dt halving, larger M, and checking the dust floor.
- If all converge, record it as evidence for global convergence including symmetric teachers; the Lojasiewicz route (b) becomes primary.
Secondary: number of loss increases; whether convergence occurs in staircase plateaus.
