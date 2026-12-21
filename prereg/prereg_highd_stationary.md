# Pre-registration: are near-stationary (plateau) states atomic in d = 2, 3? (2026-10-14)
Purpose: decision-gating for highd_program.md Section 6, choosing between proving "stationary measures are atomic" and studying non-atomic continua. Exploratory (finite M, Monte-Carlo data); not a proof of anything.
Code: F:\research\meanfield\kaggle_highd\wfr_highd.py (Kaggle kaggle-account-1/wfr-relu-highd).
Setup:
- Model: WFR flow of eq. (1.15) of 2603.01977 with even features |b.x|.
- Data: N_X = 20000 uniform points on S^d (fixed sample).
- Particles: M = 4000, uniform positions, equal weights with total mass 0.2.
- Integration: Euler with dt = 0.05 up to T = 3000.
- Runs (d, J, seed): (2,3,0), (2,3,1), (2,6,2), (2,6,3), (3,4,4), (3,8,5).
- Teacher: J random directions with weights in [0.5, 1.5].
- Logged at log-spaced checkpoints: E, D, mass, mass clusters (greedy, radius 0.15 rad, projective), teacher-site potentials.
Definitions:
- Plateau checkpoint: D/E < 1e-3 and E > 1e-3 E(0).
- Atomic plateau: >= 95% of mass in clusters with rms < 0.05 rad.
- Spread plateau: >= 10% of mass in clusters with rms >= 0.06 rad.
Decision rule:
- (A) If every plateau checkpoint in every run is atomic, pursue the proof route "stationary measures are atomic for generic targets".
- (B) If some run has spread plateaus at >= 2 consecutive checkpoints, investigate non-atomic stationary states (continuum / counterexample route).
- (C) Otherwise (no plateaus, or mixed/unclear), report as inconclusive. No re-analysis with changed thresholds without labelling it post hoc.
Secondary (descriptive): final E/E(0), number of loss increases, and whether some teacher-site potential is negative at plateaus (predicted by identity (I2)).
