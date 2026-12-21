# Results: computer checks of theorem_circle_relu_global.md (Kaggle kaggle-account-1/circle-relu-proof-checks, 2026-10-14)
Log: F:\research\meanfield\out_check\circle-relu-proof-checks.log

## Part A: symbolic / exact (all PASS)
- kappa closed form, kappa' formula, and L kappa = 0 off 0: residuals exactly 0.
- kappa'(0) = 0; jump of kappa''' at 0 = 4/pi, so c_1 = 4/pi. Odd derivatives vanish at pi/2 (smooth there).
- Y = (sin - phi cos)/2: L Y = 0, initial data (0, 0, 0, 1), Y/phi^3 >= 0.0507 on (0, pi], first positive zero 4.4934.
- K1 determinant = sin^2 l - l^2 EXACTLY (max on (0, pi] is -3e-13, i.e. 0 only at l -> 0).
- Polya factorisation identity: residual 0.
- Length-pi edge case (n = 1 in Lemma T): determinant = pi sin^2 s, nonzero on (0, pi).
- kappa vs quadrature: max error 1.1e-16.

## Part B: stationary-state search (multi-start least squares, Psi = Psi' = 0 at atoms)
Caveat: numerical artifacts. Near-split copies of a teacher atom (pieces < 0.01 deg apart, E = 0) pass the residual tolerance. They are the SAME function f* (E = 0, injectivity) and are excluded below. "0" (no atoms) is not searched.

| teacher | stationary functions with E > 0 (count) | coincident with E > 0 | min sv of Jacobian (E > 0) | max atoms per gap |
|---|---|---|---|---|
| J = 1 (k* = 40.1 deg) | 1: f_A at k* + 90.000 deg, c = 0.63662 = 2/pi (exact match), E = 0.14868 | 0 | 0.318 | 1 |
| J = 2 seed 1 | 3 | 0 | 0.046 | 1 |
| J = 2 seed 2 (atoms 6.6 deg apart) | 3 | 0 | 3.6e-4 | 1 |
| J = 3 seed 3 | 5 | 0 | 5.2e-4 | 1 |
| J = 3 seed 4 | 5 | 0 | 3.9e-7 (a near-degenerate 3-atom state, see below) | 2 |
| sym4 (NON-generic) | 21 after removing wrap-around duplicates (0 deg = 180 deg; the raw log lists 25). Orbits under 45-deg rotation: 1-atom at teacher sites (4) and at midpoints (4); 2-atom coincident (2) and midpoint (2); 3-atom coincident (4) and non-coincident (4); the 4-gon at 22.5 + 45 j (1) | YES: 10 (e.g. one atom at a teacher site with mass 0.811 != 0.25) | 2.0e-4 | 1 |

Verdict against the theorems:
- Theorem B: EXACT match. The only E > 0 stationary function is f_A (one atom at k* + pi/2 with mass 2/pi m*), plus 0.
- Theorem C (a.e. teacher): for all 4 generic teachers the E > 0 stationary set is FINITE, all solutions have a nonsingular Jacobian (isolated), and there are NO coincident stationary states with E > 0. This is exactly Section 9's prediction for generic teachers.
- (F1): at most 2 atoms per teacher gap in every solution.
- Escape condition: every E > 0 state has min_j Psi-bar(k*_j) < 0.
- No zero segments (Psi-bar = 0 on an interval) appear in any E > 0 state.
- Symmetric teacher (sym4): COINCIDENT stationary states with E > 0 DO exist. So the a.e. hypothesis in Theorem C is doing real work. The set is still finite and every state isolated, so convergence for sym4 (seen in runs 4 and 5) is consistent with "countable", but it is not covered by the current proof.
- Note: J = 3 seed 4 has a 3-atom state (two atoms at 91.35 and 92.75 deg, near the teacher at 92.04) with min sv 3.9e-7, within 3e-8 in energy of a 2-atom state. It is near-degenerate (close to a fold), still isolated. Generic teachers can therefore sit close to degeneracy, which is relevant for quantitative (rate) statements, not for Theorem C.

## Next
- Teachers with symmetry or coincident sites: the "every teacher" version of Theorem C must handle coincident strata non-generically (sym4 shows they occur).
