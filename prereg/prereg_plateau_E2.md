# Pre-registration E2: plateaus from near-saddle starts sit at predicted stationary energies (2026-10-15)
Context: in E1 (prereg_plateau_energies.md) H1 was UNTESTED. With random-bump starts, no run had a plateau meeting the pre-registered definition (min local exponent 0.18-1.3); H2 and H3 passed in all 5 runs. E2 tests H1 directly by starting near specific stationary states, plus tiny full-support dust (total 1e-6).
Model, discretisation, plateau definition and the 10% match rule are identical to E1. T_END = 1000.

| run | teacher | initial bumps (center rad, mass, width 0.03), plus dust | predicted plateau energy (target state) |
|---|---|---|---|
| Q1 | J1 (k* = 0.7, m = 1) | (0.7 + pi/2 + 0.05, 0.6) | 0.148679 (f_A, Theorem B) |
| Q2 | uniform | (0.4, 0.4), (0.4 + pi/2 + 0.3, 0.4) | 0.0019170 (O_2) |
| Q3 | uniform | (0.3, 0.33), (0.3 + pi/3 + 0.1, 0.33), (0.3 + 2pi/3 - 0.05, 0.33) | 3.5627e-4 (O_3) |
| Q4 | sym4 | (pi/8 + 0.05, 0.5), (5pi/8 - 0.03, 0.5) | 0.00221889 (2-atom midpoint state) |
| Q5 | dense11 | (69.814 deg + 0.05 rad, 0.49), (153.984 deg - 0.04 rad, 0.50) | 0.00168499 (census n = 2 state) |
| Q6 | J3 (default_rng(3) teacher) | (8.269 deg + 0.05 rad, 2.3) | 0.08232296 (census 1-atom state) |

## Hypotheses
- H1-E2 (primary): each run has at least one plateau (definition as in E1), and EVERY plateau is within 10% of SOME predicted stationary energy of its teacher (the full lists in prereg_plateau_energies.md).
- H1-E2-target (secondary): the FIRST plateau of each run is within 10% of the TARGET energy in the table above.
- H3: nonmono = 0.

## Falsification
- Any run without a plateau: H1-E2 is untested for that run (reported as such).
- Any plateau more than 10% from every predicted energy: H1-E2 is falsified for that run.
- All relative errors are reported.
