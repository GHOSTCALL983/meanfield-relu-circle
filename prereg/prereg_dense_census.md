# Pre-registration: stationary-state census for generic DENSE teachers, d = 1 (2026-10-14)
Purpose: test the structure a dense-teacher theorem would use, before trying to prove it. Model as in theorem_circle_relu_global.md.

## Teachers
- rho*(s) = (1/pi)(1 + sum_{k=1..3} (a_k cos 2ks + b_k sin 2ks)), with a_k, b_k ~ U(-0.15, 0.15) (so rho* > 0), total mass m* = 1.
- Seeds 11-16: six generic teachers.
- Control: the uniform teacher (all a, b = 0).
- Teacher potential computed exactly by Fourier convolution with kappa.

## Search
- Unknowns: n student atoms (positions, masses > 0), n = 1..8.
- Equations: Psi-bar = Psi-bar' = 0 at every atom.
- Multi-start least squares, 250 starts per n, with deduplication.

## Predictions (made BEFORE running)
- P1 (isolation): for every generic teacher, every stationary configuration found has a nonsingular Jacobian (min singular value > 1e-8).
- P1-control: for the uniform teacher, the Jacobian is singular (rotation zero mode, min singular value < 1e-8).
- P2 (sign): every stationary state found has max over T of Psi-bar <= 1e-10, i.e. Psi-bar <= 0 everywhere.
  - Basis: on every gap, L Psi-bar = -c_1 rho* < 0 with clamped ends, and the clamped Green's function is positive.
- P3 (no zero segments): no stationary state found has Psi-bar = 0 on an interval of positive length (no "two atoms with a flat zero between them").
  - Basis: the dense analogue of U2(ii).
- P4 (finiteness): the number of distinct stationary configurations per generic teacher is finite and at most about 3 per n (no evidence of continua).
- P5: for the generic teachers, near-n-gon solutions exist for small n (perturbed O_n circles, which break into finitely many points).

## Falsification
- P1 fails if any generic-teacher solution has min singular value < 1e-8.
- P2 fails if any solution has max Psi-bar > 1e-10.
- P3 fails if any solution has Psi-bar zero fraction > 0.1% of the grid.
- P4 and P5 are descriptive.
