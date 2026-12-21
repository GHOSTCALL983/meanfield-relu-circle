# Results E2 (prereg_plateau_E2.md, SHA 6ada72d9...; run 2026-10-15)
Kernels: kaggle-account-1/wfr-paper-e2a (Q1, Q2), kaggle-account-2/wfr-paper-e2b (Q3, Q4), kaggle-account-3/wfr-paper-e2c (Q5, Q6). Logs and json: F:\research\meanfield\out_e2\.

| run | teacher / target state | predicted E | plateau (pre-registered definition) | median E | rel. error | nonmono |
|---|---|---|---|---|---|---|
| Q1 | J1, f_A | 0.148679 | t in [2.06, 3.16] | 0.145973 | 1.82% | 0 |
| Q2 | uniform, O_2 | 0.0019168 | t in [6.5, 15.4] | 0.00183529 | 4.25% | 0 |
| Q3 | uniform, O_3 | 3.5627e-4 | t in [3.66, 27.38] | 3.5719e-4 | 0.26% | 0 |
| Q4 | sym4, 2-atom midpoint state | 0.00221889 | t in [2.06, 13.34] | 0.00218012 | 1.75% | 0 |
| Q5 | dense seed 11, census n = 2 state | 0.00168499 | t in [2.06, 15.4] | 0.00165206 | 1.95% | 0 |
| Q6 | J3, census 1-atom state | 0.08232296 | NONE (see below) | - | - | 0 |

## Verdicts
- H1-E2 (every plateau within 10% of some predicted energy): PASS for Q1-Q5 (each run had exactly one plateau, all matched); UNTESTED for Q6.
- H1-E2-target (first plateau within 10% of the target state): PASS for Q1-Q5 (errors 0.26%-4.25%); UNTESTED for Q6.
- H3 (monotone): PASS, 6/6.
- The script also prints an "H2" column (E_rel < 1e-5 at T_END = 1000). H2 was NOT pre-registered for E2 and is not a hypothesis here.

## Q6 and post-hoc notes (not pre-registered)
- Q6 has a slow phase at E = 0.0816 -> 0.0803 for t in [1.0, 1.78] (p < 0.1), about 2% from the target 0.0823. It begins before t = 2, and inside the t >= 2 window it lasts only 2 checkpoints (the definition requires 3). By the rule it is NOT a plateau.
- [CORRECTED after audit_full_paper.md, M5] Four of the five plateau medians lie 1.7-4.3% BELOW the predicted energy; Q3 lies 0.26% ABOVE. The earlier claim "all below" was wrong. Values below the prediction are expected when the median window includes part of the escape.
- Q6 correction (audit M4): on t in [1, 2.38] the energy decreases from 0.0816 to 0.0766 (not "flat 0.080-0.0816"). It fails the rule because only 2 checkpoints have t >= 2, not because the window "starts before t = 2".
- Median convention: Q1 and Q4 report the upper middle value of even-length windows. True medians are Q1 0.145423 (2.2%) and Q4 2.1743e-3 (2.0%). Verdicts are unchanged.
- Correction (2026-10-15, internal fact-check, item W2): the Q6 energy at t = 2.38 is 0.0765463, which rounds to 0.0765, not 0.0766 as written in the line above.
- Correction (2026-10-15, audit S6): the paper's E2 table now reports the true medians (Q1 0.145423, 2.2%; Q4 2.1743e-3, 2.0%), as the pre-registration specifies "median"; the script's upper-middle values are recorded in the paper's appendix.
