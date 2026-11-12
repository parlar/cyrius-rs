# Zone noise on normal-copy samples — result (2026-11-12)

Plan: `docs/superpowers/plans/2026-11-11-zone-noise.md` (locked `110669a`, amendment 1 `2d63ff5` + `5052b2c`, before S3).
Freeze `722a8ce`. S4 once (ledger: one `started`, one `finished`, HEAD `722a8ce`). S5 on the tables, no BAM.
Full output: `result.json`, `s4_results.json`; run logs in `/home/parlar_ai/zone-noise-run/handback/` (`s3_run.log`,
`s4_run.log`, `s5_run.log`). Run labels: exploratory False, no result 0, verdict withheld 0.

## Controls

| Control | Outcome |
|---|---|
| BAM pins (H6) before S3 and S4 | `sha256sum -c` printed nothing both times |
| R9 seal before S4 | steps 1-4 ok, sealed; ledger started + finished, same HEAD and lock |
| Smoke count (H3) | HG00097 recounted before `started`, same sha256 as S3 |
| R2 sign gate (S3) | A -, B_T -, C_T -, D43 - |
| R3 | 9 of 9 cells alive at S3 and S4 |
| R4 | 0 of 1,692 (S3) and 0 of 1,260 (S4) pairs differ |
| R5 | alive in 9 of 9 cells at S3 and S4; within-sample 0; lower tripwire 0 |
| M5 rerun (S3) | 11 of 11 bands inside |
| R7 (17 known deletions, locked constants) | A, BC, D43 bands alive; 17 of 17 flagged by at least one row; right claim fires 0 (alive) |

## Answers

- **Q1-Q2: the noise is close to pure counting noise.** Pooled spread `s` (147 samples, 30x): A 0.92, B_T 1.07,
  C_T 1.09, B_P 1.07, C_P 1.07, BC 1.05, D43 1.04, D29 1.00, E 0.99. Hard: A, B_T, C_T, C_P, BC, D43, D29.
  B_P unresolved (U 1.21 against U_max 1.08). E refuted (too few fragments: U_max 0.75).
- **Q2 layout: four zones, border 39|40** (cascade step 2): A (3-8), B_T (9-39), C_T (40-73), D43 (74-116).
- **Q3:** T layout (as predicted).
- **Q4: D43** (no veto by rule (a) or (b)).
- **Q5: A = 0 alarms** in the 147 normal samples with the cross-fit constants: the 1 % budget is not refuted.
  The plain binomial baseline B0 gives 17 alarms: the fitted calibration earns its place (B0 - A = 17).
- **PASS gate (amendment 1 H1):**
  - **D43: may touch PASS** (every condition holds).
  - A: no. R6 and R7 label it "cannot see a deletion" (mean power 0.735).
  - BC: no. Its reference-half layout (step 3) differs from the pooled one (step 2).

## Against the predictions (section 11)

| Item | Predicted | Measured |
|---|---|---|
| A1 set aside | 0-3 | 0 |
| s, 30x | 1.0-1.4, mid 1.2 | 0.92-1.09; **lower than predicted** |
| b of A | about -1 to -2 | -1.68 |
| Q2 | three zones 0.75; four zones 39\|40 0.10 | **four zones 39\|40: my main prediction was wrong** (A and B_T came out hard) |
| Q4 | D43 0.85 | D43 |
| Q5 | A <= 4 0.80; B0 triggers 0.55 | A = 0; B0 17 |
| R2 | four negatives 0.97 | four negatives |
| R7 (i) | within band | within band |
| Surprise named in advance | s below 1 in a zone | A 0.92; the lower tripwire did not fire |

## What this cannot say

As section 10 states: 1 % is not certified (0 alarms in 147 bound the rate at about 2 %); nothing for N other than 4
plain and 3 deletions; no hybrid shape was scored; half-copy sensitivity not measured.
