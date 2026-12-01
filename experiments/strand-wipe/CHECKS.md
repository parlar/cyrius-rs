# Checks of the plan `docs/superpowers/plans/2026-11-30-strand-wiped-unknown.md` (locked 8e0e9cf), state 2026-11-30

Base build 8e0e9cf (code of master 03b2d56), new build 9b80f59.

| Check | Prediction | Outcome |
|---|---|---|
| P1: 115 benchmark BAMs, every field | 0 differences | **FAILED**: 2 samples differ (HG005, NA18565), both at g.42127634C>A |
| P2: the 9 changed simulated calls | no wrong PASS; each names the site | passes: 7 wrong PASS are gone; `*53` (2 files) is now right with PASS |
| P4: their oracle calls | 0 changes | passes: 0 changes in these 10 files |
| P3: all 2,050 written-in files | wrong PASS 0 | **not run** (waits for the owner's choice on P1) |

## Why P1 failed

Both samples change because of `strand_bias_all`, not the nine noisy sites. At g.42127634C>A (in `*177`) all alt reads are on one
strand: HG005 0 forward, 12 reverse; NA18565 0, 14; NA12813 0, 11. In HG005 and NA18565 the new rule makes the site
unknown, adds `*177` options, and HG005 loses PASS. Truth: HG005 `*36+*10/*49`, NA18565 `*10/*36x2`, NA12813 `*2/*4`:
none has `*177`. So here the test removes alt reads that are false. NA12813 keeps its answer (same call both ways).

## Correction to the design page

It says no case was seen where the strand test prevented an error. That was checked only at the nine noisy sites. At the
`strand_bias_all` sites, 3 of 115 samples had a wiped site, and the test was right in all three (one gene site, one
strand only). The design page stands as written; this page corrects it.

## What P1 and P2 say together

The noisy-site part does what it is for, on these 9 calls. The `strand_bias_all` part costs one right PASS of 115 and is
not shown to prevent anything. The plan says: nothing is tuned; the owner decides.

# Plan 2 (`docs/superpowers/plans/2026-11-30-strand-wiped-unknown-2.md`, locked 7ff0e47), build 3c07860

| Check | Prediction | Outcome |
|---|---|---|
| T | unit tests, suite, clippy 20, mutation red | holds: 287 + 24 + 13 + 1 + 1 pass, clippy 20, the rule line taken out makes the noisy test fail |
| P1 | 0 differences | holds: 0 of 3,565 JSON fields and 0 of 115 TSV rows; a broken copy goes red (`p1b.txt`) |
| P2 | no wrong PASS, each names its site | holds on 9 changed calls (`p2b.txt`): 7 wrong PASS gone, `*53` on two backgrounds right with PASS and its site listed |
| P4 | 0 changes at the oracle | holds (10 oracle calls) |
| P3 | wrong PASS 0 | holds: 2,050 of 2,050 files, wrong PASS base 7, new 0; both broken copies seen (`p3.txt`) |

Plan 2 says "11 mapped files" for P2. There are 10: the nine changed calls and `*131` at 150 bases (right before, right now).
P1, P2 and P4 were seen under plan 1; only P3 is a fresh test.
