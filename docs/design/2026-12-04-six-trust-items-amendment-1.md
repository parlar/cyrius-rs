# Six trust items: amendment 1 (a part of S for 10 broken builds)

- **Status:** the owner answered "A" on 2026-12-04, about 12:20, to the question that section 6 of the locked page
  (`docs/design/2026-12-03-six-trust-items.md`, "Machine time") said would be asked. This amendment is committed
  before any result it governs. The locked page is not edited.
- **Why:** machine time. One pass of a build over all of S takes about 1.7 hours on this machine (6,224 seconds
  measured for the OLD binary on 2026-12-04, 36 workers). Ten passes would take about 17 more hours.

## What changes

1. The broken builds `b03` to `b12` (in the order of `experiments/six-trust/step2.sh`) are run on all of B (117 files,
   settings 1 to 6) and on a named part of S (205 files, settings 1 to 5).
2. The part is `experiments/six-trust/files_S_part.txt`: one file for each of the 205 star-table rows. Rule: the rows
   are taken in the order of their first file in `files_S.tsv`; row k (k = 0 to 204) takes background sample and read
   length number k mod 10 of the 10, in sorted order. The list was made by a script from `files_S.tsv` alone. No output
   of any build was read to choose it. Each of the 10 background and read-length sets gets 20 or 21 files.
3. One comparison then has **1,727 runs** (117 × 6 + 205 × 5; counted with
   `compare.py grid --sets B,S --settings 1,2,3,4,5,6 --s-part experiments/six-trust/files_S_part.txt`).
   Of these, 322 files are run in setting 1.
4. Command: `S_PART=/home/parlar_ai/dev/cyrius-rs-trust/experiments/six-trust/files_S_part.txt EXPECT_REST=1727 bash experiments/six-trust/step2.sh rest`.
5. The OLD output used in these comparisons is the first OLD output of step 2, made on all of S (section 6: "the first
   output of the OLD binary is used for every comparison of that step"). Today `compare.py compare` refuses a folder
   that was run on another part of S than the comparison names, also when the folder was run on all of S. A code
   commit after this one changes that one rule: a folder run on all of S may be compared on a part of S; only the runs
   of the part are read. A folder run on a different part is still refused. The change gets its own test, and the test
   is shown to fail on the old rule.

## What does not change

- Control 1 (one binary twice), control 2 (second build), control 3 (changed comment), the two self-checks, `b01` and
  `b02` were run on all of S, as the page was written. Control 1, 2 and 3 gave 10,952 identical runs each; `b01` was
  caught by 2,167 of 2,167 files. `b02` was started on all of S before the owner's answer and runs to its end on all
  of S.
- The rule for a broken build: it must be caught by at least one file. A broken build that no file catches means the
  comparison has no power for that path; the result page says so and names the pin test that is then the only proof.
  With 205 files of S in place of 2,050, a build that only some files can catch (`b08` to `b12`) is less likely to be
  caught on S. The result page reports the number of files that caught each build out of 322, and whether the
  file sets B or S caught it.
- The real comparisons of OLD against NEW (the quick sets, and the full comparisons of steps 6 and 10) stay as the
  page says: the full comparisons use all of S (10,958 runs each).
- No threshold, no expected number and no stop rule of the page changes.

## Machine time (PREDICTED, not run)

One pass on the part: about 1,025 runs on S and 702 on B, so about 10 to 15 minutes, against about 1.7 hours on all
of S. The ten passes together: about 2 to 2.5 hours.
