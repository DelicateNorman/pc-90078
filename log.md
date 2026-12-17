# Work log (UTC)

This is a partial solution of PC-90078. See [trace/actions.jsonl](trace/actions.jsonl)
for timestamped research actions, including intermediate approaches
and the sources as they developed. It is the redacted problem-specific
portion of a longer shared session. Gaps include other problems and
a pause. Personal information, host administration, unrelated
activity, repeated source displays and external software excerpts
are omitted or shortened. Some calls are described by action;
empty output arrays may also denote filtered output. Replay the
supplied files, not the live-session orchestration helpers.

## 16 December 2026

- 18:12–18:18. Screened Commons and all GitHub states; opened
  #1147 and its sources. Confirmed code order, both 43-site
  supports, ranks, exchange, unit translations, frozen file digest
  and QEDist matrix hash. The published through-38 record is not a
  replay. Piloted the external solver separately. No search of
  that size or stronger is assumed here.
- 18:20–18:23. Eliminating a whole half led to small free
  dimensions 7 and 12. Used the five-site repetition in the two
  kernels to screen at physical weight 43. Generated both physical
  tables and ran small.cpp on both sides at 0–6, then 7. Checked
  the anchored visit counts by inclusion-exclusion. Ties matter.
- 18:23–18:33. Tried the unrestricted question by other means:
  looked at short Tanner polygons following Hu and Zhang (corrected
  a signed modular subtraction in a pilot comparison), connected
  search and local stabilizer walks. The Qubitserf and local
  connected-search pilots timed out at cutoff 27; no conclusions
  from those runs. Changed the gap solver to split over two initial
  sites and look up the last feasible residue. Compared at low
  sizes. Launched both full eight-site jobs at 18:30. Verified the
  projection tags independently, including changed bits, and ran
  the original supports at 42 and 43 through the exact stage.
- 18:33–18:49. Identified the field model of the kernels. Built
  a separate search by inverting on the even summand, solving on
  62 coordinates and changing the cyclic parameter and orbit
  convention. Launched ballot scans at 4–8. Added dynamic counts
  and matched orbit multiplicities including periodic supports.
  The free-right gap search finished at 8 with 196,918,405,996
  compatible visits. The independent enumeration had 2,118 orbits
  after screening; these mapped to 2,249 gap visits and 2,226
  stabilizer completions. Also tried locally compiled QEDist
  timing pilots. A cutoff-27 run finished but two cutoff-42
  pilots with lighter inlining did not finish. No proof relies
  on those experiments.

## 17 December 2026

- 02:37. Collected the remaining complete scans after the pause.
  At exterior size eight, free-left: 6,301,387,614,896 gap
  visits, 1,413 passing, 1,402 stabilizer completions. All
  through-eight checks passed, including comparison with the
  1,352 orbits in the alternate scan. Neither side had any logical
  at these sizes. The 34+9 witness therefore attains a sharp
  bound on the smaller half.
- 02:38–02:55. Extended to nine on the left by joining triples
  on the field condition, and independently by normalizing
  odd-multiplicity column sets and vertical sums. Tested smaller
  sizes before the nine-site searches. Both completed, with
  6,532,492,987,200 visits each, seven matching orbits, six bounds
  of 34 and one of 33. Solved for each actual right support
  twice. Every minimum was 34. Two different logical class
  checks were essential: an early exploratory grouping by the
  remainder of a **membership-only** elimination gave a spurious
  count (1,016). That operation stops at the first nonpivot and
  is valid for testing zero, not for labeling cosets. Eliminating
  every pivot and independently comparing complete dual pairings
  both gave exactly 62 classes with 35 words each.
- 02:58–03:06. The 43-site challenge translates span precisely the
  even-right hyperplane in the Z kernel. Tried randomized basis
  exchanges biased by side to find short odd-right words. Found
  the 9+37 word in result.md in the first batch (seed index 16,
  step 97035); checked every reported improvement in two batches
  by syndrome and augmented rank. The second batch did not improve
  this basis. Only the actual supports and ranks enter Claim 4.
  Checked opposite pivot orders and the nonsingular 14 by 14
  cross-sector pairing. Corruption tests included changing both
  nine-site logs in agreement to a false bound, and substituting
  a correct unrestricted witness with the wrong split.
- 03:06–03:08. Compared every displayed table entry against the
  logs, checked the printed extra support against short.py,
  re-fetched the three pinned source files byte-for-byte, built
  the PDF, and captured the final integrated quick audit including
  the optional upstream-file check. A fresh all-state search found
  only the proposal.

## Commands

The full scans originally ran individually using
`g++ -O3 -march=native -std=c++20 -Wall -Wextra -fopenmp`. In the
following, s is the free offset 0 or 310. Use replay.py as in
README.md for the automated versions. C++ sources and raw transcripts
were checked byte-for-byte against the research directory.
The integrated audit was run; the long jobs were not repeated just
to test the wrapper.

```text
python3 -B input.py
python3 -B proj.py
python3 -B poly.py
./small s 43 0 6 < data{s}.txt
./small s 43 7 7 < data{s}.txt
./fast s 43 8 8 < data{s}.txt
./ballot k 43 < poly{s}.dat     (k = 4,5,6,7,8)
./triple 9 43 < poly310.dat
./columns 9 < data310.txt
python3 -B -u replay.py audit --case upstream.json
```
