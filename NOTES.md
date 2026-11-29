# Build notes — Vibration Trend Classification

Entry: `main.py` only (pure Python 3 stdlib, deterministic). Verified
against the kit's own checker on all 8 dev examples: **8/8 exact passes**
(label + onset inside the checker's bracket ± 4 days).

## I/O contract implemented

- Input: each `.in` in `MAKEFUN_INPUT_DIR` (default `/input`), a JSON
  object `{"timestamps": [...], "values": [...]}` (equal length 4–30000,
  times strictly increasing days in [0, 3650], values positive).
- Output: `<stem>.out` in `MAKEFUN_OUTPUT_DIR` (default `/output`), one
  JSON object with exactly the keys `label` and `onset_time`.
  `onset_time` is a finite number inside the input time range for the
  three change labels, `null` otherwise. Onset convention: midpoint of
  the bracketing pair of active readings (matches the reference
  outputs). The program is run twice per case and must be
  byte-identical — it is (verified by diffing two full runs).

## Method

1. Floor removal: chain detector (seed = median of lowest decile, grow
   a cluster) with a largest-gap detector as fallback; readings at or
   below the cut are inactive-period floor readings.
2. Brief rules A (< 15 active readings) and B (active span < 14 days)
   → insufficient_data.
3. Log transform; noise sigma from median |Δlog|; rolling median
   (w=7); piecewise-flat segmentation (3 consecutive out-of-band
   readings cut a segment; small segments merged; adjacent levels
   within 0.06 merged).
4. Segment walk with a reference level and a departure threshold of
   0.11 log (~12%, calibrated: dev-2's +9% shift is no_change, dev-4's
   +24% step is a change):
   - Skip-branch absorb: a lasting, internally flat segment slightly
     above the reference that persists (>= 10 days, or followed by a
     same-level segment) becomes the new reference (operating levels).
   - Departure blocks stop at a segment giving back >= 50% of the peak
     gain (partial spike recoveries stay above the plain threshold).
   - Excursion branch (spike?): the recovery must persist (segment
     k+2 also low); the elevated run is trimmed to readings >= ref+DEP
     (bridging one dip) and extended over a few scattered near-peak
     edge readings; battery: 3+ readings, run span 1–14 days, block
     span <= 14 days, peak >= 0.25 log, peaked shape when span > 7
     days (flat blocks are operating levels), isolation (no near-peak
     segment in the previous 15 days — kills pieces of split operating
     blocks), restart-transient rejection (elevation right after a
     >= 5-day gap, starting at its peak and decaying), plus the brief's
     pre/post confirmation counts and spans.
   - Non-spike blocks fall through to the departure logic only if
     substantial (>= 0.22), the elevation resumes within 3 segments,
     the series ends high, and >= 55% of the remaining readings are
     elevated (suffix counts cached per reference — keeps the walk
     O(1) per block on segment-rich series).
   - In-block re-basing: a lasting, flat, persistent plateau below 32%
     of the block's peak gain becomes the new reference (dev-1's
     pre-rise shelf works exactly this way).
   - End departure: post <= 5 readings → insufficient (rule C);
     confirmed (>= 7 readings spanning >= 14 days, >= 6 pre readings
     spanning >= 10 days) → shape label; rise onsets are refined by
     walking the smoothed curve back to the reference (monotonicity
     guard, 25-day reach); step onsets advance over a mixed first
     segment (step across an inactive gap) to the first reading most
     of the way to the plateau, then walk back over the jump only.
   - shape_label: post-change thirds (first 1/8 dropped as the
     transition zone) + a least-squares slope rescue for decelerating
     rises whose steep part is compressed at the start.
5. A second walk at w=5 accepts only spike_recovery verdicts (narrow
   spikes the main smoothing hides). A final tail check implements
   rule C for 2–5-reading elevated tails that segmentation merged
   into the last baseline segment (with the < 7-day test and the
   not-a-return-to-an-earlier-regime guard).

## Test results

- Dev examples (kit checker, real `node` run): **8/8**.
  Onsets: dev-1 41.27 (window 38.02–46.15), dev-4 74.34 (70.03–78.15),
  dev-6 50.83 (46.95–55.04), dev-7 38.71 (34.99–43.00).
- Curated synthetic suite (25 cases, own generator: Poisson sampling,
  lognormal noise, weekly cycle, AR(1) wander, glitches, floor
  blocks): **23/25**. The 2 misses are draws where the generator's
  wander itself manufactures a persistent +25–30% level shift —
  indistinguishable from a genuine small change by the brief's own
  confirmation rules.
- Randomized sweep (150 validated draws, 30 per label, parameters
  wider than the brief's design envelope): **111/150** (per label:
  insufficient 27, step 26, spike 23, no_change 20, rise 15). Most
  remaining misses are slow rises (<= 0.02 log/day) under heavy noise
  (sigma up to 0.15 plus wander plus cycle), where the onset signal
  inside the checker's ±4-day bracket is below the noise floor.
- Determinism: two full runs over the dev inputs are byte-identical.
- Timing: n=30000 dense case 0.21s; pathological alternating-levels
  n=20000 case 0.11s (after the suffix-count cache); cap is 1.2s/case.
- Edge cases (no crashes, sane labels): empty, single reading, 4 and
  14 readings (insufficient), constant series (no_change), tiny/huge
  magnitudes, zero values (out of spec, still handled).

## Iteration history (condensed)

- v1 rolling median + global threshold: dev 5/8.
- v2 segmentation + re-basing: 7/8; v2.1 threshold calibration
  (DEP 0.12 → 0.11), tiny-first-segment fold, give-back block stop:
  8/8.
- Synthetic rounds fixed, in order: floor chain swallowing the whole
  distribution when high glitches formed the "rest"; re-basing eating
  slow exponential rises (added internal-flatness, then persistence);
  narrow spikes invisible at w=7 (added the w=5 spike-only pass);
  flat operating blocks firing as spikes (peaked test, block-span
  test, isolation test); restart transients firing as spikes (gap +
  peak-position + decay test, after run trimming); spike edge readings
  scattered into neighbouring segments (near-peak run extension);
  steps misread as excursions when a plateau segment dipped (recovery
  persistence + the substantial/resumes/ends-high/elevated-fraction
  gate); boundary walk-back crossing plateau-noise segments
  (monotonicity guard); step-across-gap onsets dated at the pre-gap
  readings (mixed-segment forward scan); two-stage rises dated at
  stage 2 (rise refinement reach 12 → 25 days, slope rescue in
  shape_label); rule-C tails merged into the last segment (tail
  fallback); O(n^2) gate cost on segment-rich series (suffix cache).

## Submitter notes

- Repo name in the README badges is `vibration-trend` (from the build
  dir name); owner `zonzonbk88`. If the created repo name differs,
  update the two badge URLs that contain it.
- This NOTES.md can be dropped before pushing if compressed repo size
  matters for the tie-break; it is documentation only.
- Nothing here needs the network, a GPU, or anything beyond the
  Python 3 standard library.
