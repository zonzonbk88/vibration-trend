"""Vibration Trend Classification and Onset Estimation.

Reads each .in file in MAKEFUN_INPUT_DIR (default /input): a JSON object
{"timestamps": [...], "values": [...]}. Writes the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output): {"label": ..., "onset_time": ...}.

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data. Pure Python 3 standard library, fully deterministic.

Method: drop low inactive (floor) readings; apply the brief's
insufficient-data rules A and B on the active readings; approximate the
log series by flat level segments; then walk the segments with a
re-basing rule -- a departure that stabilises into a lasting, internally
flat plateau well below the eventual peak becomes the new reference
level, so slow baseline wander and operating levels are absorbed and
only the final dominant departure (or an earlier confirmed spike) is
reported. Onset is the midpoint between the last pre-change and first
post-change active readings. A second segmentation at a finer smoothing
scale gets a chance to catch narrow spikes the main scale hides.
"""

import json
import math
import os
import sys

CHANGE_LABELS = ("sustained_rise", "step_stable", "spike_recovery")
DEP = 0.11  # log units: a level departure must exceed ~12% to count


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    mid = n // 2
    if n % 2:
        return s[mid]
    return 0.5 * (s[mid - 1] + s[mid])


def rolling_median(xs, w):
    n = len(xs)
    if n == 0:
        return []
    half = w // 2
    out = [0.0] * n
    for i in range(n):
        lo = i - half
        if lo < 0:
            lo = 0
        hi = i + half + 1
        if hi > n:
            hi = n
        out[i] = median(xs[lo:hi])
    return out


def floor_threshold(values):
    """Cutoff for low inactive (floor) readings, or None.

    Two detectors, chain first. Chain: seed at the median of the
    lowest decile; grow a cluster around it (steps <= 1.8x, within
    seed/2.5 .. seed*2.5). The cluster is a floor when at least 8
    readings sit above it, a >= 1.4x gap separates it from them, and
    its median is at most 0.27x the median above (a genuine active
    baseline below a big step fails that last test, as it should).
    Gap: the largest >= 2x gap in the sorted values whose lower part
    is a low mode (median <= a third of the median above, and <= a
    quarter of the overall median), with >= 8 readings above it.
    """
    s = sorted(values)
    n = len(s)
    if n < 9 or s[0] <= 0:
        return None
    # --- chain candidate -------------------------------------------------
    seed = median(s[:max(3, n // 10)])
    if seed > 0:
        lo = 0
        while lo + 1 < n and s[lo + 1] < seed:
            lo += 1
        a = lo
        while a > 0 and s[a - 1] >= seed / 2.5 and s[a] <= s[a - 1] * 1.8:
            a -= 1
        b = lo
        while b + 1 < n and s[b + 1] <= seed * 2.5 and s[b + 1] <= s[b] * 1.8:
            b += 1
        if b < n - 1 and n - 1 - b >= 8 and s[b + 1] >= s[b] * 1.4 \
                and median(s[:b + 1]) <= 0.27 * median(s[b + 1:]):
            return s[b]
    # --- gap candidate ---------------------------------------------------
    best_k = -1
    best_gap = 2.0
    overall = median(s)
    for k in range(n - 1):
        if s[k] <= 0:
            continue
        gap = s[k + 1] / s[k]
        if gap >= best_gap:
            below = s[:k + 1]
            above = s[k + 1:]
            if len(above) >= 8 and median(below) * 3.0 <= median(above) \
                    and median(below) <= 0.25 * overall:
                best_gap = gap
                best_k = k
    if best_k >= 0:
        return s[best_k]
    return None


class Seg(object):
    __slots__ = ("a", "b", "level")

    def __init__(self, a, b, level):
        self.a = a          # first active index
        self.b = b          # last active index (inclusive)
        self.level = level  # median log value over the segment


def build_segments(lg, smooth, band):
    """Piecewise-flat segmentation driven by the smoothed curve."""
    m = len(lg)
    raw = []
    start = 0
    level = smooth[0]
    run = 0  # consecutive readings outside the band
    for i in range(1, m):
        if abs(smooth[i] - level) <= band:
            run = 0
        else:
            run += 1
            if run >= 3:
                cut = i - 2
                raw.append((start, cut - 1))
                start = cut
                level = smooth[start]
                run = 0
    raw.append((start, m - 1))
    merged = []
    for (a, b) in raw:
        if merged and b - a + 1 < 3:
            merged[-1] = (merged[-1][0], b)
        else:
            merged.append((a, b))
    segs = [Seg(a, b, median(lg[a:b + 1])) for (a, b) in merged]
    # a tiny first segment makes an unreliable reference level
    while len(segs) > 1 and segs[0].b - segs[0].a + 1 < 4:
        nxt = segs[1]
        segs[1] = Seg(segs[0].a, nxt.b, median(lg[segs[0].a:nxt.b + 1]))
        segs.pop(0)
    changed = True
    while changed and len(segs) > 1:
        changed = False
        out = [segs[0]]
        for s in segs[1:]:
            if abs(s.level - out[-1].level) < 0.06:
                prev = out[-1]
                out[-1] = Seg(prev.a, s.b, median(lg[prev.a:s.b + 1]))
                changed = True
            else:
                out.append(s)
        segs = out
    return segs


def shape_label(lg, t, b, base):
    """sustained_rise vs step_stable for a confirmed end-of-series change
    whose first post-change active index is b."""
    post = lg[b:]
    # drop the transition zone (a step's ramp readings sit in the first
    # slice and would fake a rising shape)
    post = post[max(1, len(post) // 8):] if len(post) >= 16 else post
    k = len(post)
    third = max(1, k // 3)
    m1 = median(post[:third])
    m2 = median(post[third:2 * third]) if k >= 3 else m1
    m3 = median(post[-third:])
    total = m3 - base
    gain = m3 - m1
    if total > 0 and gain >= 0.12 and gain / total >= 0.28:
        return "sustained_rise"
    if m3 - m2 >= 0.05 and gain >= 0.15:
        return "sustained_rise"
    # slope rescue: a decelerating rise whose steep part is compressed
    # at the start (or hidden in a sampling gap) leaves thirds looking
    # flat, but the whole post period still drifts up significantly;
    # a step's plateau does not (its noise is mean-reverting)
    raw = lg[b:]
    pt = t[b:]
    n = len(raw)
    if n >= 10:
        mt = sum(pt) / n
        ml = sum(raw) / n
        sxy = sum((pt[i] - mt) * (raw[i] - ml) for i in range(n))
        sxx = sum((x - mt) ** 2 for x in pt)
        if sxx > 0:
            slope = sxy / sxx
            resid = [raw[i] - (ml + slope * (pt[i] - mt)) for i in range(n)]
            rsd = math.sqrt(sum(r * r for r in resid) / max(1, n - 2))
            se = rsd / math.sqrt(sxx) if rsd > 0 else 0.0
            gain_pred = slope * (pt[-1] - pt[0])
            if slope > 0 and gain_pred >= 0.20 and se > 0 \
                    and slope / se >= 4.0:
                return "sustained_rise"
    return "step_stable"


def walk_segments(segs, lg, smooth, t):
    """Walk level segments with re-basing. Return (label, onset_index)
    for the first confirmed change or an insufficient-data verdict, or
    None when nothing in the segments is a change."""
    m = len(lg)

    def pre_ok(b):
        return b >= 6 and t[b - 1] - t[0] >= 10.0

    frac_cache = [None, None]  # (ref, suffix elevated counts) for the gate
    ref = segs[0].level
    i = 1
    while i < len(segs):
        s = segs[i]
        if s.level <= ref + DEP:
            # a lasting, internally flat segment above the reference is
            # the baseline's own step to a new operating level: absorb
            # it as the reference so a later change is dated against
            # the level it actually departs from. It must either span
            # >= 10 days itself or be followed by a segment at about
            # the same level -- the first step of a climb is neither.
            if s.level > ref + 0.03:
                lasting = (t[s.b] - t[s.a] >= 7.0) or (s.b - s.a + 1 >= 10)
                third = max(1, (s.b - s.a + 1) // 3)
                drift = (median(smooth[s.b - third + 1:s.b + 1])
                         - median(smooth[s.a:s.a + third]))
                persists = (t[s.b] - t[s.a] >= 10.0) or (
                    i + 1 < len(segs)
                    and abs(segs[i + 1].level - s.level) <= 0.06)
                if lasting and abs(drift) < 0.05 and persists:
                    ref = s.level
            i += 1
            continue

        def boundary(j):
            """First post-change index for the departure at segment j:
            walk back over fast transition segments only (a finite ramp
            of a few days whose level is genuinely intermediate), never
            over a slow creep or a near-baseline segment."""
            b_idx = segs[j].a
            jj = j
            while jj > 0:
                p = segs[jj - 1]
                if p.level <= ref + 0.03:
                    break
                # transition segments ascend toward the departure level;
                # a non-monotone step back is plateau noise, not a ramp
                if (t[p.b] - t[p.a]) <= 3.0 and (p.b - p.a + 1) <= 10 \
                        and p.level > ref + 0.35 * (segs[j].level - ref) \
                        and p.level < segs[jj].level - 0.02:
                    b_idx = p.a
                    jj -= 1
                    continue
                break
            return b_idx

        # ---- departure block: segments i..k above ref + DEP, stopping
        # at a segment that gives back at least half the peak gain (the
        # recovery after a spike sits above ref + DEP when the recovery
        # is only partial, so level alone cannot end the block) ---------
        k = i
        peak = s.level
        while k + 1 < len(segs) and segs[k + 1].level > ref + DEP \
                and segs[k + 1].level > ref + 0.5 * (peak - ref):
            k += 1
            peak = max(peak, segs[k].level)
        reaches_end = (k == len(segs) - 1)
        if not reaches_end:
            nxt = segs[k + 1]
            # the recovery must persist: if the level climbs back to
            # near the excursion level two segments later, the dip was
            # plateau noise in a persisting departure, not a recovery.
            # A marginal block whose "recovery" does not persist is
            # baseline noise: skip it like a failed excursion. Only a
            # substantial block falls through to the departure logic.
            recovers = nxt.level <= ref + 0.55 * (peak - ref) and (
                k + 2 >= len(segs)
                or segs[k + 2].level <= ref + 0.55 * (peak - ref))
            if recovers:
                # ---- excursion that recovers: spike? -------------------
                # trim to the elevated run itself (segment boundaries can
                # absorb a neighbouring baseline reading): e0..e1 are the
                # readings at or above ref + DEP, bridging one dip
                exc_a = boundary(i)
                exc_b = segs[k].b
                e0 = exc_a
                while e0 <= exc_b and lg[e0] < ref + DEP:
                    e0 += 1
                e1 = e0
                j = e0
                while j <= exc_b:
                    if lg[j] >= ref + DEP:
                        e1 = j
                        j += 1
                    elif j + 1 <= exc_b and lg[j + 1] >= ref + DEP:
                        j += 1
                    else:
                        break
                if e0 > exc_b:
                    e0, e1 = exc_a, exc_b
                # the segmenter can scatter a spike's edge readings into
                # the neighbouring segments: extend the run over a few
                # adjacent near-peak readings (recovery-level readings
                # of a partial recovery do not qualify)
                ext = 0
                while e0 > 0 and ext < 3 and lg[e0 - 1] >= ref + 0.5 * (peak - ref) \
                        and t[e0] - t[e0 - 1] <= 3.0:
                    e0 -= 1
                    ext += 1
                ext = 0
                while e1 < m - 1 and ext < 3 \
                        and lg[e1 + 1] >= ref + 0.5 * (peak - ref) \
                        and t[e1 + 1] - t[e1] <= 3.0:
                    e1 += 1
                    ext += 1
                exc_n = e1 - e0 + 1
                exc_span = t[e1] - t[e0]
                post_n = m - e0
                post_span = t[-1] - t[e0]
                # restart transient: the elevation starts right after a
                # long inactive gap, at (near) its peak, and decays
                gap_before = t[e0] - t[e0 - 1] if e0 > 0 else 0.0
                first2 = median(lg[e0:e0 + 2])
                last2 = median(lg[max(e0, e1 - 1):e1 + 1])
                peak_lg = max(lg[e0:e1 + 1])
                transient = (gap_before >= 5.0 and first2 >= peak_lg - 0.06
                             and last2 <= first2 - 0.10)
                third = max(1, exc_n // 3)
                # a long excursion must be peaked, not a flat block:
                # a flat-topped block is an operating level
                peaked = True
                if exc_span > 7.0:
                    mid = median(lg[e0 + third:e1 - third + 1])
                    peaked = (mid > median(lg[e0:e0 + third]) + 0.04
                              and mid > median(lg[e1 - third + 1:e1 + 1]) + 0.04)
                # a spike is isolated: no earlier segment at near-peak
                # level within the previous 15 days (a piece of a split
                # operating block has exactly that before it)
                isolated = True
                jj = i - 1
                while jj >= 0 and t[segs[jj].b] >= t[exc_a] - 15.0:
                    if segs[jj].level >= ref + 0.7 * (peak - ref):
                        isolated = False
                        break
                    jj -= 1
                if (not transient and peaked and isolated and exc_n >= 3
                        and 1.0 <= exc_span <= 14.0
                        and t[exc_b] - t[exc_a] <= 14.0
                        and peak - ref >= 0.25 and post_n >= 7
                        and post_span >= 14.0 and pre_ok(e0)):
                    return "spike_recovery", e0
            # not a spike. Fall through to the departure logic only for
            # a substantial block whose elevation resumes within the
            # next few segments and is still in place at the end of the
            # series (a step whose plateau dipped, misread above as an
            # excursion); anything else is noise or an operating block
            resumes = any(segs[j].level > ref + DEP
                          for j in range(k + 1, min(k + 4, len(segs))))
            ends_high = segs[-1].level >= ref + 0.5 * (peak - ref)
            # and the elevation must dominate the rest of the series,
            # not just touch it (a wander hump in a series that later
            # spikes fails this; a real step's plateau passes easily).
            # Suffix elevated counts are cached per reference level so
            # this stays O(1) per block even on segment-rich series.
            if frac_cache[0] != ref:
                thr_e = ref + DEP
                suff = [0] * (m + 1)
                for x in range(m - 1, -1, -1):
                    suff[x] = suff[x + 1] + (1 if lg[x] >= thr_e else 0)
                frac_cache[0] = ref
                frac_cache[1] = suff
            suff = frac_cache[1]
            rest_n = m - segs[i].a
            frac = suff[segs[i].a] / float(rest_n) if rest_n else 0.0
            if not (peak - ref >= 0.22 and resumes and ends_high
                    and frac >= 0.55):
                i = k + 2
                continue
        # ---- re-basing: an early plateau in the block, well below the
        # eventual peak, lasting a while and internally flat (a slow
        # rise's pseudo-plateau is not flat), becomes the new reference
        rebased = False
        for j in range(i, k):
            sj = segs[j]
            lasting = (t[sj.b] - t[sj.a] >= 7.0) or (sj.b - sj.a + 1 >= 10)
            third = max(1, (sj.b - sj.a + 1) // 3)
            flat = (median(smooth[sj.b - third + 1:sj.b + 1])
                    - median(smooth[sj.a:sj.a + third])) < 0.05
            # the level must persist: it spans >= 10 days itself or the
            # next block segment sits at about the same level -- a slow
            # climb's segments do neither (the next one is higher)
            persists = (t[sj.b] - t[sj.a] >= 10.0) or (
                j + 1 <= k and abs(segs[j + 1].level - sj.level) <= 0.06)
            if lasting and flat and persists \
                    and (sj.level - ref) < 0.32 * (peak - ref):
                ref = sj.level
                i = j + 1
                rebased = True
                break
        if rebased:
            continue
        # ---- the departure persists: it is the change ------------------
        b_idx = boundary(i)
        post_n = m - b_idx
        post_span = t[-1] - t[b_idx]
        if post_n <= 5:
            # rule C: a short elevated tail at the very end
            return "insufficient_data", None
        if post_n >= 7 and post_span >= 14.0 and pre_ok(b_idx):
            lbl = shape_label(lg, t, b_idx, ref)
            b2 = b_idx
            if lbl == "sustained_rise":
                # date the rise from where the smoothed level leaves the
                # reference, not from where the segmentation cut lagged;
                # stop at a hump (walking back up means the climb has
                # not started yet)
                while b2 > 1 and smooth[b2 - 1] > ref + 0.05 \
                        and smooth[b2 - 1] <= smooth[b2] + 0.04 \
                        and t[b_idx] - t[b2 - 1] <= 25.0:
                    b2 -= 1
            else:
                # a step: if the first departure segment mixes pre-change
                # readings with the jump (a step across an inactive gap
                # segments that way), advance to the first reading that
                # is most of the way to the plateau
                post_med = median(lg[b_idx:])
                half = ref + 0.5 * (post_med - ref)
                b3 = b_idx
                while b3 < segs[k].b and lg[b3] < half \
                        and b3 - b_idx < 4:
                    b3 += 1
                if lg[b3] >= half:
                    b2 = b3
                # walk back only while the level is already most of the
                # way up (the jump itself, not a preceding creep); the
                # plateau level is the post-change median, robust to a
                # noisy final segment
                thr = ref + 0.6 * (post_med - ref)
                while b2 > 1 and smooth[b2 - 1] > thr \
                        and t[b_idx] - t[b2 - 1] <= 6.0:
                    b2 -= 1
            return lbl, b2
        if post_n >= 7 and post_span >= 7.0 and pre_ok(b_idx) \
                and (peak - ref) >= 2.0 * DEP:
            return shape_label(lg, t, b_idx, ref), b_idx
        if not reaches_end:
            # a gated mid-series block that still cannot confirm is
            # skipped like an excursion, not a verdict: the real
            # change may come later
            i = k + 2
            continue
        # ambiguous zone between rule C and confirmation
        return "insufficient_data", None

    return None


def tail_rule_c(lg, t):
    """Brief rule C, fallback form: a clear upward departure only at
    the very end -- the final run of 2-5 elevated active readings,
    too close to the end to judge -- that the segmentation merged
    into the last baseline segment so the walk never saw it. The
    departure must not be a return to an earlier high regime."""
    m = len(lg)
    if m < 17:
        return False
    base = median(lg[:m - 5])
    run = 0
    j = m - 1
    while j >= 0 and lg[j] >= base + 0.10:
        run += 1
        j -= 1
    if not (2 <= run <= 5):
        return False
    tail = lg[m - run:]
    if median(tail) - base < 0.22 or min(tail) - base < 0.12:
        return False
    # the readings just before the tail sit at the base level
    if abs(median(lg[max(0, m - run - 5):m - run]) - base) > 0.08:
        return False
    # rule C time test: last active time minus the midpoint between
    # the last pre-departure and first elevated active times < 7 days
    mid = 0.5 * (t[m - run - 1] + t[m - run])
    if t[-1] - mid >= 7.0:
        return False
    earlier = sorted(lg[:m - run])
    if median(tail) <= median(earlier[-5:]) + 0.02:
        return False
    return True


def classify(timestamps, values):
    n = len(timestamps)
    if n == 0 or len(values) != n:
        return "insufficient_data", None

    # --- active readings: drop the low inactive (floor) readings --------
    cut = floor_threshold(values)
    if cut is None:
        act = list(range(n))
    else:
        act = [i for i in range(n) if values[i] > cut]
    m = len(act)
    if m < 15:
        return "insufficient_data", None
    t = [timestamps[i] for i in act]
    v = [values[i] for i in act]
    if t[-1] - t[0] < 14.0:
        return "insufficient_data", None

    lg = [math.log(x) if x > 0 else -30.0 for x in v]
    diffs = [abs(lg[i + 1] - lg[i]) for i in range(m - 1)]
    sigma = 1.4826 * median(diffs) / math.sqrt(2.0) if diffs else 0.0
    band = max(0.05, 0.45 * sigma)

    def onset_at(b):
        if b is None:
            return None
        if b <= 0:
            return t[0]
        return 0.5 * (t[b - 1] + t[b])

    smooth = rolling_median(lg, 7 if m >= 7 else (5 if m >= 5 else 3))
    segs = build_segments(lg, smooth, band)
    if segs:
        res = walk_segments(segs, lg, smooth, t)
        if res is not None:
            return res[0], onset_at(res[1])
    # second chance at a finer scale: narrow spikes the main smoothing
    # hides; only a spike verdict is accepted from this pass
    if m >= 5:
        smooth5 = rolling_median(lg, 5)
        segs5 = build_segments(lg, smooth5, band)
        if segs5:
            res = walk_segments(segs5, lg, smooth5, t)
            if res is not None and res[0] == "spike_recovery":
                return res[0], onset_at(res[1])
    if tail_rule_c(lg, t):
        return "insufficient_data", None
    return "no_change", None


def solve_case(data):
    try:
        ts = [float(x) for x in data["timestamps"]]
        vs = [float(x) for x in data["values"]]
    except Exception:
        return "insufficient_data", None
    if len(ts) != len(vs) or not ts:
        return "insufficient_data", None
    label, onset = classify(ts, vs)
    if label in CHANGE_LABELS:
        if onset is None or not math.isfinite(onset):
            onset = ts[0]
        onset = min(max(onset, ts[0]), ts[-1])
    else:
        onset = None
    return label, onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if not os.path.isdir(in_dir) and os.path.isdir("input"):
        in_dir = "input"
    if not os.path.isdir(out_dir):
        try:
            os.makedirs(out_dir, exist_ok=True)
        except Exception:
            pass
    try:
        names = sorted(os.listdir(in_dir))
    except Exception:
        return 0
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        try:
            with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
                data = json.loads(f.read())
        except Exception:
            data = {}
        label, onset = solve_case(data)
        line = json.dumps({"label": label, "onset_time": onset})
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(line + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
