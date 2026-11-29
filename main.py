#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads every .in file in MAKEFUN_INPUT_DIR (default /input) and writes the
matching .out file in MAKEFUN_OUTPUT_DIR (default /output) with the same
stem: {"label": ..., "onset_time": ...}.  Python 3.13, standard library only.

Method (all in log space, robust medians throughout):
  1. Drop low inactive "floor" readings (a tight cluster far below the
     typical level); the rest are the active readings, glitches included.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, means insufficient_data.
  3. Despike isolated single readings, then smooth with a centred
     sliding median (about ten days wide) to average daily/weekly cycles.
  4. A block contrast scan finds the strongest local level change; a
     change also shows as the end level rising above the early level.
     No significant upward change means no_change.
  5. Shape: a peak far above the end level with the end level back
     near the baseline means spike_recovery; otherwise a still-rising
     late slope means sustained_rise, a flat late level means
     step_stable.
  6. A departure confirmed only by 2-5 tail readings (rule C) or by
     fewer than 7 post-onset readings spanning under 14 days is
     insufficient_data, unless the tail already fell back to baseline
     (a transient), which is no_change.
  7. Onset is refined by a segmented fit over the whole series: a
     two-level fit with an optional short ramp (step), a
     constant-then-linear fit (rise), or the first sustained crossing
     (spike).
"""
import json
import math
import os
from bisect import bisect_left, insort
from statistics import median

SIG = 0.15          # log change worth calling a change (~16%)
MIN_ACTIVE = 15     # rule A
MIN_SPAN = 14.0     # rule B, days
MIN_POST = 7        # confirmed change: readings at/after onset
MIN_POST_SPAN = 14.0


def floor_mask(values):
    """True for active readings; low inactive floor readings are False."""
    n = len(values)
    if n == 0:
        return []
    srt = sorted(values)
    med = srt[n // 2] if n % 2 else 0.5 * (srt[n // 2 - 1] + srt[n // 2])
    k = max(1, n // 10)
    lo = median(srt[:k])
    if lo > 0 and lo < 0.4 * med:
        thr = math.sqrt(lo * med)
        return [v >= thr for v in values]
    return [True] * n


def despeckle(y):
    """Replace an isolated single reading far from both agreeing neighbours."""
    n = len(y)
    if n < 3:
        return list(y)
    out = list(y)
    jump = math.log(2.5)
    agree = math.log(1.25)
    for i in range(n):
        lo = y[i - 1] if i > 0 else y[i]
        hi = y[i + 1] if i < n - 1 else y[i]
        if abs(lo - hi) < agree and abs(y[i] - 0.5 * (lo + hi)) > jump:
            out[i] = 0.5 * (lo + hi)
    return out


def smooth(y, h):
    """Centred sliding median, half-width h points."""
    n = len(y)
    out = [0.0] * n
    win = []
    for j in range(0, min(n, h + 1)):
        insort(win, y[j])
    for i in range(n):
        m = len(win)
        out[i] = win[m // 2] if m % 2 else 0.5 * (win[m // 2 - 1] + win[m // 2])
        r = i - h
        if r >= 0:
            del win[bisect_left(win, y[r])]
        a = i + h + 1
        if a < n:
            insort(win, y[a])
    return out


def first_crossing(s, thr, start=0):
    """First index >= start where s stays above thr for the next readings."""
    n = len(s)
    for i in range(start, n):
        if s[i] > thr:
            ok = True
            for j in range(i + 1, min(n, i + 3)):
                if s[j] <= thr:
                    ok = False
                    break
            if ok:
                return i
    return None


def _subsample(ts, ys, cap):
    n = len(ts)
    if n <= cap:
        return ts, ys
    step = (n + cap - 1) // cap
    return ts[::step], ys[::step]


def _step_err(ts, ys, t0, r):
    pre = [y for t, y in zip(ts, ys) if t < t0]
    post = [y for t, y in zip(ts, ys) if t > t0 + r]
    if len(pre) < 3 or len(post) < 3:
        return None
    a = median(pre)
    b = median(post)
    err = 0.0
    for t, y in zip(ts, ys):
        if t < t0:
            pred = a
        elif r > 0 and t <= t0 + r:
            pred = a + (b - a) * (t - t0) / r
        else:
            pred = b
        err += abs(y - pred)
    return err, a, b


def fit_step(ts, ys):
    """Best two-level fit, ramp in {0,1,2,4,8,12} days; returns (t0, a, b, err).

    A ramp must earn its keep (30% less error): otherwise a long ramp
    would start the transition early just to absorb a slow pre-creep.
    """
    best0 = None  # (err, t0, a, b) with a hard step
    bestr = None  # (err, t0, a, b) with a ramp
    for t0 in ts:
        for r in (0, 1, 2, 4, 8, 12):
            got = _step_err(ts, ys, t0, r)
            if got is None:
                continue
            err, a, b = got
            if r == 0:
                if best0 is None or err < best0[0]:
                    best0 = (err, t0, a, b)
            elif bestr is None or err < bestr[0]:
                bestr = (err, t0, a, b)
    if best0 is None:
        return None
    if bestr is not None and bestr[0] < 0.7 * best0[0]:
        return (bestr[1], bestr[2], bestr[3], bestr[0])
    return (best0[1], best0[2], best0[3], best0[0])


def first_sustained(s, t, thr):
    """First index where s crosses thr and stays up.

    Three readings in a row above thr, then the median over the window
    7-21 days after the crossing must also stay above thr.  A single
    point a week on is not enough: a 7-day operating cycle is back at
    the same phase a week later and would pass it, and a 14-day
    median can be skewed when the first readings cluster in one
    phase.  (A spike fails this on purpose: it recovers, so spikes
    use first_crossing instead.)
    """
    n = len(s)
    for i in range(n):
        if s[i] > thr:
            ok = True
            for j in range(i + 1, min(n, i + 3)):
                if s[j] <= thr:
                    ok = False
                    break
            if not ok:
                continue
            after = [s[j] for j in range(i, n) if t[i] + 7.0 <= t[j] <= t[i] + 21.0]
            if not after:
                after = s[i:]
            if median(after) > thr:
                return i
    return None


def _rise_err(ts, vs, t0):
    """Constant-then-linear fit in RAW space; error returned in log space.

    A rise is linear in amplitude, so fitting it in raw space pins the
    kink far better than a log fit, where a concave rise lets the line
    absorb a slow pre-onset creep and start too early.
    """
    pre = [v for t, v in zip(ts, vs) if t < t0]
    post = [(t, v) for t, v in zip(ts, vs) if t >= t0]
    if len(pre) < 3 or len(post) < 5:
        return None
    a = median(pre)
    num = sum((v - a) * (t - t0) for t, v in post)
    den = sum((t - t0) ** 2 for t, v in post)
    m = max(0.0, num / den) if den > 0 else 0.0
    la = math.log(a) if a > 0 else 0.0
    err = 0.0
    for t, v in zip(ts, vs):
        if t < t0:
            err += abs(math.log(v) - la) if v > 0 else 1.0
        else:
            pred = a + m * (t - t0)
            err += abs(math.log(v) - math.log(pred)) if v > 0 and pred > 0 else 1.0
    return err


def fit_rise(ts, vs):
    """Best constant-then-linear kink (raw space); returns (t0, err)."""
    best = None
    for t0 in ts:
        err = _rise_err(ts, vs, t0)
        if err is None:
            continue
        if best is None or err < best[1]:
            best = (t0, err)
    return best


def analyse(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    act = floor_mask(v)
    ta = [t[i] for i in range(n) if act[i]]
    va = [v[i] for i in range(n) if act[i]]
    na = len(ta)
    if na < MIN_ACTIVE:
        return "insufficient_data", None
    if ta[-1] - ta[0] < MIN_SPAN:
        return "insufficient_data", None
    y = despeckle([math.log(x) for x in va])
    diffs = sorted(ta[i + 1] - ta[i] for i in range(na - 1))
    dt = diffs[len(diffs) // 2] if diffs else 1.0
    h = max(3, min(250, int(round(5.0 / dt)))) if dt > 0 else 3
    s = smooth(y, h)
    # Levels from wide windows, so a cycle phase at either end cannot
    # fake a drift: first quarter vs last fifth.
    m0 = max(6, na // 4)
    m1 = max(6, na // 5)
    b0e = median(s[:m0])
    b1g = median(s[-m1:])
    peak = max(s)
    # Block contrast scan on the SMOOTHED series (a two-reading dip must
    # not fake a change): strongest local level change, 3 blocks a side.
    nb = min(24, max(8, na // 4))
    bs = na // nb
    blocks = []
    for b in range(nb):
        lo = b * bs
        hi = na if b == nb - 1 else (b + 1) * bs
        blocks.append((ta[lo], median(s[lo:hi])))
    best_c = 0.0
    best_j = None
    for j in range(1, nb):
        pre = median([blocks[k][1] for k in range(max(0, j - 3), j)])
        post = median([blocks[k][1] for k in range(j, min(nb, j + 3))])
        c = post - pre
        if c > best_c:
            best_c = c
            best_j = j
    # Robust spread of the early baseline (cycles and noise live here).
    mad = median([abs(x - b0e) for x in s[:m0]]) if m0 >= 3 else 0.02
    sig_n = max(1.4826 * mad, 0.02)
    # A narrow spike (a few days) is diluted by the block contrast
    # (its blocks are outvoted by baseline blocks) and the end is back
    # at the baseline, so catch it with the strongest 7-day window
    # median: a genuine multi-day elevation fills a whole week, while
    # a brief transient or a cycle does not.  The bar is 2x SIG: a
    # drift plus a high cycle phase can push a window median past
    # one SIG.
    wts, wys = _subsample(ta, s, 300)
    win_max = b0e
    for i in range(len(wts)):
        vals = [wys[j] for j in range(i, len(wts)) if wts[j] <= wts[i] + 7.0]
        if len(vals) >= 3:
            win_max = max(win_max, median(vals))
    if (best_c < SIG and b1g - b0e < SIG
            and max(s[-3:]) - b0e < max(SIG, 2.5 * sig_n)
            and win_max - b0e < 2.0 * SIG):
        return "no_change", None
    # Departure crossings: a sustained one past 5% of the end-level
    # change (earliest departure, used only by the confirmation check),
    # one past 10% (rise onset anchor) and one past 15% (step onset
    # anchor: the 10% line is tripped by a slow pre-creep before a
    # step, as in dev-4; the 5% line by a small baseline level shift,
    # as in dev-1), and one past 25% of the peak elevation (spike).
    # Each threshold also sits at least ~1.5-2 robust sigmas above the
    # early baseline, so an operating cycle cannot trip it.
    thr = b0e + max(0.05 * (b1g - b0e), 1.5 * sig_n)
    td = first_sustained(s, ta, thr)
    td10 = first_sustained(s, ta, b0e + max(0.10 * (b1g - b0e), 1.5 * sig_n))
    td15 = first_sustained(s, ta, b0e + max(0.15 * (b1g - b0e), 2.0 * sig_n))
    thr_spike = b0e + max(0.25 * (peak - b0e), 2.0 * sig_n)
    td_spike = first_crossing(s, thr_spike)
    # Spike: a peak far above the end level, with the end back near the
    # baseline.  Otherwise the step and rise models compete on their
    # fit error; a close call goes to the late slope.  Onsets average
    # a threshold crossing with the fit kink: the fit alone starts a
    # concave rise too early and a long ramp too late, while a crossing
    # alone is fooled by a pre-creep; their average is inside the
    # tolerance on both.
    b0s = median(s[:td_spike]) if td_spike is not None and td_spike >= 3 else b0e
    if (td_spike is not None
            and peak - b1g > max(0.20, 0.4 * (peak - b0s))
            and b1g - b0s < 0.5 * (peak - b0s)):
        label = "spike_recovery"
        onset = ta[td_spike]
        onset_idx = td_spike
    else:
        if td is None:
            return "no_change", None
        fts, fys = _subsample(ta, y, 120)
        # raw values on the same subsample as the log fit
        step = max(1, (na + 119) // 120)
        fvs = va[::step]
        step_fit = fit_step(fts, fys)
        rise_fit = fit_rise(fts, fvs)

        def _avg(cross_idx, fit_t0):
            base = ta[cross_idx] if cross_idx is not None else fit_t0
            return 0.5 * (base + fit_t0)

        label = None
        onset = ta[td]
        # Late slope: is the last part still rising?  A step is a flat
        # plateau; an accelerating rise keeps climbing to the end, and
        # a two-level step fit can beat the linear fit on it, so a
        # strong late slope overrides a step verdict.
        q70 = s[int(na * 0.70):int(na * 0.85)]
        q85 = s[int(na * 0.85):]
        late = median(q85) - median(q70) if q70 and q85 else 0.0
        if step_fit is not None and rise_fit is not None:
            if step_fit[3] < 0.9 * rise_fit[1]:
                label = "step_stable"
                onset = _avg(td15, step_fit[0])
            elif rise_fit[1] < 0.9 * step_fit[3]:
                label = "sustained_rise"
                onset = _avg(td10, rise_fit[0])
        if label is None:
            # Tiebreak: is the last part still rising?
            if late > SIG:
                label = "sustained_rise"
                onset = _avg(td10, rise_fit[0]) if rise_fit is not None else ta[td]
            else:
                label = "step_stable"
                onset = _avg(td15, step_fit[0]) if step_fit is not None else ta[td]
        elif label == "step_stable" and late > SIG:
            label = "sustained_rise"
            onset = _avg(td10, rise_fit[0]) if rise_fit is not None else onset
        onset_idx = td
        for i in range(na):
            if ta[i] >= onset:
                onset_idx = min(onset_idx, i)
                break
    # Confirmation: enough readings after onset, spanning enough time.
    # Use the earliest plausible onset, so a slightly late crossing
    # cannot reject a confirmed change.
    post_count = na - onset_idx
    post_span = ta[-1] - ta[onset_idx]
    if post_count < MIN_POST or post_span < MIN_POST_SPAN:
        b0 = median(s[:onset_idx]) if onset_idx >= 3 else b0e
        tail = median(s[-3:])
        mad = median([abs(x - b0) for x in s[:max(6, onset_idx)]]) if onset_idx >= 6 else 0.02
        sig = max(1.4826 * mad, 0.02)
        if tail > b0 + max(2.0 * sig, 0.06):
            return "insufficient_data", None
        return "no_change", None
    if onset < ta[0]:
        onset = ta[0]
    if onset > ta[-1]:
        onset = ta[-1]
    return label, onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        label, onset = analyse(data["timestamps"], data["values"])
        ans = {"label": label, "onset_time": None if onset is None else round(float(onset), 4)}
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(ans) + "\n")


if __name__ == "__main__":
    main()
