"""Vibration trend classification and onset estimation.

Reads one JSON line holding ``timestamps`` and ``values`` from the single
``.in`` file in ``MAKEFUN_INPUT_DIR`` and writes ``{"label", "onset_time"}``
as one JSON line to the matching ``.out`` file in ``MAKEFUN_OUTPUT_DIR``.

Method, in short:

* Low floor readings logged while the machine is inactive form a tight
  cluster hugging the global minimum, far below the active level.  They are
  set aside first; every count and span in the brief's rules A/B/C is taken
  over the remaining *active* readings (glitches during active periods stay
  in, as the brief requires).
* The active series is analysed in log space (the noise and the changes are
  multiplicative) after a short rolling-median smooth, which shrugs off
  isolated glitches, heavy tails and short cycles.
* Changes are read from *runs* of the smoothed series above a departure
  threshold: the run that reaches the end gives a step or a rise, the
  tallest run that later falls back gives a spike.  Onset is the start of
  the relevant run, walked back over a strictly falling shoulder so ramps
  are dated at their start, and reported inside the bracketing interval.
"""

import json
import math
import os
import sys


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    mid = n // 2
    if n % 2:
        return s[mid]
    return 0.5 * (s[mid - 1] + s[mid])


def rolling_median(xs, half):
    """Centred rolling median with window ``2*half + 1`` (shrinks at edges)."""
    n = len(xs)
    out = [0.0] * n
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out[i] = median(xs[lo:hi])
    return out


def split_floor(t, v):
    """Separate low inactive (floor) readings from active readings.

    The floor cluster is the set of readings within a small factor of the
    global minimum.  It only counts as floor when the rest of the series
    lives clearly above it; otherwise every reading is active.
    """
    vmin = min(v)
    cap = vmin * 2.5
    low = [x for x in v if x <= cap]
    rest = [x for x in v if x > cap]
    if not rest or not low or len(low) == len(v):
        return list(t), list(v)
    # The active group must be a real population, not a lone high glitch
    # sitting above an otherwise uniform series.
    if len(rest) < max(6, 0.15 * len(v)):
        return list(t), list(v)
    if median(rest) > 2.0 * max(low):
        keep = [i for i, x in enumerate(v) if x > cap]
        return [t[i] for i in keep], [v[i] for i in keep]
    return list(t), list(v)


def segments_above(t, s, thr, gap_break, lo_thr=None):
    """Segments where ``s`` exceeds ``thr``, merging neighbours separated
    by a few points that stay above ``lo_thr`` and breaking at long
    sampling gaps.  Returns a list of (start, end_exclusive, peak_index)."""
    n = len(s)
    raw = []
    i = 0
    while i < n:
        if s[i] > thr:
            j = i
            peak = i
            while j < n and s[j] > thr:
                if s[j] > s[peak]:
                    peak = j
                if j + 1 < n and t[j + 1] - t[j] > gap_break:
                    j += 1
                    break
                j += 1
            raw.append([i, j, peak])
            i = j
        else:
            i += 1
    merged = []
    for seg in raw:
        if merged:
            prev = merged[-1]
            gap_idx = seg[0] - prev[1]
            gap_time = t[seg[0]] - t[prev[1] - 1]
            gap_low = min(s[prev[1]:seg[0]]) if gap_idx > 0 else thr
            if (gap_idx <= 4 and gap_time <= gap_break
                    and (lo_thr is None or gap_low > lo_thr)):
                prev[1] = seg[1]
                if s[seg[2]] > s[prev[2]]:
                    prev[2] = seg[2]
                continue
        merged.append(seg)
    return [(a, b, c) for a, b, c in merged]


def walk_back(s, base, j):
    """Move a departure start back over its shoulder (a ramp or the slow
    foot of a rise): step back while the previous point still sits above
    the baseline and the series keeps descending toward it, stopping at a
    flat stretch (that is baseline, not shoulder)."""
    steps = 0
    flat = 0
    while (j > 0 and steps < 60 and s[j - 1] > base + math.log(1.03)
           and s[j - 1] <= s[j] + 0.02):
        if s[j - 1] >= s[j] - 0.005:
            flat += 1
            if flat >= 3:
                break
        else:
            flat = 0
        j -= 1
        steps += 1
    return j


def onset_time(t, j):
    """A time inside the bracket around a departure whose first departed
    active index is ``j``: the midpoint of the bracketing interval."""
    if j <= 0:
        return t[0]
    return 0.5 * (t[j - 1] + t[j])


def classify(t_all, v_all):
    t, v = split_floor(t_all, v_all)
    n = len(t)
    # Rule A: fewer than 15 active readings.
    if n < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days.
    if t[-1] - t[0] < 14.0:
        return "insufficient_data", None

    lv = [math.log(x) for x in v]
    s = rolling_median(lv, 2)    # levels: robust five-point smooth
    s3 = rolling_median(lv, 1)   # segmentation: lighter three-point smooth

    p = max(6, min(15, n // 5))
    base = median(s[:p])
    tail = median(s[-max(5, min(12, n // 4)):])
    end_ratio = math.exp(tail - base)
    peak_i = max(range(n), key=lambda i: s[i])
    peak_ratio = math.exp(s[peak_i] - base)

    # Departure threshold: a fixed multiplicative step, widened when the
    # series' own point-to-point scatter (robust MAD) demands it.
    resid = [abs(lv[i] - s[i]) for i in range(n)]
    sigma = 1.4826 * median(resid)
    thr_off = min(math.log(1.35), max(math.log(1.11), 1.6 * sigma))
    hi_thr = base + thr_off
    gaps = sorted(t[i + 1] - t[i] for i in range(n - 1))
    med_gap = gaps[len(gaps) // 2] if gaps else 0.0
    gap_break = max(14.0, 10.0 * med_gap)
    runs = segments_above(t, s3, hi_thr, gap_break, base + 0.4 * thr_off)

    # --- Rule C: a clear upward departure only at the very end ----------
    # Count elevated tail readings on the raw active values (a lone glitch
    # does not count), but take both times from the full active timestamps.
    raw_thr = base + math.log(1.22)
    last_base = -1
    for i in range(n):
        if lv[i] <= raw_thr:
            last_base = i
    tail_idx = list(range(last_base + 1, n))
    if 0 < len(tail_idx) <= 7 and last_base >= 5:
        elev = []
        for pos, i in enumerate(tail_idx):
            lone = (pos == 0 or lv[tail_idx[pos - 1]] <= raw_thr) and \
                   (pos == len(tail_idx) - 1 or lv[tail_idx[pos + 1]] <= raw_thr)
            if not lone:
                elev.append(i)
        if 2 <= len(elev) <= 5:
            first_e = elev[0]
            midpoint = 0.5 * (t[first_e - 1] + t[first_e]) if first_e > 0 else t[first_e]
            earlier_high = sum(1 for i in range(first_e - 1) if lv[i] > raw_thr)
            if t[-1] - midpoint < 7.0 and earlier_high < 6:
                return "insufficient_data", None

    # --- Spike: tallest run falls at least halfway back ------------------
    # Checked before the lasting-change branch when the peak towers over
    # the final level, so a spike that recovers only "mostly" (final level
    # still somewhat up) is not mistaken for a step.
    if runs and peak_ratio >= 1.32:
        start, end, pk = max(runs, key=lambda r: s3[r[2]])
        if s3[pk] >= s3[peak_i] - 0.05:
            # The spike proper is the part of the run at least halfway (in
            # log space) from the baseline to the peak; the recovery level
            # may itself sit above the departure threshold.
            half_thr = base + 0.5 * (s3[pk] - base)
            seg = [i for i in range(start, end) if s3[i] > half_thr]
            if seg:
                after = median(s[seg[-1] + 1:seg[-1] + 13]) if seg[-1] + 1 < n else None
                towering = peak_ratio >= 1.35 * max(end_ratio, 1.0)
                recovered = after is not None and after <= half_thr
                if towering and recovered and len(seg) >= 3 \
                        and t[seg[-1]] - t[seg[0]] >= 1.5:
                    # Restart transient: the elevation starts the series or
                    # follows a long gap and only decays -> not a change.
                    gap_before = t[seg[0]] - t[seg[0] - 1] if seg[0] > 0 else 0.0
                    decaying = all(s3[seg[k + 1]] <= s3[seg[k]] + 0.03
                                   for k in range(len(seg) - 1))
                    if (seg[0] <= 4 or gap_before > max(7.0, 6 * med_gap)) and decaying:
                        return "no_change", None
                    j = walk_back(s3, base, seg[0])
                    if j >= 4:
                        return "spike_recovery", onset_time(t, j)

    # --- A lasting change through the end: step or sustained rise -------
    if end_ratio >= 1.16 and runs:
        start, end, pk = runs[-1]
        if end >= n - 1:
            # The segment may open with a bounded block at a similar level;
            # the true departure is the segment's last early local minimum,
            # after which the series climbs away for good.
            j = start
            climb = max(0.08, 0.7 * thr_off)
            foot_cap = base + 0.35 * (tail - base)
            if s3[start] <= foot_cap:
                for m in range(start, min(end - 1, start + 12)):
                    left_ok = m == start or s3[m] <= s3[m - 1]
                    ahead = median(s3[m + 3:m + 8]) if m + 3 < n else 0.0
                    climbs = ahead - s3[m] >= climb
                    if left_ok and s3[m] <= s3[m + 1] and climbs and s3[m] <= foot_cap:
                        j = m + 1
            j = walk_back(s3, base, j)
            if j >= 4 and n - j >= 4:
                post = s[j:]
                q = max(1, len(post) // 4)
                early = median(post[:q])
                q3 = median(post[2 * q:3 * q]) if len(post) >= 8 else median(post[len(post) // 2:])
                late = median(post[-q:])
                # Rising through the end: the level is still climbing in
                # the final quarter.  A ramp step, by contrast, has already
                # settled: its third and fourth quarters sit at one level.
                is_rise = (math.exp(late - early) >= 1.15
                           and math.exp(late - q3) >= 1.03
                           and q3 >= early)
                if not is_rise:
                    # Rise that finished and plateaued before the end: the
                    # quarters above both sit on the plateau and look like
                    # a step.  Tell it apart by the climb itself: a step
                    # crosses the band between 15% and 85% of the total
                    # climb within a reading or two, while a rise spends
                    # several readings and several days inside the band,
                    # and no single step covers most of the climb.
                    delta = tail - base
                    if delta > 0:
                        lo_b = base + 0.15 * delta
                        hi_b = base + 0.85 * delta
                        band = [i for i in range(start, end)
                                if lo_b < s3[i] < hi_b]
                        jump_frac = 0.0
                        for i in range(start, end - 1):
                            jump_frac = max(jump_frac, s3[i + 1] - s3[i])
                        jump_frac = jump_frac / delta if delta else 0.0
                        # The climb must also dominate the post-onset
                        # span: a step with a slow transition reaches its
                        # plateau quickly and then sits there, while a
                        # rise spends a large share of the span climbing.
                        reach = 1.0
                        top = base + 0.9 * delta
                        for i2 in range(j, n):
                            if s[i2] >= top:
                                reach = (t[i2] - t[j]) / (t[-1] - t[j]) \
                                    if t[-1] > t[j] else 1.0
                                break
                        if (len(band) >= 3
                                and t[band[-1]] - t[band[0]] >= max(4.0, 2.0 * med_gap)
                                and jump_frac < 0.55
                                and reach >= 0.34
                                and math.exp(late - early) >= 1.15):
                            is_rise = True
                if is_rise:
                    onset = onset_time(t, j)
                    # Very slow rise: the threshold crossing lags the true
                    # foot.  When the segment still opens near the baseline,
                    # project the climb's trend line back to near the
                    # baseline to recover the foot.  The fit uses only the
                    # climb (up to 90% of the total rise), so a plateau
                    # after the climb cannot dilute the slope.
                    if s3[start] <= base + 1.5 * thr_off and len(post) >= 12:
                        climb_end = len(post)
                        top = base + 0.9 * (tail - base)
                        for i2, val in enumerate(post):
                            if val >= top:
                                climb_end = i2 + 1
                                break
                        fit = post[2:2 + max(6, min(climb_end, len(post) // 2))]
                        tt = t[j + 2:j + 2 + len(fit)]
                        mt = sum(tt) / len(tt)
                        my = sum(fit) / len(fit)
                        den = sum((a - mt) ** 2 for a in tt)
                        if den > 0:
                            slope = sum((a - mt) * (b - my)
                                        for a, b in zip(tt, fit)) / den
                            if slope > 1e-6:
                                cross = mt + (base - my) / slope
                                low = max(t[0], t[j] - 0.5 * (t[-1] - t[j]))
                                anchor = my + slope * (t[j] - mt)
                                if low <= cross < onset and abs(anchor - s[j]) <= 0.1:
                                    onset = cross
                    return "sustained_rise", onset
                return "step_stable", onset_time(t, j)

    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.loads(fh.readline())
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        try:
            label, onset = classify(t, v)
        except Exception:
            label, onset = "no_change", None
        out = {"label": label, "onset_time": onset}
        path = os.path.join(out_dir, name[:-3] + ".out")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")
        try:
            os.chmod(path, 0o644)
        except OSError:
            pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
