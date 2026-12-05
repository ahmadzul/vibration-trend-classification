"""Vibration Trend Classification and Onset Estimation.

Reads one JSON case ({timestamps, values}) per .in file from MAKEFUN_INPUT_DIR
and writes {label, onset_time} per .out file to MAKEFUN_OUTPUT_DIR.

Method: drop low inactive floor readings, drop isolated glitches, then decide
between insufficient_data (rules A/B/C of the brief), spike_recovery (a bounded
elevation that returns to the earlier baseline), a persistent change found by
a piecewise change-point scan in log space (step_stable vs sustained_rise by
the post-onset shape, onset refined to where the smoothed series departs from
the pre-change baseline), and no_change. Brief elevated bursts that decay back
to a consistent baseline (restart transients, step overshoots) are removed
before the scan. Pure standard library, deterministic.
"""

import bisect
import json
import math
import os

FLOOR_MAX = 0.21  # inactive periods log low floor readings (<= ~0.20 here)


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def split_active(t, v):
    """Separate active readings from low inactive floor readings."""
    above = [x for x in v if x > FLOOR_MAX]
    below = len(v) - len(above)
    if above and below >= 3:
        return [(tt, vv) for tt, vv in zip(t, v) if vv > FLOOR_MAX]
    return list(zip(t, v))


def drop_glitches(act):
    """Remove isolated readings far from their neighbours' median (log space)."""
    n = len(act)
    if n < 7:
        return act
    keep = []
    for i in range(n):
        lo = max(0, i - 3)
        hi = min(n, i + 4)
        neigh = [act[j][1] for j in range(lo, hi) if j != i]
        med = median(neigh)
        r = act[i][1] / med if med > 0 else 1.0
        if r > 3.2 or r < 1.0 / 3.2:
            continue  # isolated glitch
        keep.append(act[i])
    if len(keep) < 12:
        return act
    return keep


def find_spike(s):
    """A genuine multi-reading, multi-day elevation that recovers toward the
    earlier baseline. Runs are built on a shoulder threshold so one softer
    reading inside the elevation does not split it. A short run that only
    decays from its first reading is a restart transient, not a spike.
    Returns the onset time or None."""
    n = len(s)
    if n < 16:
        return None
    base_all = median([vv for _, vv in s])
    core = 1.45 * base_all
    shoulder = 1.20 * base_all
    i = 0
    while i < n:
        if s[i][1] >= shoulder:
            j = i
            while j + 1 < n and s[j + 1][1] >= shoulder:
                j += 1
            # cheap scalar checks first; slices (bounded) only at the end
            n_core = 0
            peak = 0.0
            for kk in range(i, j + 1):
                vv = s[kk][1]
                if vv >= core:
                    n_core += 1
                if vv > peak:
                    peak = vv
            decays_only = (
                j - i + 1 <= 6
                and s[i][1] >= peak * 0.98
                and all(s[kk + 1][1] <= s[kk][1] * 1.10 for kk in range(i, j))
            )
            if (
                n_core >= 3
                and not decays_only
                and 1.0 <= s[j][0] - s[i][0] <= 30.0
                and peak >= 1.6 * base_all
                and i >= 6
                and s[i - 1][0] - s[0][0] >= 10.0
                and n - j - 1 >= 3
                and (j + 1 - i) + (n - j - 1) >= 7
                and s[-1][0] - s[i][0] >= 14.0
            ):
                pre_med = median([vv for _, vv in s[max(0, i - 80) : i]])
                post_med = median([vv for _, vv in s[j + 1 : j + 81]])
                end_med = median([vv for _, vv in s[n - 80 :]])
                # recovery: the readings after the spike and the end of the
                # series are back near the earlier baseline (a lasting rise
                # fails the end check)
                if post_med <= 1.35 * pre_med and end_med <= 1.35 * pre_med:
                    return s[i][0]
            i = j + 1
        else:
            i += 1
    return None


def drop_bursts(s):
    """Remove brief elevated bursts that decay back to the baseline that
    follows them (restart transients, step overshoots): a handful of readings
    well above the level the series settles at just after them. A cheap
    index-window pre-filter keeps this near-linear on long series."""
    n = len(s)
    if n < 16:
        return s
    times = [tt for tt, _ in s]
    removed = [False] * n
    i = 0
    while i < n:
        ti, vi = s[i]
        near = [vv for _, vv in s[i + 3 : i + 15]]
        if len(near) >= 3 and vi >= 1.40 * median(near):
            lo = bisect.bisect_right(times, ti + 3.0)
            hi = bisect.bisect_right(times, ti + 17.0)
            after = [vv for _, vv in s[max(lo, i + 2) : hi]]
            if len(after) >= 3:
                base = median(after)
                if vi >= 1.40 * base:
                    j = i + 1
                    while j < n and j - i <= 6 and s[j][1] > 1.25 * base:
                        j += 1
                    if i + 1 <= j <= i + 6 and j < n:
                        for k in range(i, j):
                            removed[k] = True
                        i = j
                        continue
        i += 1
    out = [a for a, r in zip(s, removed) if not r]
    return out if len(out) >= 13 else s


def scan_change(s):
    """Piecewise change-point scan in log space: constant pre segment, then a
    constant (step) or linear (rise) post segment. Returns (index, pre_med,
    post segment) of the best confirmed change, or None."""
    n = len(s)
    if n < 13:
        return None
    ts = [tt for tt, _ in s]
    ys = [math.log(vv) for _, vv in s]
    py = [0.0] * (n + 1)
    pyy = [0.0] * (n + 1)
    pt = [0.0] * (n + 1)
    ptt = [0.0] * (n + 1)
    pty = [0.0] * (n + 1)
    for i in range(n):
        py[i + 1] = py[i] + ys[i]
        pyy[i + 1] = pyy[i] + ys[i] * ys[i]
        pt[i + 1] = pt[i] + ts[i]
        ptt[i + 1] = ptt[i] + ts[i] * ts[i]
        pty[i + 1] = pty[i] + ts[i] * ys[i]

    def sse_const(a, b):
        m = b - a
        if m <= 0:
            return 0.0
        sy = py[b] - py[a]
        return (pyy[b] - pyy[a]) - sy * sy / m

    total = sse_const(0, n)
    if total <= 1e-12:
        return None
    gains = {}
    for k in range(6, n - 6):
        if ts[k - 1] - ts[0] < 10.0:
            continue
        if ts[-1] - ts[k] < 14.0:
            continue
        # pre segment: constant fit (segment starts at 0)
        sy = py[k]
        sse = pyy[k] - sy * sy / k
        # post segment: constant fit
        m = n - k
        sy2 = py[n] - py[k]
        sse_post = (pyy[n] - pyy[k]) - sy2 * sy2 / m
        # post segment: linear fit, when it beats the constant fit
        if m >= 3:
            st = pt[n] - pt[k]
            stt = (ptt[n] - ptt[k]) - st * st / m
            if stt > 1e-12:
                sty = (pty[n] - pty[k]) - st * sy2 / m
                r = sse_post - sty * sty / stt
                if 0.0 <= r < sse_post:
                    sse_post = r
        gains[k] = total - (sse + sse_post)
    if not gains:
        return None
    k_max = max(gains, key=gains.get)
    if gains[k_max] < 0.30 * total:
        return None
    # For a gradual rise the gain curve is nearly flat: walk right from the
    # peak while the gain stays within 0.5% of it (contiguous), so the
    # boundary lands where the departure becomes evident, not where noise
    # first stirs. For a sharp step the peak is narrow and this changes
    # nothing.
    k = k_max
    pre_med0 = median([vv for _, vv in s[:k_max]])
    while (
        k + 1 in gains
        and gains[k + 1] >= 0.995 * gains[k_max]
        and s[k][1] <= 1.30 * pre_med0
    ):
        k += 1
    pre_med = median([vv for _, vv in s[:k]])
    post = s[k:]
    post_med = median([vv for _, vv in post])
    tail = post[len(post) // 3 * 2 :] if len(post) >= 3 else post
    end_med = median([vv for _, vv in tail])
    if not (post_med >= 1.22 * pre_med or end_med >= 1.28 * pre_med):
        return None
    return k, pre_med, post


def elevated_suffix(s):
    """Length of the longest suffix (up to 12) whose readings all sit at
    least 1.35x above the median of everything before them. The base median
    is computed once against the longest possible suffix; moving one reading
    between the base set and the suffix barely moves it."""
    n = len(s)
    if n < 14:
        return 0
    base = median([vv for _, vv in s[: n - 12]])
    ln = 0
    while ln < 12 and n - ln - 1 >= 12 and s[n - ln - 1][1] >= 1.35 * base:
        ln += 1
    return ln


def rule_c(s, act_times):
    """Rule C: a clear upward departure only at the very end, with 2 to 5
    elevated readings and a short span. Returns the tail length if rule C
    applies, else 0."""
    n = len(s)
    ln = elevated_suffix(s)
    if not (2 <= ln <= 5):
        return 0
    tail = s[n - ln :]
    if (
        tail[-1][1] < tail[0][1]
        and n - ln - 1 >= 0
        and tail[0][0] - s[n - ln - 1][0] >= 7.0
    ):
        return 0  # decaying tail after a gap: restart transient
    pre_last = s[n - ln - 1][0] if n - ln >= 1 else act_times[0]
    pre_full = max((tt for tt in act_times if tt <= pre_last), default=act_times[0])
    mid = 0.5 * (pre_full + tail[0][0])
    return ln if (act_times[-1] - mid) < 7.0 else 0


def classify(t, v):
    act_all = split_active(t, v)
    # Rule A: fewer than 15 active readings
    if len(act_all) < 15:
        return "insufficient_data", None
    act_times = [tt for tt, _ in act_all]
    # Rule B: active span under 14 days
    if act_times[-1] - act_times[0] < 14.0:
        return "insufficient_data", None
    s = drop_glitches(act_all)
    onset = find_spike(s)
    if onset is not None:
        return "spike_recovery", onset
    s = drop_bursts(s)
    tail_ln = rule_c(s, act_times)
    if tail_ln:
        # A departure only at the very end: insufficient unless an earlier
        # change is confirmed on the series without the tail.
        found = scan_change(s[: len(s) - tail_ln])
        if found is None:
            return "insufficient_data", None
    else:
        found = scan_change(s)
    if found is not None:
        k, pre_med, post = found
        third = max(1, len(post) // 3)
        first_med = median([vv for _, vv in post[:third]])
        last_med = median([vv for _, vv in post[-third:]])
        is_rise = last_med >= 1.30 * first_med
        onset = 0.5 * (s[k - 1][0] + s[k][0])
        return ("sustained_rise" if is_rise else "step_stable"), onset
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        label, onset = "no_change", None
        try:
            with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
                data = json.loads(f.readline())
            t = [float(x) for x in data["timestamps"]]
            v = [float(x) for x in data["values"]]
            label, onset = classify(t, v)
            if onset is not None:
                onset = min(max(onset, t[0]), t[-1])
                onset = round(onset, 4)
        except Exception:
            label, onset = "no_change", None
        out = json.dumps({"label": label, "onset_time": onset})
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(out + "\n")


if __name__ == "__main__":
    main()
