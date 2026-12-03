"""Vibration Trend Classification and Onset Estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input):
  {"timestamps": [...elapsed days...], "values": [...positive amplitudes...]}
Writes one JSON line per case to MAKEFUN_OUTPUT_DIR (default /output):
  {"label": <one of the five labels>, "onset_time": <number or null>}

Method (stdlib only, scale-free, robust):
  1. Split readings into active vs inactive-floor readings. Floor readings are
     near-zero relative to the series' own scale (below 20% of the 90th
     percentile); isolated low dips inside an active span still count as
     active readings for the data-sufficiency rules.
  2. Rules A/B: fewer than 15 active readings, or an active span under 14
     days, means insufficient_data.
  3. Spike first: a multi-reading, multi-day elevation (3-point rolling
     median above baseline) followed by a return toward baseline is a
     spike_recovery; a step or a rise never recovers, a restart transient is
     too brief to qualify.
  4. Otherwise a level change is confirmed by a bin-median split search, and
     its onset is refined by a forward scan: the first reading whose next
     five readings stay above baseline x1.3 and whose readings a few steps
     later are still above it. The scan threshold is set from the baseline's
     own variability, so pre-onset drift and brief transients do not trigger;
     a relaxed second pass catches small steps.
  5. Shape: if the post-onset segment keeps climbing (last quarter above the
     middle quarter) it is a sustained_rise; a flat post-onset segment is a
     step_stable. A departure confined to the last few readings with too
     little post-onset evidence is insufficient_data (rule C territory);
     anything else flat is no_change.
"""

import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")

# --- small robust helpers -------------------------------------------------

def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def mad(xs, center=None):
    if not xs:
        return 0.0
    c = median(xs) if center is None else center
    return median([abs(x - c) for x in xs])


def percentile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    i = min(len(s) - 1, max(0, int(q * len(s))))
    return s[i]


def safe_log(v):
    return math.log(v if v > 1e-12 else 1e-12)


# --- active / inactive separation ------------------------------------------

def split_active(t, v):
    """Return (core_t, core_v, counted_t).

    core: readings clearly above the inactive floor (value stats use these).
    counted: core plus isolated low dips inside an active span (rule A/B
    counts use these; a run of 3+ low readings is a real inactive period).

    A floor reading is identified LOCALLY, not against the series' top
    values: a reading more than ~3.3x below the 90th percentile of the
    readings just before it is floor (glitches, inactive stretches). A
    global threshold would eat a genuine low baseline in a rising series.
    Leading/trailing runs far below the series' dominant level are floor
    too (an inactive stretch at either end).
    """
    n = len(v)
    if n == 0:
        return [], [], []
    y = [safe_log(x) for x in v]
    floor = [False] * n
    for _ in range(2):  # two passes peel long floor runs from the front
        for i in range(n):
            if floor[i]:
                continue
            prev = [y[j] for j in range(max(0, i - 11), i) if not floor[j]]
            if len(prev) < 3:
                continue
            if y[i] < percentile(prev, 0.90) - 1.2:
                floor[i] = True
    top = sorted(v)[n // 2:]
    thr = median(top) / 5.0
    i = 0
    while i < n and v[i] <= thr:
        floor[i] = True
        i += 1
    i = n - 1
    while i >= 0 and v[i] <= thr:
        floor[i] = True
        i -= 1
    core = [not floor[i] for i in range(n)]
    if sum(core) < 15:
        # Degenerate scale: treat everything as active rather than starve.
        return list(t), list(v), list(t)
    core_t = [t[i] for i in range(n) if core[i]]
    core_v = [v[i] for i in range(n) if core[i]]
    # Fill short low runs (glitches) for the sufficiency counts.
    counted = list(core)
    i = 0
    while i < n:
        if not core[i]:
            j = i
            while j < n and not core[j]:
                j += 1
            run = j - i
            if run <= 2 and i > 0 and j < n:
                for k in range(i, j):
                    counted[k] = True
            i = j
        else:
            i += 1
    counted_t = [t[i] for i in range(n) if counted[i]]
    return core_t, core_v, counted_t


# --- spike detection --------------------------------------------------------

def detect_spike(t, y):
    """Find a genuine elevation followed by recovery.

    t, y: active readings (time, log value). Returns the onset time or None.
    """
    n = len(t)
    if n < 15:
        return None
    k = max(8, n // 5)
    base = median(y[:k])
    scale = mad(y[:k], base)
    elev = base + max(0.35, 2.0 * scale)
    # 3-point rolling median, elevated where it clears the elevation level.
    smooth = []
    for i in range(n):
        lo = max(0, i - 1)
        hi = min(n, i + 2)
        smooth.append(median(y[lo:hi]))
    flag = [s > elev for s in smooth]
    i = 0
    while i < n:
        if not flag[i]:
            i += 1
            continue
        j = i
        while j < n and flag[j]:
            j += 1
        # run [i, j): needs 4+ readings spanning 2+ days.
        if j - i >= 4 and t[j - 1] - t[i] >= 2.0:
            pre = y[:i]
            if len(pre) >= 6 and t[i - 1] - t[0] >= 10.0:
                # A spike must RETURN: the readings after the window sit
                # near this window's own pre-window baseline, and the
                # window itself stands clearly above that later level.
                # (A small step hovers just above baseline forever, so it
                # fails the second test and is not a spike.)
                post = y[j:j + 10]
                if len(post) >= 5:
                    pre_med = median(pre)
                    post_med = median(post)
                    win_med = median(y[i:j])
                    if (post_med <= pre_med + math.log(1.25)
                            and win_med >= post_med + math.log(1.4)):
                        return 0.5 * (t[i - 1] + t[i])
        i = j
    return None


# --- level-change gate (bin-median split search) ---------------------------

def split_shift(t, y):
    """Largest sustained level shift over all bin-median splits.

    Gate only: the split point itself is a poor onset estimate for a
    gradual rise, so only the shift magnitude is returned.
    """
    n = len(t)
    if n < 13:
        return 0.0
    nb = min(200, max(10, n // 10))
    per = max(1, n // nb)
    bins = [median(y[b:b + per]) for b in range(0, n, per)]
    nb = len(bins)
    best_shift = 0.0
    for j in range(3, nb - 2):
        pre = bins[:j]
        post = bins[j:]
        if len(pre) < 2 or len(post) < 2:
            continue
        shift = median(post) - median(pre)
        if shift > best_shift:
            best_shift = shift
    return best_shift


# --- onset refinement ------------------------------------------------------

def refine_onset(t, y, relaxed=False):
    """First sustained departure from the early baseline.

    Returns the onset time (midpoint of the bracketing gap) or None.
    The strict pass guards against pre-onset drift and brief transients;
    the relaxed pass (used only after the split gate already confirmed a
    change exists) catches small steps the strict threshold misses.
    (A flat-then-linear breakpoint fit was tried and rejected: on the dev
    examples it fires early on baseline drift, e.g. dev-1 at 26.7 and
    dev-4 at 20.4, while this scan gets all eight right.)
    """
    n = len(t)
    if n < 13:
        return None
    k = max(8, n // 5)
    base = median(y[:k])
    scale = mad(y[:k], base)
    if relaxed:
        thr = base + max(0.12, 1.5 * scale)
    else:
        thr = base + max(0.26, 3.0 * scale)
    for i in range(n):
        if i < 6 or t[i - 1] - t[0] < 10.0:
            continue
        nxt = y[i:i + 5]
        if len(nxt) < 3 or median(nxt) < thr:
            continue
        val = y[i + 2:i + 8]
        if len(val) < 3 or median(val) < thr:
            continue
        return 0.5 * (t[i - 1] + t[i])
    return None


def post_confirmed(t, onset):
    """Confirmation rule: >=7 readings at/after onset spanning >=14 days."""
    post = [x for x in t if x >= onset - 1e-9]
    return len(post) >= 7 and (post[-1] - post[0] >= 14.0 if post else False)


# --- main classification ----------------------------------------------------

def classify(timestamps, values):
    n = len(timestamps)
    if n < 4 or len(values) != n:
        return "insufficient_data", None
    core_t, core_v, counted_t = split_active(timestamps, values)
    # Rules A and B.
    if len(counted_t) < 15:
        return "insufficient_data", None
    if counted_t[-1] - counted_t[0] < 14.0:
        return "insufficient_data", None
    y = [safe_log(v) for v in core_v]
    m = len(core_t)
    if m < 15:
        return "insufficient_data", None

    # 1. Spike: elevation + recovery.
    onset = detect_spike(core_t, y)
    if onset is not None and post_confirmed(core_t, onset):
        return "spike_recovery", round(onset, 4)

    # 2. Level-change gate.
    diffs = [y[i + 1] - y[i] for i in range(m - 1)]
    sigma = 1.4826 * mad(diffs, median(diffs)) if diffs else 0.0
    gate = max(0.15, 2.0 * sigma)
    shift = split_shift(core_t, y)
    if shift < gate:
        return tail_or_flat(core_t, y)

    # 3. Refine the onset: strict scan first, relaxed scan if the gate
    # confirmed a change the strict threshold could not pin down.
    onset = refine_onset(core_t, y)
    if onset is None:
        onset = refine_onset(core_t, y, relaxed=True)
    if onset is None:
        return tail_or_flat(core_t, y)
    if not post_confirmed(core_t, onset):
        return "insufficient_data", None

    # 4. Shape: still climbing at the end, or flat plateau?
    post_y = [y[i] for i in range(m) if core_t[i] >= onset - 1e-9]
    pm = len(post_y)
    if pm >= 12:
        mid_q = median(post_y[pm // 2 - pm // 8: pm // 2 + pm // 8])
        last_q = median(post_y[3 * pm // 4:])
    else:
        mid_q = median(post_y[: pm // 2]) if pm // 2 else post_y[0]
        last_q = median(post_y[pm // 2:]) if pm // 2 else post_y[-1]
    if last_q - mid_q > 0.10:
        return "sustained_rise", round(onset, 4)
    return "step_stable", round(onset, 4)


def tail_or_flat(t, y):
    """No confirmed change: a tail-only departure is insufficient_data,
    anything else is no_change.

    Rule C: a clear upward departure confined to the last few readings.
    Count the elevated suffix from the end (one dip allowed); 2-6
    elevated readings with a flat stretch before them means the change
    cannot be confirmed yet. A single elevated reading is a glitch.
    """
    n = len(t)
    if n < 15:
        return "insufficient_data", None
    k = max(8, n // 5)
    base = median(y[:k])
    thr = base + math.log(1.3)
    dips = 0
    count = 0
    start = n
    for i in range(n - 1, -1, -1):
        if y[i] >= thr:
            count += 1
            start = i
        else:
            dips += 1
            if dips > 1:
                break
            start = i
    if 2 <= count <= 6:
        before = y[max(0, start - 10): start]
        flat = not before or abs(median(before) - base) < math.log(1.2)
        gap = t[start] - t[start - 1] if start > 0 else 0.0
        if flat and gap < 7.0:
            return "insufficient_data", None
    return "no_change", None


# --- io ---------------------------------------------------------------------

def run_case(path_in, path_out):
    with open(path_in, "r", encoding="utf-8") as f:
        data = json.load(f)
    label, onset = classify(data.get("timestamps", []),
                            data.get("values", []))
    out = {"label": label, "onset_time": onset}
    with open(path_out, "w", encoding="utf-8") as f:
        f.write(json.dumps(out, separators=(",", ":")) + "\n")
    return out


def main(argv):
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if len(argv) > 1:
        # Local test mode: main.py <case.in> [case.out]
        src = argv[1]
        dst = argv[2] if len(argv) > 2 else src.rsplit(".", 1)[0] + ".out"
        print(run_case(src, dst))
        return 0
    os.makedirs(out_dir, exist_ok=True)
    inputs = sorted(p for p in os.listdir(in_dir) if p.endswith(".in"))
    for name in inputs:
        stem = name[:-3]
        run_case(os.path.join(in_dir, name),
                 os.path.join(out_dir, stem + ".out"))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
