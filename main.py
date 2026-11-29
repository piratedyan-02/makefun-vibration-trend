# Vibration trend classification and onset estimation for make.fun.
# Python 3.13, standard library only.
#
# Reads one UTF-8 JSON line {"timestamps": [...], "values": [...]} from a .in
# file in MAKEFUN_INPUT_DIR (default /input) and writes one UTF-8 JSON line
# {"label": ..., "onset_time": ...} to the matching .out file in
# MAKEFUN_OUTPUT_DIR (default /output). Deterministic.
#
# Method (log scale, changes are multiplicative):
#  1. Split low inactive floor readings from active readings by the lowest
#     large multiplicative gap in the sorted values.
#  2. Rules A/B for insufficient_data on the active set.
#  3. Running-median smoothing (window 5) so isolated glitches cannot move
#     level estimates; baseline = median log-value of the first quarter.
#  4. A single change-point scan (two-sample t-style score on the smoothed log
#     series, with a 0.15 log-unit magnitude floor so negligible drift does
#     not count) confirms a change; onset is the split that best fits
#     [flat baseline | linear climb] around it.
#  5. Rule C: a tail-only departure of 2-5 readings is insufficient_data,
#     checked after the scan so an earlier confirmed change wins.
#  6. Shape: elevation that returns to near baseline -> spike_recovery; post
#     level still climbing through the end -> sustained_rise; flat plateau ->
#     step_stable.
import json
import math
import os


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def running_median(xs, w=5):
    n = len(xs)
    half = w // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(median(xs[lo:hi]))
    return out


def classify(t, v):
    n = len(t)
    if n == 0:
        return "insufficient_data", None

    # 1. Active / floor split: the largest multiplicative gap among the lower
    #    60% of sorted values. Take the lowest large gap, not the largest
    #    overall: a step's own jump can look like a floor gap. The floor
    #    cluster must sit far below the typical upper value. No such gap ->
    #    everything is active. (The upper median is read off the sorted array
    #    in O(1); sorting a fresh copy per candidate would be O(n^2 log n).)
    s = sorted(v)
    thr = None
    best_gap = 0.0
    limit = max(2, int(0.6 * len(s)))
    ns = len(s)
    for i in range(min(limit, ns - 1)):
        if s[i] <= 0:
            continue
        if i + 1 < 2:
            continue
        lo = i + 1
        hi = ns - 1
        upper_med = s[(lo + hi) // 2] if (hi - lo) % 2 == 0 else 0.5 * (s[(lo + hi) // 2] + s[(lo + hi) // 2 + 1])
        ratio = s[i + 1] / s[i]
        if ratio > best_gap and s[i] < 0.5 * upper_med:
            best_gap = ratio
            thr = s[i]
    if best_gap <= 1.4:
        thr = None
    if thr is None:
        ta, va = list(t), list(v)
    else:
        ta = [t[k] for k in range(n) if v[k] > thr]
        va = [v[k] for k in range(n) if v[k] > thr]

    # 2. Rules A and B.
    if len(ta) < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    lv = [math.log(x) for x in va]
    sm = running_median(lv, 5)
    m = len(ta)

    # 3. Baseline from the first quarter of active readings (smoothed, so a
    #    brief restart transient cannot inflate the noise scale).
    q = max(6, m // 4)
    base = median(sm[:q])
    devs = [abs(x - base) for x in sm[:q]]
    sigma = max(0.02, 1.4826 * median(devs))
    d = max(0.15, 3.0 * sigma)
    elevated = [sm[i] > base + d for i in range(m)]

    # 4. Change-point scan on the smoothed log series. Robust noise scale
    #    from first differences, which a level shift barely moves. Rule C is
    #    checked after this: the rules say to classify any earlier confirmed
    #    change as such, so a tail run must not pre-empt a real change.
    diffs = [abs(sm[i + 1] - sm[i]) for i in range(m - 1)]
    sig = max(0.03, 1.4826 * median(diffs) / math.sqrt(2.0))
    best_k, best_score, best_delta = None, 0.0, 0.0
    # prefix sums for O(1) segment means
    pref = [0.0]
    for x in sm:
        pref.append(pref[-1] + x)
    for k in range(6, m - 2):
        pre_mean = pref[k] / k
        post_mean = (pref[m] - pref[k]) / (m - k)
        delta = abs(post_mean - pre_mean)
        score = delta * math.sqrt(k * (m - k) / m) / sig
        if score > best_score:
            best_k, best_score, best_delta = k, score, delta
    if best_k is None or best_delta < 0.15 or best_score < 6.0:
        # No confirmed change: rule C may still apply to a tail-only
        # departure of 2-5 elevated readings.
        runs = []
        i = 0
        while i < m:
            if elevated[i]:
                jj = i
                while jj + 1 < m and elevated[jj + 1]:
                    jj += 1
                runs.append((i, jj))
                i = jj + 1
            else:
                i += 1
        if runs:
            a, b = runs[-1]
            if b == m - 1 and 2 <= b - a + 1 <= 5:
                mid = 0.5 * ((ta[a - 1] if a > 0 else ta[0]) + ta[a])
                if ta[-1] - mid < 7.0:
                    return "insufficient_data", None
        return "no_change", None

    # 5. Onset: successive envelope crossings. The pre-change series may sit
    #    on recurring operating levels, so a single threshold either fires on
    #    a plateau or misses the rise. Walk up the levels: the first index
    #    whose next 8 smoothed readings sit above the current envelope is a
    #    crossing; it counts only if the level stays above the envelope over
    #    the next 14 days (a noise excursion does not). If the readings after
    #    it climb steeply it is a rise onset. Otherwise raise the envelope to
    #    that level and look for the next crossing. If no crossing climbs, the
    #    first sustained crossing is the onset (a step or a spike). The
    #    change-point scan's split is the fallback. Windows are in days, not
    #    readings, so dense sampling cannot fake a slope.
    def percentile(xs, p):
        s = sorted(xs)
        return s[min(len(s) - 1, int(p * (len(s) - 1)))]

    def window(idx, days, minimum=5):
        end = idx
        while end < m and ta[end] <= ta[idx] + days:
            end += 1
        if end - idx < minimum:
            end = min(m, idx + minimum)
        return sm[idx:end], ta[idx:end]

    def slope_after(idx):
        post, tp = window(idx, 10.0)
        nn = len(post)
        if nn < 3:
            return 0.0
        mt = sum(tp) / nn
        mp = sum(post) / nn
        sxx = sum((x - mt) ** 2 for x in tp)
        if sxx <= 0:
            return 0.0
        return sum((tp[i] - mt) * (post[i] - mp) for i in range(nn)) / sxx

    q0 = max(6, m // 4)
    env = percentile(sm[:q0], 0.95)
    crossings = []
    j0 = 0
    onset_idx = None
    while len(crossings) <= 5:
        c = None
        i = j0
        while i + 4 < m:
            if all(sm[i + r] > env for r in range(5)):
                c = i
                break
            i += 1
        if c is None:
            break
        sus, _ = window(c, 14.0)
        if median(sus) <= env:
            # a brief excursion, not a level: skip past it
            j0 = c + 1
            continue
        crossings.append(c)
        if slope_after(c) > 0.015:
            onset_idx = c
            break
        env = percentile(sm[:min(m, c + 10)], 0.95)
        j0 = c + 1
    if onset_idx is None:
        onset_idx = crossings[0] if crossings else best_k
    j = onset_idx
    onset = ta[j]
    base_pre = median(sm[:j]) if j >= 6 else median(sm[:best_k])

    # Rule C on the fitted onset: a tail-only departure of 2-5 readings.
    if m - j <= 5:
        mid = 0.5 * ((ta[j - 1] if j > 0 else ta[0]) + ta[j])
        if ta[-1] - mid < 7.0:
            return "insufficient_data", None

    # 6. Shape: did the level return to near baseline after the elevation?
    post = lv[j:]
    peak = max(sm[j:])
    tail = lv[max(j, m - max(7, m // 4)):]
    if len(post) >= 14 and len(tail) >= 7:
        if median(tail) - base_pre < 0.5 * (peak - base_pre):
            return "spike_recovery", onset

    # Still climbing through the end, or flat plateau?
    k = max(1, len(post) // 4)
    if median(post[-k:]) - median(post[:k]) > 0.25:
        return "sustained_rise", onset
    return "step_stable", onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    if not names:
        return
    name = names[0]
    stem = name[:-3]
    with open(os.path.join(in_dir, name), encoding="utf-8") as f:
        data = json.loads(f.read())
    label, onset = classify(data["timestamps"], data["values"])
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
        f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
