import json, math, os, statistics
from bisect import insort, bisect_left
def med(a):
    return statistics.median(a)
def mad(a):
    m = med(a)
    return med([abs(x - m) for x in a])
def classify(t, v):
    if not v:
        return 'insufficient_data', None
    v = [x if x > 0 else 1e-9 for x in v]
    m = med(v)
    sv = sorted(v)
    lg = [math.log10(x) for x in sv]
    keep = [x >= 0.25 * m for x in v]
    if len(sv) > 4:
        gaps = [(lg[j + 1] - lg[j], j) for j in range(len(sv) // 2)]
        g, gj = max(gaps)
        if g >= 0.15:
            split = sv[gj + 1]
            seq = ['L' if x < split else 'U' for x in v]
            trans = sum(1 for a, b in zip(seq, seq[1:]) if a != b)
            fL = seq.index('L')
            lL = len(seq) - 1 - seq[::-1].index('L')
            surr = ('U' in seq[:fL]) and ('U' in seq[lL + 1:])
            if trans >= 4 or surr:
                keep = [k and (x >= split) for k, x in zip(keep, v)]
    act = [(ti, vi) for ti, vi, k in zip(t, v, keep) if k]
    if len(act) < 15:
        return 'insufficient_data', None
    if act[-1][0] - act[0][0] < 14:
        return 'insufficient_data', None
    ta = [a[0] for a in act]
    y = [math.log10(a[1]) for a in act]
    n = len(ta)
    keepg = [True] * n
    for i in range(n):
        L = y[max(0, i - 3):i]
        R = y[i + 1:i + 4]
        if L and R:
            mL, mR = med(L), med(R)
            if abs(mL - mR) < 0.3 and abs(y[i] - (mL + mR) / 2) > 0.45:
                keepg[i] = False
        elif L:
            if abs(y[i] - med(L)) > 0.6:
                keepg[i] = False
        elif R:
            if abs(y[i] - med(R)) > 0.6:
                keepg[i] = False
    ct = [ta[i] for i in range(n) if keepg[i]]
    cy = [y[i] for i in range(n) if keepg[i]]
    cn = len(ct)
    w = 5
    srt = []
    sm = []
    for j in range(cn):
        insort(srt, cy[j])
        if j >= w:
            srt.pop(bisect_left(srt, cy[j - w]))
        if j >= w // 2:
            sm.append(med(srt))
    st = ct[w // 2:w // 2 + len(sm)]
    sn = len(sm)
    def tmed(a):
        if not a:
            return None
        b0 = med(a)
        k = [x for x in a if abs(x - b0) <= 0.146]
        return med(k) if len(k) >= 3 else b0
    q = max(6, sn // 4)
    base = tmed(sm[:q])
    end = tmed(sm[-q:])
    resid = [cy[j] - sm[j - w // 2] for j in range(w // 2, w // 2 + len(sm))]
    noise = 1.4826 * mad(resid) if resid else 0.03
    span = ct[-1] - ct[0]
    D = end - base
    thr_level = max(0.07, 2.5 * noise)
    pk3 = []
    for j in range(6, cn - 2):
        pk3.append(med(cy[j:j + 3]))
    peak = max(pk3) if pk3 else max(sm)
    label = None
    onset = None
    def pct(a, p):
        s = sorted(a)
        i = (len(s) - 1) * p / 100.0
        lo = int(i)
        hi = min(lo + 1, len(s) - 1)
        return s[lo] + (s[hi] - s[lo]) * (i - lo)
    p10_first = pct(sm[:max(6, sn // 3)], 10)
    p10_last = pct(sm[-max(6, sn // 3):], 10)
    if D > thr_level and (p10_last - p10_first) > max(0.04, 0.5 * thr_level):
        if True:
            onset = find_onset(ct, cy, long_horizon=True, st=st, sm=sm)
            if onset is None:
                return 'no_change', None
            l1 = [sm[k] for k in range(sn) if onset + 2 <= st[k] <= ct[-1] - 10]
            l2 = [sm[k] for k in range(sn) if st[k] >= ct[-1] - 10]
            lvl_diff = (pct(l2, 10) - pct(l1, 10)) if (l1 and l2) else 0.0
            t20 = t80 = None
            for k in range(sn):
                if st[k] < onset:
                    continue
                if t20 is None and sm[k] >= base + 0.2 * D:
                    t20 = st[k]
                if t80 is None and sm[k] >= base + 0.8 * D:
                    t80 = st[k]
            trans = (t80 - t20) if (t20 is not None and t80 is not None) else 999.0
            if (lvl_diff <= 0.08 and trans <= max(5.0, 0.1 * span)) or (D < 0.15 and lvl_diff <= 0.08):
                label = 'step_stable'
            else:
                label = 'sustained_rise'
    if label is None and peak - base > thr_level and (end - base) < 0.5 * (peak - base):
        half = base + 0.5 * (peak - base)
        low = base + 0.25 * (peak - base)
        pk3v = [med(cy[j:j + 3]) for j in range(6, cn - 2)]
        exc = 0
        j = 0
        while j < len(pk3v):
            if pk3v[j] >= half:
                run = 0
                while j < len(pk3v) and pk3v[j] >= low:
                    run += 1
                    j += 1
                if run >= 2:
                    exc += 1
                continue
            j += 1
        if exc == 1 and not transient_spike(ct, cy, base, peak):
            label = 'spike_recovery'
            onset = find_onset(ct, cy, long_horizon=False, spike_peak=peak, st=st, sm=sm)
    if label is None:
        return 'no_change', None
    if onset is None:
        return 'no_change', None
    pre = [ti for ti, _ in act if ti < onset]
    post = [ti for ti, _ in act if ti >= onset]
    if len(pre) < 6 or (pre and pre[-1] - act[0][0] < 10) or len(post) < 7 or (post and act[-1][0] - onset < 14):
        return 'insufficient_data', None
    return label, onset
def lin_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den if den > 0 else 0.0
def transient_spike(ct, cy, base, peak):
    thr = base + 0.5 * (peak - base)
    idx = [j for j in range(len(ct)) if cy[j] >= thr]
    if not idx:
        return False
    j0 = idx[0]
    postgap = (j0 < 8) or (j0 > 0 and ct[j0] - ct[j0 - 1] > 3.0)
    if not postgap:
        return False
    run = [j for j in idx if j < j0 + 8]
    return len(run) <= 4
def find_onset(ct, cy, long_horizon=False, spike_peak=None, st=None, sm=None):
    n = len(ct)
    k = max(6, n // 4)
    seg = cy[:k]
    b0 = med(seg)
    s0 = 1.4826 * mad(seg)
    core = [x for x in seg if x <= b0 + 3 * max(s0, 0.01)]
    B = med(core) if len(core) >= 3 else b0
    sig = 1.4826 * mad(core) if len(core) >= 3 else s0
    thr = B + 1.5 * sig
    if spike_peak is not None:
        thr = max(thr, B + 0.45 * (spike_peak - B))
    for j in range(1, n - 7):
        if cy[j] >= thr and med(cy[j:j + 4]) >= thr and sum(1 for x in cy[j:j + 8] if x >= thr) >= 4:
            postgap = (j < 8) or (ct[j] - ct[j - 1] > 3.0)
            if postgap:
                pre = med(cy[max(0, j - 6):j]) if j > 0 else B
                decayed = False
                for mm in range(j, min(n, j + 10)):
                    if ct[mm] - ct[j] > 3.0:
                        break
                    if cy[mm] <= pre + math.log10(1.15):
                        decayed = True
                        break
                if decayed:
                    continue
            if long_horizon and st is not None and sm is not None:
                seg = [sm[k] for k in range(len(st)) if ct[j] + 5 <= st[k] <= ct[j] + 20]
                if len(seg) >= 3 and min(seg) < B + 0.3 * sig:
                    continue
            if st is not None and sm is not None:
                bj = j
                while bj > 1 and ct[j] - ct[bj - 1] <= 2.0:
                    kk = bj - 3
                    if kk < 0 or sm[kk] < B + 0.8 * sig:
                        break
                    bj -= 1
                if bj < j:
                    return (ct[bj] + ct[bj - 1]) / 2
            return (ct[j] + ct[j - 1]) / 2
    return None
def main():
    inp = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    outp = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    for fn in sorted(os.listdir(inp)):
        if not fn.endswith('.in'):
            continue
        stem = fn[:-3]
        with open(os.path.join(inp, fn), 'r', encoding='utf-8') as f:
            d = json.load(f)
        lab, on = classify(d['timestamps'], d['values'])
        res = {'label': lab, 'onset_time': (round(on, 4) if on is not None else None)}
        with open(os.path.join(outp, stem + '.out'), 'w', encoding='utf-8') as f:
            f.write(json.dumps(res) + '\n')
if __name__ == '__main__':
    main()
