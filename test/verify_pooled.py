#!/usr/bin/env python3
"""Independent re-implementation of Pooled Calling, to check a HiCapTools run.
Usage: HICAPTOOLS_POOLED_DUMP=all.tsv HiCapTools ProximityDetector ...   then
       python3 verify_pooled.py all.tsv <...Probe_Distal.Pooled.<time>.txt> [BinSize=1000 Window=101 MinNull=1000 Null=Distance|Global] CONFIG=<configFile> (read-pair thresholds and conditions)
Conditions are read from the dump header (<condition>_score columns) and the experiment columns; condition membership
is taken from the config file given with CONFIG=<configFile.txt> (Condition lines), else each experiment is its own condition.
Promoter background: features of annotation 1 (non-promoter features are identified from the calls table and by rs*/PD_* names)."""
import sys, re, numpy as np, pandas as pd
a = dict(x.split("=", 1) for x in sys.argv[3:]); BIN = int(a.get("BinSize", 1000)); WIN = int(a.get("Window", 101)); MIN_SINGLE, MIN_POOLED = 4, 6; MINNULL = int(a.get("MinNull", 1000)); MODE = a.get("Null", "Distance")
d = pd.read_csv(sys.argv[1], sep="\t"); calls = pd.read_csv(sys.argv[2], sep="\t", usecols=["Feature_ID", "Annotation"]).drop_duplicates()
conds = [c[:-6] for c in d.columns if c.endswith("_score")]; E = list(d.columns[7:7 + (len(d.columns) - 7 - 2 * len(conds))])
members = {e: [e] for e in E}; override = {}
if "CONFIG" in a:
    for l in open(a["CONFIG"]):
        k, _, v = l.strip().partition("="); v = "".join(v.split())
        if k == "Condition": parts = v.split(":"); members[parts[0]] = parts[1].split(","); override.update({parts[0]: int(parts[2])} if len(parts) > 2 else {})
        elif k == "Min Pairs Single" and v: MIN_SINGLE = int(v)
        elif k == "Min Pairs Pooled" and v: MIN_POOLED = int(v)
        elif k == "Min Pooled Pairs" and v: MIN_SINGLE = MIN_POOLED = int(v)
F25 = int(np.ceil(25000 / BIN)); H = WIN // 2; d["bin"] = d.distance.abs() // BIN
nonprom = set(calls.Feature_ID[calls.Annotation != 1]) | {f for f in d.fid.unique() if f.startswith("rs") or f.startswith("PD_")}
prom = (d.nc == 0) & ~d.fid.isin(nonprom)
def bg(x, b):
    m = x > 0; df = pd.DataFrame({"b": b[m], "x": x[m].astype(float)}); g = df.groupby("b").x; n = g.size(); s1 = g.sum(); s2 = (df.x ** 2).groupby(df.b).sum()
    mean = s1 / n; var = (s2 - mean ** 2 / n) / (n - 1); sd = np.sqrt(var.clip(lower=0)).where(n > 1, 0.0)
    bins = mean.index.values; M0, S0 = mean.values, sd.values; M, S = M0.copy(), S0.copy()
    for i, bb in enumerate(bins):
        if bb >= F25: k = (bins >= F25) & (np.abs(bins - bb) <= H); M[i] = M0[k].mean(); S[i] = S0[k].mean()
    return bins, M, S
Z = {}
for e in E:
    bins, M, S = bg(d.loc[prom, e].values, d.loc[prom, "bin"].values); i = np.searchsorted(bins, d.bin.values, "right") - 1; ok = i >= 0; ii = np.maximum(i, 0)
    m, s = M[ii], S[ii]; Z[e] = np.where(ok & (m != 0) & (s > 0), (d[e].values - m) / np.where(s > 0, s, 1), -np.inf)
bad = 0
for c in conds:
    ex = members.get(c)
    if ex is None: print("condition", c, "membership unknown (give CONFIG=)"); continue
    MINP = override.get(c, MIN_POOLED if len(ex) > 1 else MIN_SINGLE)
    sm = sum(d[e].values for e in ex); z = sum(Z[e] for e in ex) / np.sqrt(len(ex)); ok = (sm >= MINP) & np.isfinite(z); sc = np.where(ok, z, np.nan)
    cs = pd.to_numeric(d[c + "_score"], errors="coerce").values; both = ok & np.isfinite(cs)
    nc = ok & (d.nc.values == 1); nb = d.bin.values[nc]; nsc = sc[nc]; byb = {b: np.sort(nsc[nb == b]) for b in np.unique(nb)}; keys = np.array(sorted(byb)); mx = keys.max() if len(keys) else 0; cache = {}
    def pool(b):
        if b not in cache:
            lo, hi = (b, b) if b < F25 else (max(F25, b - H), b + H)
            while True:
                sel = keys[(keys >= lo) & (keys <= hi)]; v = np.concatenate([byb[k] for k in sel]) if len(sel) else np.array([])
                if len(v) >= MINNULL or hi >= mx: break
                hi += H
            cache[b] = np.sort(v)
        return cache[b]
    p = np.ones(len(d))
    if MODE == "Global":
        g = np.sort(sc[nc & (d.bin.values * BIN >= 10000)]); p[ok] = (len(g) - np.searchsorted(g, sc[ok], "left") + 1) / (len(g) + 1)
    for i in (np.flatnonzero(ok) if MODE != "Global" else []):
        j = np.searchsorted(keys, d.bin.values[i], "right") - 1
        if j >= 0: v = pool(keys[j]); p[i] = (len(v) - np.searchsorted(v, sc[i], "left") + 1) / (len(v) + 1) if len(v) else 1.0
    ds = np.abs(sc[both] - cs[both]).max() if both.any() else 0; dp = np.abs(p[ok] - d[c + "_p"].values[ok]).max() if ok.any() else 0
    same = (ok.sum() == np.isfinite(cs).sum()) and ds < 1e-6 and dp < 1e-6; bad += not same
    print(f"{c}: tests {ok.sum()} (HiCapTools {np.isfinite(cs).sum()}), max |score diff| {ds:.2e}, max |p diff| {dp:.2e} -> {'OK' if same else 'MISMATCH'}")
sys.exit(1 if bad else 0)
