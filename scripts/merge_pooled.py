#!/usr/bin/env python3
"""Merge per-chromosome Pooled Calling runs of HiCapTools ProximityDetector into one genome-wide result.

A run with '-c chrN' builds the promoter background of pooled calling from the promoters of chrN only. This script
re-scores all chromosomes against the genome-wide background (the summed BackgroundSums files of all runs), re-builds
the empirical NC null and writes the same two files a single '-c chrAll' run would write:
    <out>.Proximities.Probe_Distal.Pooled.txt  and  <out>.Proximities.Probe_Distal.Pooled.Summary.txt

Usage:
    python3 merge_pooled.py -config configFile.txt -o <out prefix> <dir or files ...>
Inputs: the per-chromosome files '*.Proximities.Probe_Distal.Pooled.<time>.txt', '*.Pooled.BackgroundSums.<time>.txt'
and '*.Pooled.NC.<time>.txt' (found recursively in the given directories). Settings (Condition lines, Min Pooled Pairs,
Bin/Window Size for Probe-Distal, Min NC Null Size, Pooled Null) are read from the config file used for the runs.
Requires numpy and pandas.
"""
import sys, os, glob, re, argparse, numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("-config", required=True); ap.add_argument("-o", required=True); ap.add_argument("--pooled-only", action="store_true", help="skip concatenating the standard outputs"); ap.add_argument("inputs", nargs="+")
a = ap.parse_args()

cfg = {}; conds = []
for l in open(a.config):
    if "=" not in l: continue
    k, v = l.split("=", 1); k = k.strip(); v = "".join(v.split())
    if k == "Condition":
        parts = v.split(":"); conds.append((parts[0], parts[1].split(","), int(parts[2]) if len(parts) > 2 and parts[2] else None))
    else: cfg[k] = v
BIN = int(cfg.get("Bin Size for Probe-Distal") or 1000); WIN = int(cfg.get("Window Size for Probe-Distal") or 101)
MIN_SINGLE = int(cfg.get("Min Pairs Single") or cfg.get("Min Pooled Pairs") or 4); MIN_POOLED = int(cfg.get("Min Pairs Pooled") or cfg.get("Min Pooled Pairs") or 6)
CALLP = float(cfg.get("Pooled p threshold") or 0.01); MINNULL = int(cfg.get("Min NC Null Size") or 1000)
MODE = cfg.get("Pooled Null") or "Distance"; F25 = int(np.ceil(25000 / BIN)); H = WIN // 2

files = []
for x in a.inputs: files += glob.glob(os.path.join(x, "**", "*.Pooled.*.txt"), recursive=True) if os.path.isdir(x) else [x]
main = sorted(f for f in files if re.search(r"\.Proximities\.Probe_Distal\.Pooled\.\d", os.path.basename(f)))
sums = sorted(f for f in files if ".Pooled.BackgroundSums." in f); ncf = sorted(f for f in files if ".Pooled.NC." in f)
if not main or not sums or not ncf: sys.exit("need Pooled, Pooled.BackgroundSums and Pooled.NC files")
print(f"{len(main)} Pooled tables, {len(sums)} background-sum files, {len(ncf)} NC files", file=sys.stderr)

tabs = [pd.read_csv(f, sep="\t") for f in main]
chrs = [tuple(sorted(x.Feature_Chr.unique())) for x in tabs]
dup = {c for c in chrs if chrs.count(c) > 1 and c}
if dup: sys.exit("the same chromosome appears in more than one Pooled table (old outputs left in the folder?): %s" % sorted(dup))
F = pd.concat(tabs, ignore_index=True)
NCt = pd.read_csv(ncf[0], sep="\t")                     # NC counts are identical in every run
E = [c[:-len("_SuppPairs")] for c in F.columns if c.endswith("_SuppPairs")]
if not conds: conds = [(e, [e], None) for e in E]
THR = {c: (o if o is not None else (MIN_POOLED if len(ex) > 1 else MIN_SINGLE)) for c, ex, o in conds}   # one read-pair threshold per condition (test, null and call)
conds = [(c, ex) for c, ex, o in conds]
B = pd.concat([pd.read_csv(f, sep="\t") for f in sums], ignore_index=True)
src = B.Source.iloc[0]
if src == "NC": B = pd.read_csv(sums[0], sep="\t")      # NC background: identical in every run
B = B.groupby(["Experiment", "Bin"])[["N", "Sum", "SumSq"]].sum().reset_index()

def background(e):   # as MakeBackground in PooledInteractions.cpp
    g = B[B.Experiment == e].sort_values("Bin"); n = g.N.values.astype(float); s1 = g.Sum.values.astype(float); s2 = g.SumSq.values.astype(float)
    mean = s1 / n; var = np.where(n > 1, (s2 - mean * mean / n) / np.maximum(n - 1, 1), 0); sd = np.where(n > 1, np.sqrt(np.maximum(var, 0)), 0)
    bins = g.Bin.values; M, S = mean.copy(), sd.copy()
    ok = bins >= F25; cs_m = np.concatenate([[0], np.cumsum(np.where(ok, mean, 0))]); cs_s = np.concatenate([[0], np.cumsum(np.where(ok, sd, 0))]); cs_n = np.concatenate([[0], np.cumsum(ok)])
    for i in np.flatnonzero(ok):
        lo = np.searchsorted(bins, bins[i] - H, "left"); hi = np.searchsorted(bins, bins[i] + H, "right")
        k = cs_n[hi] - cs_n[lo]; M[i] = (cs_m[hi] - cs_m[lo]) / k; S[i] = (cs_s[hi] - cs_s[lo]) / k
    return bins, M, S

def zscores(cnt, dist, bg):
    bins, M, S = bg; b = np.abs(dist) // BIN; i = np.searchsorted(bins, b, "right") - 1; ii = np.maximum(i, 0); m, s = M[ii], S[ii]
    return np.where((i >= 0) & (m != 0) & (s > 0), (cnt - m) / np.where(s > 0, s, 1), -np.inf)

BG = {e: background(e) for e in E}
ZF = {e: zscores(F[e + "_SuppPairs"].values, F.distance.values, BG[e]) for e in E}
ZN = {e: zscores(NCt[e + "_SuppPairs"].values, NCt.distance.values, BG[e]) for e in E}
binF = np.abs(F.distance.values) // BIN; binN = np.abs(NCt.distance.values) // BIN

def p_distance(nsc, nbin, sc, bins):
    keys = np.unique(nbin); out = np.ones(len(sc)); mx = keys.max() if len(keys) else 0; cache = {}
    order = np.argsort(nbin, kind="stable"); sb = nbin[order]; ss = nsc[order]
    def pool(b):
        if b not in cache:
            lo, hi = (b, b) if b < F25 else (max(F25, b - H), b + H)
            while True:
                v = ss[np.searchsorted(sb, lo, "left"):np.searchsorted(sb, hi, "right")]
                if len(v) >= MINNULL or hi >= mx: break
                hi += H
            cache[b] = np.sort(v)
        return cache[b]
    j = np.searchsorted(keys, bins, "right") - 1
    for k in np.unique(j[j >= 0]):
        idx = np.flatnonzero(j == k); v = pool(keys[k])
        out[idx] = (len(v) - np.searchsorted(v, sc[idx], "left") + 1) / (len(v) + 1) if len(v) else 1.0
    return out

def p_global(nsc, nbin, sc):
    g = np.sort(nsc[nbin * BIN >= 10000]); return (len(g) - np.searchsorted(g, sc, "left") + 1) / (len(g) + 1)

base = ["Feature_ID", "Name", "Feature_Chr", "Feature_Start", "Annotation", "Strand", "Interactor_Chr", "Unit_Start", "Unit_End", "distance"]
OUT = F[base + [e + "_SuppPairs" for e in E]].copy(); P = {}
for c, ex in conds:
    rn = np.sqrt(len(ex))
    sf = sum(F[e + "_SuppPairs"].values for e in ex); zf = sum(ZF[e] for e in ex) / rn; okf = (sf >= THR[c]) & np.isfinite(zf)
    sn = sum(NCt[e + "_SuppPairs"].values for e in ex); zn = sum(ZN[e] for e in ex) / rn; okn = (sn >= THR[c]) & np.isfinite(zn)
    pd_f = np.ones(len(F)); pd_n = np.ones(len(NCt)); pg_f = np.ones(len(F)); pg_n = np.ones(len(NCt))
    if MODE != "Global":
        pd_f[okf] = p_distance(zn[okn], binN[okn], zf[okf], binF[okf]); pd_n[okn] = p_distance(zn[okn], binN[okn], zn[okn], binN[okn])
    if MODE in ("Global", "Both"):
        pg_f[okf] = p_global(zn[okn], binN[okn], zf[okf]); pg_n[okn] = p_global(zn[okn], binN[okn], zn[okn])
    prim_f, prim_n = (pg_f, pg_n) if MODE == "Global" else (pd_f, pd_n)
    OUT[c + "_SumPairs"] = sf; OUT[c + "_Score"] = np.where(okf, zf, np.nan); OUT[c + "_p_empirical"] = prim_f
    if MODE == "Both": OUT[c + "_p_global"] = pg_f
    OUT[c + "_Call"] = (okf & (prim_f <= CALLP)).astype(int)
    P[c] = dict(okf=okf, okn=okn, nulls=[("Global" if MODE == "Global" else "Distance", prim_f, prim_n)] + ([("Global", pg_f, pg_n)] if MODE == "Both" else []))

keep = np.zeros(len(OUT), bool)
for c, _ in conds: keep |= OUT[c + "_SumPairs"].values >= THR[c]
OUT = OUT[keep]; P = {c: dict(v, okf=v["okf"][keep], nulls=[(n, pf[keep], pn) for n, pf, pn in v["nulls"]]) for c, v in P.items()}
OUT.to_csv(a.o + ".Proximities.Probe_Distal.Pooled.txt", sep="\t", index=False, na_rep="NA", float_format="%.6g")
callcols = [c + "_Call" for c, _ in conds]; anyc = OUT[callcols].sum(axis=1) > 0
OUT[anyc].to_csv(a.o + ".AllInteractions.Pooled.txt", sep="\t", index=False, na_rep="NA", float_format="%.6g")
print("pooled calls (p <= %g; read-pair thresholds %s) in any condition: %d" % (CALLP, THR, int(anyc.sum())), file=sys.stderr)

rows = []; adF = np.abs(OUT.distance.values); adN = np.abs(NCt.distance.values)
bands = [("all", 0, 2000000000), ("10-50kb", 10000, 50000), ("50-250kb", 50000, 250000), ("250kb-2Mb", 250000, 2000000)]
for c, _ in conds:
    for nullname, pf, pn in P[c]["nulls"]:
        for bname, lo, hi in bands:
            mf = P[c]["okf"] & (adF >= lo) & (adF <= hi); mn = P[c]["okn"] & (adN >= lo) & (adN <= hi)
            for t in [0.05, 0.025, 0.01, 0.005, 0.001, 0.0001]:
                ft, fc, nt, nc = mf.sum(), (mf & (pf <= t)).sum(), mn.sum(), (mn & (pn <= t)).sum()
                fdr = min(1.0, (nc / nt) * ft / fc) if nt > 0 and fc > 0 else np.nan
                rows.append([c, nullname, bname, t, ft, fc, nt, nc, fdr])
pd.DataFrame(rows, columns=["Condition", "Null", "Distance_band", "p_threshold", "Feature_tests", "Feature_calls", "NC_tests", "NC_calls", "Estimated_FDR"]).to_csv(
    a.o + ".Proximities.Probe_Distal.Pooled.Summary.txt", sep="\t", index=False)
# standard outputs of per-chromosome runs: concatenated into genome-wide files (one header)
# chromosome order from the digest of the run (any genome / naming); natural order as fallback
CHR_ORDER = []
try:
    ef = cfg.get("Experiment File Name Path")
    dig = [l.split("=", 1)[1].strip() for l in open(ef) if l.startswith("Digested Genome File")][0]
    seen = set()
    with open(dig) as fh:
        fh.readline(); fh.readline()
        for l in fh:
            c = l.split("\t", 1)[0]
            if c not in seen: seen.add(c); CHR_ORDER.append(c)
except Exception:
    pass
def chrname(f):
    m = re.search(r"\.([^.]+)\.(?:Proximities|AllInteractions)\.", os.path.basename(f)); return m.group(1) if m else None
def chrkey(f):
    c = chrname(f)
    if CHR_ORDER and c in CHR_ORDER: return (0, CHR_ORDER.index(c), "")
    d = re.sub(r"^chr", "", c or ""); return (1, int(d), "") if d.isdigit() else (2, 0, d)
def is_chr(f):
    c = chrname(f); return c is not None and "All" not in c and (not CHR_ORDER or c in CHR_ORDER)
allfiles = []
for x in a.inputs: allfiles += glob.glob(os.path.join(x, "**", "*.txt"), recursive=True) if os.path.isdir(x) else [x]
for kind, pat in ([] if a.pooled_only else (("Proximities.Probe_Distal", r"\.Proximities\.Probe_Distal\.\d"), ("Proximities.Probe_Probe", r"\.Proximities\.Probe_Probe\.\d"), ("AllInteractions", r"\.AllInteractions\.\d"))):
    fs = sorted([f for f in allfiles if re.search(pat, os.path.basename(f)) and is_chr(f)], key=chrkey)
    if not fs: continue
    with open(a.o + "." + kind + ".txt", "w") as out:
        for i, f in enumerate(fs):
            with open(f) as fh:
                h = fh.readline()
                if i == 0: out.write(h)
                for line in fh: out.write(line)
    print("concatenated %d per-chromosome %s files" % (len(fs), kind), file=sys.stderr)
print(f"merged {len(OUT)} feature x unit rows over {OUT.Feature_Chr.nunique()} chromosomes; background source {src}", file=sys.stderr)
