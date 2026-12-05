#!/usr/bin/env python3
"""Resume en un CSV los resultados de MD/MM-GBSA de todos los sistemas de ~/pfht1_screening/new_md.
Uso: python3 collect_results.py     (en ~/pfht1_screening, con net_env o an_env activo)
Salida: collect_summary.csv + tabla en pantalla + las lineas crudas de MM-GBSA (para comprobar el formato)."""
import os, glob, re, sys
import numpy as np
base = os.path.expanduser("~/pfht1_screening/new_md")
def xvg(path):
    rows = []
    for l in open(path, errors="ignore"):
        if l[0] in "#@": continue
        p = l.split()
        if len(p) >= 2:
            try: rows.append([float(x) for x in p[:2]])
            except ValueError: pass
    return np.array(rows)
def win(a, lo=20, hi=100.001):
    if a.size == 0: return np.array([])
    f = 1000.0 if a[-1, 0] > 2000 else 1.0   # tiempo en ps -> ns
    t = a[:, 0] / f
    m = (t >= lo) & (t <= hi); return a[m, 1]
out = []; raw = []
for d in sorted(glob.glob(f"{base}/*/")):
    tag = os.path.basename(d.rstrip("/")); r = dict(tag=tag)
    for key, f, k in [("rmsd_bb_A", "rmsd_backbone.xvg", 10), ("mindist_nm", "mindist.xvg", 1), ("rmsd_lig_fitprot_A", "rmsd_lig_fitprot.xvg", 10)]:
        p = f"{d}/{f}"
        if os.path.exists(p):
            a = xvg(p); w = win(a)
            r[key] = round(float(w.mean()) * k, 3) if w.size else None
            r[key + "_tmax_ns"] = round(float(a[-1, 0]) / (1000.0 if a[-1, 0] > 2000 else 1.0), 1) if a.size else None
    for p in glob.glob(f"{d}/*_dist_crystal.csv"):
        v = [(float(l.split(",")[0]), float(l.split(",")[1])) for l in open(p).readlines()[1:] if "," in l]
        w = [y for x, y in v if 20 <= x <= 100]
        if w: r["dist_crystal_A"] = round(float(np.mean(w)), 2)
    r["has_mmgbsa_FULL"] = int(bool(glob.glob(f"{d}/mmgbsa_FULL/FINAL_RESULTS*.dat")))
    for p in glob.glob(f"{d}/mmgbsa_FULL/FINAL_RESULTS*.dat"):
        for l in open(p, errors="ignore"):
            if "TOTAL" in l and ("Δ" in l or "DELTA" in l.upper()):
                raw.append((tag, os.path.basename(p), l.strip()))
                nums = re.findall(r"-?\d+\.\d+", l)
                if nums and "mmgbsa_dG" not in r: r["mmgbsa_dG"] = float(nums[0]); r["mmgbsa_sd_frames"] = float(nums[1]) if len(nums) > 1 else None
    out.append(r)
keys = ["tag", "rmsd_bb_A", "mindist_nm", "rmsd_lig_fitprot_A", "dist_crystal_A", "has_mmgbsa_FULL", "mmgbsa_dG", "mmgbsa_sd_frames", "rmsd_bb_A_tmax_ns"]
with open("collect_summary.csv", "w") as f:
    f.write(",".join(keys) + "\n")
    for r in out: f.write(",".join("" if r.get(k) is None else str(r.get(k)) for k in keys) + "\n")
print(open("collect_summary.csv").read())
print("--- lineas crudas de MM-GBSA (TOTAL) ---")
for t, f, l in raw: print(t, "|", f, "|", l)
print("--- cabecera de un archivo de distancia al cristal ---")
for p in sorted(glob.glob(f"{base}/*/*_dist_crystal.csv"))[:1]:
    print(p); print("".join(open(p).readlines()[:3]))
