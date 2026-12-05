#!/usr/bin/env python3
"""Reevalua con otra funcion de puntuacion TODAS las poses (9) de cada docking, sin reoptimizar (vina --score_only).
Uso (en ext_validation/, con docking_env activo):  python3 rescore.py [vinardo|vina] [n_procesos=6]
Salida: rescore_<fn>.csv con columnas rec,id,vina (= mejor puntaje entre las 9 poses) y mode1 (pose 1). Reanudable."""
import sys, os, re, subprocess, tempfile, glob, csv
from concurrent.futures import ThreadPoolExecutor
fn = sys.argv[1] if len(sys.argv) > 1 else "vinardo"
nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 6
VINA = os.environ.get("VINA", "vina")
RECS = ["6M2L", "6M20", "7CRZ", "4ZW9"]
box = {r: dict(x.strip().split("=") for x in open(f"receptors/{r}_box.txt") if "=" in x) for r in RECS}
def models(path):
    blocks, cur = [], None
    for l in open(path):
        if l.startswith("MODEL"): cur = []
        elif l.startswith("ENDMDL"): blocks.append("".join(cur)); cur = None
        elif cur is not None and not l.startswith("REMARK VINA"): cur.append(l)
    return blocks
def score(rec, blk):
    with tempfile.NamedTemporaryFile("w", suffix=".pdbqt", delete=False) as t: t.write(blk); name = t.name
    b = box[rec]
    cmd = [VINA, "--receptor", f"receptors/{rec}.pdbqt", "--ligand", name, "--score_only", "--scoring", fn,
           "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"], "--center_z", b["CENTER_Z"],
           "--size_x", b["SIZE_X"], "--size_y", b["SIZE_Y"], "--size_z", b["SIZE_Z"]] + (["--cpu", "1"])
    out = subprocess.run(cmd, capture_output=True, text=True).stdout
    os.remove(name)
    m = re.search(r"Estimated Free Energy of Binding\s*:\s*(-?\d+\.\d+)", out) or re.search(r"Affinity:\s*(-?\d+\.\d+)", out)
    return float(m.group(1)) if m else None
def job(args):
    rec, f = args; lig = os.path.basename(f).replace("_out.pdbqt", "")
    sc = [score(rec, b) for b in models(f)]
    sc = [s for s in sc if s is not None]
    return (rec, lig, min(sc) if sc else None, sc[0] if sc else None)
files = [(r, f) for r in RECS for f in sorted(glob.glob(f"results/{r}/*_out.pdbqt"))]
print(len(files), "archivos de poses;", nproc, "procesos;", fn, flush=True)
rows = []
with ThreadPoolExecutor(nproc) as ex:
    for i, r in enumerate(ex.map(job, files), 1):
        rows.append(r)
        if i % 32 == 0: print(f"{i}/{len(files)}", flush=True)
bad = [r for r in rows if r[2] is None]
with open(f"rescore_{fn}.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["rec", "id", "vina", "mode1"]); w.writerows([r for r in rows if r[2] is not None])
print("listo;", len(rows) - len(bad), "ok;", len(bad), "sin puntaje")
for r in bad[:5]: print("  sin puntaje:", r[:2])
