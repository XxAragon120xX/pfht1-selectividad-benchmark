#!/usr/bin/env python3
"""Docking Vina local (Windows/Linux). Reanudable: vuelve a correrlo y salta lo ya hecho.
Uso:  python run_dock_local.py vina.exe [n_procesos]
Carpeta de trabajo: la que contiene receptors/, ligands_ext/ y ligand_list.txt"""
import os, subprocess, sys, time, glob
from concurrent.futures import ThreadPoolExecutor, as_completed

vina = sys.argv[1]
nproc = int(sys.argv[2]) if len(sys.argv) > 2 else max(1, (os.cpu_count() or 4) - 2)
RECS = ["6M2L", "6M20", "7CRZ", "4ZW9"]
ligs = [l.strip() for l in open("ligand_list.txt") if l.strip()]
jobs = [(r, l) for r in RECS for l in ligs]

def box(rec):
    d = dict(x.strip().split("=") for x in open(f"receptors/{rec}_box.txt") if "=" in x)
    return d

def run(job):
    rec, lig = job
    out = f"results/{rec}/{lig}_out.pdbqt"
    if os.path.exists(out) and os.path.getsize(out) > 0: return job, "skip"
    os.makedirs(f"results/{rec}", exist_ok=True)
    b = box(rec)
    cmd = [vina, "--receptor", f"receptors/{rec}.pdbqt", "--ligand", f"ligands_ext/{lig}.pdbqt",
           "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"], "--center_z", b["CENTER_Z"],
           "--size_x", b["SIZE_X"], "--size_y", b["SIZE_Y"], "--size_z", b["SIZE_Z"],
           "--cpu", "1", "--exhaustiveness", "16", "--num_modes", "9", "--seed", "42", "--out", out]
    try:
        with open(f"results/{rec}/{lig}_vina.log", "w") as lg:
            r = subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT, timeout=3000)
        if r.returncode != 0 and os.path.exists(out): os.remove(out)
        return job, "ok" if r.returncode == 0 else f"ERROR({r.returncode})"
    except subprocess.TimeoutExpired:
        if os.path.exists(out): os.remove(out)
        return job, "TIMEOUT"

t0 = time.time(); done = 0; bad = []
print(f"{len(jobs)} docking, {nproc} procesos en paralelo", flush=True)
with ThreadPoolExecutor(nproc) as ex:
    for f in as_completed([ex.submit(run, j) for j in jobs]):
        job, st = f.result(); done += 1
        if st not in ("ok", "skip"): bad.append((job, st)); print("!!", job, st, flush=True)
        if done % 10 == 0 or done == len(jobs):
            el = (time.time() - t0) / 60
            print(f"{done}/{len(jobs)}  {el:.1f} min transcurridos", flush=True)
print("FIN. fallidos:", bad)
print("salidas:", len(glob.glob("results/*/*_out.pdbqt")))
