#!/usr/bin/env python3
"""Reevalua con GNINA (CNN) las 9 poses de cada docking, sin reoptimizar (--score_only).
Uso (en ~/docking/mendieta_docking/ext_validation, con GNINA=./gnina):  python3 rescore_gnina.py
Salida: rescore_gnina.csv  (reanudable). Columnas:
  rec,id, cnn_aff_best (mejor CNNaffinity de las 9 poses; mayor = mejor), cnn_score_best (mejor CNNscore, 0-1),
  cnn_aff_mode1 (pose 1), vina_best (mejor 'Affinity' de GNINA/Vina, kcal/mol), score_neg (= -cnn_aff_best, para analizar como los otros: menor = mejor)"""
import os, re, glob, csv, subprocess, sys
GN = os.environ.get("GNINA", "./gnina")
RECS = ["6M2L", "6M20", "7CRZ", "4ZW9"]
box = {r: dict(x.strip().split("=") for x in open(f"receptors/{r}_box.txt") if "=" in x) for r in RECS}
done = set()
if os.path.exists("rescore_gnina.csv"):
    done = {(r["rec"], r["id"]) for r in csv.DictReader(open("rescore_gnina.csv"))}
files = [(r, f) for r in RECS for f in sorted(glob.glob(f"results/{r}/*_out.pdbqt"))]
new = not os.path.exists("rescore_gnina.csv")
out = open("rescore_gnina.csv", "a", newline=""); w = csv.writer(out)
if new: w.writerow(["rec", "id", "cnn_aff_best", "cnn_score_best", "cnn_aff_mode1", "vina_best", "score_neg"])
n = bad = 0
for rec, f in files:
    lig = os.path.basename(f).replace("_out.pdbqt", "")
    if (rec, lig) in done: continue
    b = box[rec]
    cmd = [GN, "-r", f"receptors/{rec}.pdbqt", "-l", f, "--score_only", "--cnn_scoring", "rescore",
           "--autobox_ligand", f"receptors/{rec}_box.txt"] if False else \
          [GN, "-r", f"receptors/{rec}.pdbqt", "-l", f, "--score_only", "--cnn_scoring", "rescore"]
    t = subprocess.run(cmd, capture_output=True, text=True).stdout
    aff = [float(x) for x in re.findall(r"CNNaffinity:\s*(-?\d+\.?\d*)", t)]
    sco = [float(x) for x in re.findall(r"CNNscore:\s*(-?\d+\.?\d*)", t)]
    vin = [float(x) for x in re.findall(r"Affinity:\s*(-?\d+\.?\d*)", t)]
    if not aff: bad += 1; print("sin puntaje:", rec, lig, flush=True); continue
    w.writerow([rec, lig, max(aff), max(sco) if sco else "", aff[0], min(vin) if vin else "", -max(aff)]); out.flush()
    n += 1
    if n % 16 == 0: print(f"{n}/{len(files)-len(done)}", flush=True)
print("listo;", n, "ok;", bad, "sin puntaje")
