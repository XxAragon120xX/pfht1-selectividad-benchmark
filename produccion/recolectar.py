#!/usr/bin/env python3
"""Junta los puntajes del modo 1 de todas las salidas en un CSV largo.
Correr desde PfHT1_paper\\produccion:   python recolectar.py"""
import os, csv, glob
filas = []
for f in glob.glob(os.path.join("salidas", "*", "*", "*.pdbqt")):
    partes = f.split(os.sep)
    func, rec, nombre = partes[1], partes[2], os.path.basename(f)[:-6]
    lig, s = nombre.rsplit("_s", 1)
    sc = [float(l.split()[3]) for l in open(f) if l.startswith("REMARK VINA RESULT")]
    if sc: filas.append(dict(funcion=func, receptor=rec, ligando=lig, semilla=int(s), score=sc[0]))
filas.sort(key=lambda r: (r["funcion"], r["receptor"], r["ligando"], r["semilla"]))
with open("puntajes_largo.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["funcion", "receptor", "ligando", "semilla", "score"])
    w.writeheader(); w.writerows(filas)
print(len(filas), "corridas -> puntajes_largo.csv")
