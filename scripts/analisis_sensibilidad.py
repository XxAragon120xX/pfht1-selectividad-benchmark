#!/usr/bin/env python3
"""Recalculo de los resultados que dependen de la asignacion de las filas 5 y 6.

Correr desde la raiz PfHT1_paper:

    python scripts/analisis_sensibilidad.py
    python scripts/analisis_sensibilidad.py 12        <- ids (columna id) de la piperazina basica

Parte 1: analisis secundario (-score en PfHT1 vs pIC50 PfHT), antes y despues.
Parte 2: IC95 BCa (10.000, semilla 1) de los controles de descriptores y del Delta.
Parte 3: subconjuntos de sensibilidad (Tabla 6) y candidatos a piperazina.
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, bootstrap

ARCHIVOS = {
    "antes": ("datos/ortiz2015_pfht_antes_swap.csv", "produccion/puntajes_largo_antes_swap.csv"),
    "ahora": ("datos/ortiz2015_pfht.csv", "produccion/puntajes_largo.csv"),
}


def carga(ruta_o, ruta_p):
    o = pd.read_csv(ruta_o)
    o["lig"] = "ORT" + o["id"].astype(str)
    d = pd.read_csv(ruta_p)
    m = (d[d["funcion"] == "vina"]
         .groupby(["ligando", "receptor"])["score"].mean().unstack())
    return o, m


def ci_bca(x, y):
    r = bootstrap((np.asarray(x, float), np.asarray(y, float)),
                  lambda a, b: spearmanr(a, b)[0], paired=True,
                  vectorized=False, method="BCa", n_resamples=10000,
                  random_state=1)
    return r.confidence_interval.low, r.confidence_interval.high


print("=== Parte 1: -score (PfHT1) vs pIC50 PfHT ===")
for t, (a, b) in ARCHIVOS.items():
    o, m = carga(a, b)
    x = -np.log10(pd.to_numeric(o["IC50_PfHT_uM"], errors="coerce").to_numpy())
    for rec in ["6M2L", "6M20"]:
        s = -m[rec].reindex(o["lig"]).to_numpy()
        for nom, k in [("IC50 definido", ~np.isnan(x)),
                       ("SI definido", o["SI_GLUT1_over_PfHT"].notna().to_numpy())]:
            r, p = spearmanr(s[k], x[k])
            print(f"{t:6s} {rec} {nom:14s} n={int(k.sum()):2d} rho={r:+.3f} p={p:.3f}")

print("\n=== Parte 2: IC95 BCa, datos corregidos, n=18 ===")
o, m = carga(*ARCHIVOS["ahora"])
k = o["SI_GLUT1_over_PfHT"].notna().to_numpy()
y = np.log10(o["SI_GLUT1_over_PfHT"].to_numpy()[k])
delta = (m["6M2L"] - m["6THA"]).reindex(o["lig"]).to_numpy()[k]
for nom, x in [("hac", o["hac"].to_numpy()[k]), ("mw", o["mw"].to_numpy()[k]),
               ("delta", delta)]:
    r, p = spearmanr(x, y)
    lo, hi = ci_bca(x, y)
    print(f"{nom:6s} rho={r:+.3f} p={p:.3f} IC95 [{lo:+.3f}, {hi:+.3f}]")

print("\n=== Parte 3: subconjuntos (datos corregidos) ===")
oo = o[k].reset_index(drop=True)
si = oo["SI_GLUT1_over_PfHT"].to_numpy()


def fila(nombre, mask):
    dd, yy, ss = delta[mask], y[mask], si[mask]
    r, p = spearmanr(dd, yy)
    acc = int(((dd < 0) == (ss > 1)).sum())
    print(f"{nombre:42s} n={int(mask.sum()):2d} rho={r:+.3f} p={p:.3f} signo {acc}/{int(mask.sum())}")


todos = np.ones(len(oo), bool)
trans = oo["id"].isin([5, 6]).to_numpy()
fila("Todos (primario)", todos)
fila("Sin las dos filas transpuestas (5, 6)", ~trans)

pip_ids = [int(v) for v in sys.argv[1:]]
try:
    from rdkit import Chem
    patt = Chem.MolFromSmarts("[NX3;R]1CC[NX3;R]CC1")
    cand = [int(i) for i, s in zip(oo["id"], oo["smiles"])
            if (mm := Chem.MolFromSmiles(s)) is not None and mm.HasSubstructMatch(patt)]
    print("Candidatos con anillo de piperazina (ids):", cand)
except ImportError:
    print("rdkit no disponible: pasa los ids de la piperazina como argumento")
if pip_ids:
    pip = oo["id"].isin(pip_ids).to_numpy()
    fila(f"Sin la piperazina basica {pip_ids}", ~pip)
    fila("Sin las tres", ~(trans | pip))
