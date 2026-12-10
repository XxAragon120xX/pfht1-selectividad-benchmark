#!/usr/bin/env python3
"""Desenlace primario del benchmark de selectividad PfHT1/GLUT1 (Ortiz 2015).

Correr desde la raiz PfHT1_paper:

    python scripts/analisis_primario.py
    python scripts/analisis_primario.py produccion/puntajes_largo_antes_swap.csv

Definicion (preespecificacion v1.1): Delta = puntaje(6M2L) - puntaje(6THA),
Vina, media de las 3 semillas; Delta < 0 = mejor en PfHT1.
Se compara contra log10 SI (GLUT1/PfHT) con Spearman, IC95 BCa con 10.000
remuestreos (scipy.stats.bootstrap, semilla 1). Acierto de signo: Delta < 0
cuando SI > 1 (selectivo) y Delta > 0 cuando SI < 1.
Solo los compuestos con SI definido (n=18).
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, bootstrap, binomtest

PUNTAJES = sys.argv[1] if len(sys.argv) > 1 else "produccion/puntajes_largo.csv"
ORTIZ = "datos/ortiz2015_pfht.csv"
PFHT, GLUT, FUNC = "6M2L", "6THA", "vina"
SEMILLA, N_BOOT = 1, 10000

o = pd.read_csv(ORTIZ)
o["lig"] = "ORT" + o["id"].astype(str)
o = o.dropna(subset=["SI_GLUT1_over_PfHT"]).reset_index(drop=True)
y = np.log10(o["SI_GLUT1_over_PfHT"].to_numpy())
si = o["SI_GLUT1_over_PfHT"].to_numpy()

d = pd.read_csv(PUNTAJES)
m = (d[d["funcion"] == FUNC]
     .groupby(["ligando", "receptor"])["score"].mean().unstack())
delta = (m[PFHT] - m[GLUT]).reindex(o["lig"]).to_numpy()
if np.isnan(delta).any():
    raise SystemExit("Faltan puntajes para algun ligando: " +
                     ", ".join(o["lig"][np.isnan(delta)]))

rho, p = spearmanr(delta, y)
ci = bootstrap((delta, y), lambda a, b: spearmanr(a, b)[0], paired=True,
               vectorized=False, method="BCa", n_resamples=N_BOOT,
               random_state=SEMILLA).confidence_interval

n = len(o)
k = int(((delta < 0) == (si > 1)).sum())
pb = binomtest(k, n, 0.5).pvalue          # dos colas
z = 1.959964
ph = k / n
den = 1 + z**2 / n
cen = (ph + z**2 / (2 * n)) / den
mar = z * np.sqrt(ph * (1 - ph) / n + z**2 / (4 * n**2)) / den

print(f"archivo: {PUNTAJES}")
print(f"n = {n}  ({PFHT} - {GLUT}, {FUNC}, media de semillas)")
print(f"rho(Delta, log10 SI) = {rho:+.3f}  p = {p:.3f}  "
      f"IC95 BCa [{ci.low:+.3f}, {ci.high:+.3f}]")
print(f"acierto de signo = {k}/{n}  binomial p = {pb:.3f}  "
      f"Wilson [{100*(cen-mar):.1f} %, {100*(cen+mar):.1f} %]")
