#!/usr/bin/env python3
"""Cuanta varianza mete la PREPARACION, compuesto por compuesto.

Correr desde la raiz PfHT1_paper, despues de produccion/run_repreparacion.py:

    python scripts\\analisis_reprep.py            <- semilla de confomero 2024
    python scripts\\analisis_reprep.py 7

Compara produccion (confomero con semilla 42) contra la repreparacion, en el
par primario, y lo pone al lado de la varianza entre semillas de docking, que
es la que la Tabla 12 ya reporta. La pregunta: cuantos de los 18 cambian el
signo de Delta solo por repreparar.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, spearmanr

RAIZ = Path(__file__).resolve().parent.parent
SEM = int(sys.argv[1]) if len(sys.argv) > 1 else 2024
PFHT, GLUT = "6M2L", "6THA"

f2 = RAIZ / "produccion" / ("puntajes_reprep%d.csv" % SEM)
if not f2.exists():
    sys.exit("falta %s: correr primero produccion\\run_repreparacion.py" % f2)

o = pd.read_csv(RAIZ / "datos" / "ortiz2015_pfht.csv")
o["lig"] = "ORT" + o["id"].astype(str)
oa = o.dropna(subset=["SI_GLUT1_over_PfHT"]).reset_index(drop=True)
ligs = list(oa["lig"])
si = oa["SI_GLUT1_over_PfHT"].to_numpy()
y = np.log10(si)

def cargar(p):
    d = pd.read_csv(p)
    d = d[d.funcion == "vina"]
    med = d.groupby(["ligando", "receptor"])["score"].mean().unstack()
    sd = d.groupby(["ligando", "receptor"])["score"].std().unstack()
    return med, sd

m1, sd1 = cargar(RAIZ / "produccion" / "puntajes_largo.csv")
m2, sd2 = cargar(f2)

print("=" * 78)
print("VARIANZA DE PREPARACION  (confomero 42 frente a %d)" % SEM)
print("=" * 78)
print("Delta = puntaje(%s) - puntaje(%s), media de 3 semillas de docking\n" % (PFHT, GLUT))
print("  %-7s %9s %9s %8s   %8s %8s   %s" % (
    "lig", "Delta_42", "Delta_%d" % SEM, "dif", "sd_sem42", "sd_semN", "signo"))
cambios, difs, sds = [], [], []
for lig in ligs:
    d1 = m1.loc[lig, PFHT] - m1.loc[lig, GLUT]
    d2 = m2.loc[lig, PFHT] - m2.loc[lig, GLUT]
    s1 = float(np.nanmax([sd1.loc[lig, PFHT], sd1.loc[lig, GLUT]]))
    s2 = float(np.nanmax([sd2.loc[lig, PFHT], sd2.loc[lig, GLUT]]))
    cambia = (d1 < 0) != (d2 < 0)
    if cambia:
        cambios.append(lig)
    difs.append(abs(d1 - d2)); sds.append(max(s1, s2))
    print("  %-7s %+9.3f %+9.3f %8.3f   %8.3f %8.3f   %s" % (
        lig, d1, d2, abs(d1 - d2), s1, s2, "CAMBIA" if cambia else ""))

difs, sds = np.array(difs), np.array(sds)
print("\n" + "-" * 78)
print("Diferencia por repreparacion : mediana %.3f  maxima %.3f kcal/mol"
      % (np.median(difs), difs.max()))
print("Dispersion entre semillas    : mediana %.3f  maxima %.3f kcal/mol"
      % (np.median(sds), sds.max()))
print("Razon de medianas            : %.1f veces" % (np.median(difs) / max(1e-9, np.median(sds))))
print("\nCambian el signo de Delta: %d de %d  %s"
      % (len(cambios), len(ligs), ", ".join(cambios) if cambios else ""))

for nombre, m in (("confomero 42 (produccion)", m1), ("confomero %d" % SEM, m2)):
    d = np.array([m.loc[l, PFHT] - m.loc[l, GLUT] for l in ligs])
    rho, p = spearmanr(d, y)
    signo = int(np.sum((d < 0) == (si > 1)))
    print("\n%-26s rho %+.3f  p %.3f  signo %d/%d  (binomial p %.3f)"
          % (nombre, rho, p, signo, len(ligs), binomtest(signo, len(ligs), 0.5).pvalue))
print("\nLectura: si la diferencia por repreparacion es mucho mayor que la dispersion")
print("entre semillas, promediar semillas NO captura la incertidumbre real del puntaje,")
print("y eso es lo que hay que declarar en la seccion 3.8.")
