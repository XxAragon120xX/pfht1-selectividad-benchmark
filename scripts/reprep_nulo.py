#!/usr/bin/env python3
"""Cambios de signo de Delta por repreparacion, contra lo que predice el ruido
de semilla solo.

Implementa la hipotesis nula de controles/criterio_repreparacion.md, congelada
antes de leer ningun puntaje de la repreparacion. Si repreparar no anadiera
nada mas alla del ruido entre semillas, la diferencia entre los dos Delta (cada
uno media de 3 semillas) se distribuiria por compuesto con

    sd_nula = sqrt(2) * sqrt( sd_6M2L^2/3 + sd_6THA^2/3 )

Se simulan 10.000 replicas (semilla 1) y se cuenta en cada una cuantos de los
18 cambian el signo de Delta. Eso da mediana, percentil 95 y un p de una cola
para el numero observado.

Correr desde la raiz PfHT1_paper, despues de produccion/run_repreparacion.py:

    python scripts\\reprep_nulo.py            <- semilla de confomero 2024
    python scripts\\reprep_nulo.py 7
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

RAIZ = Path(__file__).resolve().parent.parent
SEM = int(sys.argv[1]) if len(sys.argv) > 1 else 2024
PFHT, GLUT = "6M2L", "6THA"
NREP, SEMILLA_SIM = 10000, 1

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
    return (d.groupby(["ligando", "receptor"])["score"].mean().unstack(),
            d.groupby(["ligando", "receptor"])["score"].std().unstack())


m1, sd1 = cargar(RAIZ / "produccion" / "puntajes_largo.csv")
m2, sd2 = cargar(f2)

d42 = np.array([m1.loc[l, PFHT] - m1.loc[l, GLUT] for l in ligs])
dN = np.array([m2.loc[l, PFHT] - m2.loc[l, GLUT] for l in ligs])
# sd entre semillas de PRODUCCION: es la que la Tabla 12 ya reporta y la que
# define el ruido con el que se compara.
sdP = np.array([sd1.loc[l, PFHT] for l in ligs])
sdG = np.array([sd1.loc[l, GLUT] for l in ligs])
sd_nula = np.sqrt(2.0) * np.sqrt(sdP ** 2 / 3.0 + sdG ** 2 / 3.0)

cambia = (d42 < 0) != (dN < 0)
obs = int(cambia.sum())
n = len(ligs)

print("=" * 78)
print("CAMBIOS DE SIGNO DE DELTA FRENTE A LA NULA DE RUIDO DE SEMILLA")
print("Criterio congelado en controles/criterio_repreparacion.md")
print("=" * 78)
print("n = %d compuestos del conjunto de analisis, par %s / %s, Vina\n" % (n, PFHT, GLUT))
print("  %-7s %+9s %+9s %8s %9s  %s" % (
    "lig", "D_42", "D_%d" % SEM, "|dif|", "sd_nula", "signo"))
for i, l in enumerate(ligs):
    print("  %-7s %+9.3f %+9.3f %8.3f %9.3f  %s" % (
        l, d42[i], dN[i], abs(d42[i] - dN[i]), sd_nula[i],
        "CAMBIA" if cambia[i] else ""))

rng = np.random.default_rng(SEMILLA_SIM)
sim = d42[None, :] + rng.normal(0.0, sd_nula[None, :], size=(NREP, n))
flips_nula = ((d42[None, :] < 0) != (sim < 0)).sum(axis=1)
p95 = float(np.percentile(flips_nula, 95))
p_cola = float((flips_nula >= obs).mean())

dif = np.abs(d42 - dN)
sd_sem = np.maximum(sdP, sdG)

print("\n" + "-" * 78)
print("MAGNITUD")
print("  diferencia por repreparacion : mediana %.3f  maxima %.3f kcal/mol"
      % (np.median(dif), dif.max()))
print("  dispersion entre semillas    : mediana %.3f  maxima %.3f kcal/mol"
      % (np.median(sd_sem), sd_sem.max()))
razon = np.median(dif) / max(1e-9, np.median(sd_sem))
print("  razon de medianas            : %.1f veces" % razon)

print("\nCAMBIOS DE SIGNO")
print("  observados            : %d de %d" % (obs, n))
print("  nula (ruido de semilla): mediana %.0f, media %.2f, percentil 95 %.0f"
      % (np.median(flips_nula), flips_nula.mean(), p95))
print("  p de una cola P(nula >= observados) = %.4f" % p_cola)

print("\nRAMA D: concentracion en |Delta| pequeno")
rho_d, p_d = spearmanr(np.abs(d42), cambia.astype(float))
orden = np.argsort(np.abs(d42))
rank = {l: int(np.where(orden == i)[0][0]) + 1 for i, l in enumerate(ligs)}
print("  rho(|Delta_42|, cambia) = %+.3f  p %.3f" % (rho_d, p_d))
print("  |Delta_42| mediana: cambian %.3f  no cambian %.3f"
      % (np.median(np.abs(d42)[cambia]) if cambia.any() else float("nan"),
         np.median(np.abs(d42)[~cambia]) if (~cambia).any() else float("nan")))
if cambia.any():
    print("  puesto en el orden de |Delta_42| (1 = mas cercano a cero): %s"
          % ", ".join("%s:%d" % (l, rank[l]) for l in np.array(ligs)[cambia]))

print("\nRAMA C: el desenlace primario sobre el conjunto repreparado")
for nombre, d in (("confomero 42 (produccion)", d42), ("confomero %d" % SEM, dN)):
    rho, p = spearmanr(d, y)
    signo = int(np.sum((d < 0) == (si > 1)))
    print("  %-26s rho %+.3f  p %.3f  signo %d/%d" % (nombre, rho, p, signo, n))

print("\n" + "=" * 78)
print("APLICACION DEL CRITERIO CONGELADO")
rho_n, _ = spearmanr(dN, y)
signo_n = int(np.sum((dN < 0) == (si > 1)))
rama_c = abs(rho_n) >= 0.5 or signo_n >= 13
rama_b = obs > p95 or np.median(dif) > 2.0 * np.median(sd_sem)
print("  RAMA %s: %s" % ("B" if rama_b else "A",
      "la preparacion anade varianza por encima del ruido de semilla"
      if rama_b else
      "la preparacion NO se distingue del ruido de semilla -> ABLANDAR 3.8"))
print("  RAMA C: %s" % ("SE CUMPLE, el desenlace depende de la preparacion"
                        if rama_c else "no se cumple, el nulo sobrevive"))
print("  RAMA D: %s" % ("los cambios se concentran en |Delta| pequeno; "
                        "el conteo crudo no es evidencia por si solo"
                        if rho_d < -0.3 else
                        "los cambios NO se concentran solo en |Delta| pequeno"))
