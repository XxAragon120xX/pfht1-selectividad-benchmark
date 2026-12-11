#!/usr/bin/env python3
"""Compara las preparaciones disponibles del par primario y aplica la adenda de
controles/criterio_repreparacion.md.

Produccion = confomero ETKDG semilla 42 (produccion/puntajes_largo.csv).
Repreparaciones = produccion/puntajes_reprep<semilla>.csv.

    python scripts\\comparar_preparaciones.py
"""
import glob, os, re, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PFHT, GLUT, NBOOT = "6M2L", "6THA", 10000

o = pd.read_csv(os.path.join(RAIZ, "datos", "ortiz2015_pfht.csv"))
o["lig"] = "ORT" + o["id"].astype(str)
oa = o.dropna(subset=["SI_GLUT1_over_PfHT"]).reset_index(drop=True)

def carga(p):
    d = pd.read_csv(p); d = d[d.funcion == "vina"]
    return d.groupby(["ligando", "receptor"])["score"].mean().unstack()

preps = [("42 (produccion)", carga(os.path.join(RAIZ, "produccion", "puntajes_largo.csv")))]
for f in sorted(glob.glob(os.path.join(RAIZ, "produccion", "puntajes_reprep*.csv"))):
    s = re.search(r"reprep(\d+)\.csv$", f)
    preps.append((s.group(1), carga(f)))
print("=" * 78)
print("COMPARACION DE PREPARACIONES  (%d disponibles)" % len(preps))
print("Adenda de controles/criterio_repreparacion.md")
print("=" * 78)

print("\nDESENLACE PRIMARIO, n=18, par %s/%s, Vina" % (PFHT, GLUT))
print("  %-18s %9s %8s %8s" % ("confomero", "rho", "p", "signo"))
ligs18 = [l for l in oa["lig"]]
si = oa["SI_GLUT1_over_PfHT"].to_numpy(); y = np.log10(si)
alcanza = []
for nom, m in preps:
    d = np.array([m.loc[l, PFHT] - m.loc[l, GLUT] for l in ligs18])
    r, p = spearmanr(d, y); sg = int(np.sum((d < 0) == (si > 1)))
    alcanza.append(abs(r) >= 0.5 or sg >= 13)
    print("  %-18s %+9.3f %8.3f %6d/18" % (nom, r, p, sg))
print("  -> umbrales pre-especificados alcanzados por %d de %d preparaciones"
      % (sum(alcanza), len(preps)))

print("\nSESGO POR TAMANO, Ortiz n=21")
print("  %-18s %9s %9s %9s %11s" % ("confomero", "D vs HAC", "6M2L", "6THA", "dif pareada"))
rng = np.random.default_rng(1)
sig = 0; rangos = []
for nom, m in preps:
    ligs = [l for l in o["lig"] if l in m.index]
    hac = o.set_index("lig").loc[ligs, "hac"].to_numpy()
    a = np.array([m.loc[l, PFHT] for l in ligs]); b = np.array([m.loc[l, GLUT] for l in ligs])
    d = a - b
    rD = spearmanr(d, hac)[0]; rangos.append(rD)
    ra, rb = spearmanr(a, hac)[0], spearmanr(b, hac)[0]
    difs = []
    for _ in range(NBOOT):
        i = rng.integers(0, len(hac), len(hac))
        if len(set(hac[i])) < 3: continue
        difs.append(spearmanr(a[i], hac[i])[0] - spearmanr(b[i], hac[i])[0])
    difs = np.array(difs)
    pb = 2 * min((difs >= 0).mean(), (difs <= 0).mean())
    if pb < 0.05: sig += 1
    print("  %-18s %+9.3f %+9.3f %+9.3f  %+.3f p %.4f%s"
          % (nom, rD, ra, rb, ra - rb, pb, "  *" if pb < 0.05 else ""))

print("\n" + "=" * 78)
print("APLICACION DE LA ADENDA")
print("  rho(Delta, HAC) entre preparaciones: de %+.3f a %+.3f  (rango %.3f)"
      % (min(rangos), max(rangos), max(rangos) - min(rangos)))
print("  bootstrap pareado 6M2L vs 6THA significativo en %d de %d preparaciones"
      % (sig, len(preps)))
if len(preps) < 3:
    print("  -> faltan preparaciones para aplicar la adenda (pide 3)")
elif sig == len(preps):
    print("  -> 3 de 3: EL DIAGNOSTICO AGUANTA. 3.6 se mantiene y se le anade la dispersion.")
elif sig == len(preps) - 1:
    print("  -> 2 de 3: AGUANTA CON RESERVA. Matizar 3.6; la recomendacion de las")
    print("     Conclusiones pasa a exigir preparaciones independientes.")
else:
    print("  -> 1 de 3: HALLAZGO ESPECIFICO DE UNA PREPARACION. Reescribir 3.6 y")
    print("     retirar del Abstract la frase del diagnostico de dos correlaciones.")
print("\n  El desenlace primario del paper sigue siendo el de produccion.")
