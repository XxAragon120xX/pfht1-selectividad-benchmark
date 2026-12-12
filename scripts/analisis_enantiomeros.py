#!/usr/bin/env python3
"""Cuanto se mueve el desenlace primario si cambia la estereoquimica de los
tres compuestos cuyo centro no esta declarado.

Correr desde la raiz PfHT1_paper, despues de controles/prep_dock_enantiomeros.py:

    python scripts\\analisis_enantiomeros.py

Recorre las 2^3 = 8 combinaciones de asignacion R/S para ORT10, ORT11 y ORT12,
sustituyendo sus puntajes en el desenlace primario (Delta = 6M2L - 6THA, Vina,
media de 3 semillas, contra log10 SI, n = 18) y reporta el RANGO de rho y del
acierto de signo. Si las 8 caen dentro del nulo, el resultado no depende de la
estereoquimica y la limitacion queda acotada.

Entradas: produccion/puntajes_largo.csv, controles/puntajes_enantiomeros.csv,
          datos/ortiz2015_pfht.csv
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, spearmanr

RAIZ = Path(__file__).resolve().parent.parent
PFHT, GLUT, FUNC = "6M2L", "6THA", "vina"
OBJETIVO = {"ORT10": "F052-1406", "ORT11": "F052-1336", "ORT12": "F052-1303"}
UMBRAL_SIGNO = 13

enant = RAIZ / "controles" / "puntajes_enantiomeros.csv"
if not enant.exists():
    sys.exit("falta %s: correr primero controles\\prep_dock_enantiomeros.py" % enant)

o = pd.read_csv(RAIZ / "datos" / "ortiz2015_pfht.csv")
o["lig"] = "ORT" + o["id"].astype(str)
o = o.dropna(subset=["SI_GLUT1_over_PfHT"]).reset_index(drop=True)
y = np.log10(o["SI_GLUT1_over_PfHT"].to_numpy())
si = o["SI_GLUT1_over_PfHT"].to_numpy()
ligs = list(o["lig"])

base = pd.read_csv(RAIZ / "produccion" / "puntajes_largo.csv")
base = base[base.funcion == FUNC].groupby(["ligando", "receptor"])["score"].mean().unstack()
ext = pd.read_csv(enant)
ext = ext[ext.funcion == FUNC].groupby(["ligando", "receptor"])["score"].mean().unstack()

faltan = [l for l in OBJETIVO for suf in ("_R", "_S") if l + suf not in ext.index]
if faltan:
    sys.exit("faltan puntajes de: %s" % ", ".join(sorted(set(faltan))))


def resultado(asignacion):
    """asignacion: dict ORTxx -> 'R' o 'S'. None = como esta en produccion."""
    d = []
    for lig in ligs:
        if asignacion and lig in asignacion:
            fila = ext.loc["%s_%s" % (lig, asignacion[lig])]
        else:
            fila = base.loc[lig]
        d.append(fila[PFHT] - fila[GLUT])
    d = np.array(d)
    rho, p = spearmanr(d, y)
    signo = int(np.sum((d < 0) == (si > 1)))
    pb = binomtest(signo, len(d), 0.5).pvalue
    return rho, p, signo, pb


print("=" * 74)
print("SENSIBILIDAD A LA ESTEREOQUIMICA NO DECLARADA")
print("=" * 74)
print("Compuestos: %s" % ", ".join("%s (%s)" % (k, v) for k, v in OBJETIVO.items()))
print("Desenlace primario: rho(Delta[%s-%s], log10 SI), n = %d" % (PFHT, GLUT, len(ligs)))

dentro = [l for l in OBJETIVO if l in ligs]
fuera = [l for l in OBJETIVO if l not in ligs]
print("\nEn el conjunto de analisis (SI definido): %s" % (", ".join(dentro) or "ninguno"))
if fuera:
    print("FUERA del conjunto de analisis, su asignacion NO cambia nada: %s" % ", ".join(fuera))
    print("  (no tienen SI definido, asi que no entran en el desenlace primario;")
    print("   por eso varias de las 8 combinaciones salen identicas)")

rho0, p0, s0, pb0 = resultado(None)
print("\nComo esta publicado (estereoquimica sin declarar):")
print("  rho %+.3f  p %.3f  signo %d/%d" % (rho0, p0, s0, len(ligs)))

print("\n" + "-" * 74)
print("ATENCION, esto no es la estereoquimica: PRODUCCION frente a REDOCKING")
print("Delta = puntaje(%s) - puntaje(%s), media de 3 semillas" % (PFHT, GLUT))
print("  %-7s %11s %10s %10s %12s" % ("lig", "produccion", "R", "S", "|R-S|"))
for lig in OBJETIVO:
    dp = base.loc[lig, PFHT] - base.loc[lig, GLUT]
    dR = ext.loc[lig + "_R", PFHT] - ext.loc[lig + "_R", GLUT]
    dS = ext.loc[lig + "_S", PFHT] - ext.loc[lig + "_S", GLUT]
    marca = ""
    if lig in ligs and (dp < 0) != (dR < 0):
        marca = "  <-- CAMBIA EL SIGNO DE DELTA"
    print("  %-7s %+11.4f %+10.4f %+10.4f %12.4f%s" % (lig, dp, dR, dS, abs(dR - dS), marca))
print("  La diferencia entre los dos enantiomeros es MUCHO menor que la que hay entre")
print("  produccion y cualquiera de los dos. Eso no es estereoquimica: es el confomero")
print("  de partida. Compararlo con la varianza entre semillas de la Tabla 12.")

print("\n" + "-" * 74)
print("Las 8 combinaciones (solo %d son distintas: las de %s):"
      % (2 ** len(dentro), ", ".join(dentro) or "ninguna"))
print("  %-6s %-6s %-6s %9s %8s %9s" % ("ORT10", "ORT11", "ORT12", "rho", "p", "signo"))
filas = []
for combo in itertools.product("RS", repeat=3):
    asig = dict(zip(OBJETIVO, combo))
    rho, p, signo, pb = resultado(asig)
    filas.append((combo, rho, p, signo, pb))
    print("  %-6s %-6s %-6s %+9.3f %8.3f %6d/%d" % (*combo, rho, p, signo, len(ligs)))

rhos = [f[1] for f in filas]
signos = [f[3] for f in filas]
ps = [f[2] for f in filas]
print("\n" + "-" * 74)
print("RANGO sobre las 8 combinaciones:")
print("  rho   de %+.3f a %+.3f   (publicado %+.3f)" % (min(rhos), max(rhos), rho0))
print("  signo de %d/%d a %d/%d    (publicado %d/%d, umbral %d/%d)"
      % (min(signos), len(ligs), max(signos), len(ligs), s0, len(ligs),
         UMBRAL_SIGNO, len(ligs)))
print("  p minimo %.3f" % min(ps))
cumple = [f for f in filas if abs(f[1]) >= 0.5 or f[3] >= UMBRAL_SIGNO]
if cumple:
    print("\n  ATENCION: %d de 8 combinaciones alcanzarian algun criterio de exito."
          % len(cumple))
    print("  La estereoquimica SI cambia la conclusion. Hay que resolverla antes de enviar.")
else:
    print("\n  Ninguna de las 8 alcanza |rho| >= 0.5 ni %d/%d de acierto de signo."
          % (UMBRAL_SIGNO, len(ligs)))
    print("  El nulo NO depende de la estereoquimica: esa limitacion queda acotada.")
    print("  PERO mirar el bloque de produccion-vs-redocking de arriba antes de escribir")
    print("  nada: si Delta se mueve mas al repreparar que al cambiar de enantiomero,")
    print("  lo que hay que declarar es la varianza de preparacion, no la estereoquimica.")
