#!/usr/bin/env python3
"""Aplica el criterio congelado de controles/criterio_multiconformero.md a
produccion/puntajes_multiconf.csv. No elige nada: solo lee y dictamina.

    python scripts\\analisis_multiconformero.py

Reglas de agregacion, fijadas en el criterio ANTES de correr:
  primaria   Delta_best10 = min(6M2L) - min(6THA)   sobre los 10 confomeros
  secundaria Delta_mean10 = mean(6M2L) - mean(6THA)
Dispersion: mitades disjuntas por indice par/impar, Delta_best5 en cada una.
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, bootstrap, binomtest

PUNTAJES = "produccion/puntajes_multiconf.csv"
ORTIZ = "datos/ortiz2015_pfht.csv"
PFHT, GLUT, FUNC = "6M2L", "6THA", "vina"
SEMILLA, N_BOOT, N_CONF = 1, 10000, 10
# publicadas en 3.8, para el umbral de magnitud del criterio
MEDIANA_42_2024, MEDIANA_42_7 = 0.469, 0.164
CAMBIOS_CONF_UNICO = "4-5 de 18"

o = pd.read_csv(ORTIZ)
o["lig"] = "ORT" + o["id"].astype(str)
o = o.dropna(subset=["SI_GLUT1_over_PfHT"]).reset_index(drop=True)
y = np.log10(o["SI_GLUT1_over_PfHT"].to_numpy())
si = o["SI_GLUT1_over_PfHT"].to_numpy()
assert len(o) == 18, "GUARDIA n=18: el conjunto de analisis es %d" % len(o)

d = pd.read_csv(PUNTAJES)
d = d[d["funcion"] == FUNC]
esperadas = 21 * N_CONF * 2
assert len(d) == esperadas, "GUARDIA: %d filas, esperadas %d (trampa 12)" % (len(d), esperadas)
piv = d.pivot_table(index=["ligando", "confomero"], columns="receptor", values="score")
for rec in (PFHT, GLUT):
    assert rec in piv.columns, "falta el receptor " + rec

def agrega(ligs, confs, como):
    """Delta por compuesto, agregando los confomeros 'confs' con 'como'."""
    out = []
    for l in ligs:
        sub = piv.loc[l].reindex(confs)
        assert not sub[[PFHT, GLUT]].isna().any().any(), "faltan puntajes en " + l
        a = sub[PFHT].min() if como == "best" else sub[PFHT].mean()
        b = sub[GLUT].min() if como == "best" else sub[GLUT].mean()
        out.append(a - b)
    return np.array(out)

def primario(delta, etiqueta):
    rho, p = spearmanr(delta, y)
    ci = bootstrap((delta, y), lambda a, b: spearmanr(a, b)[0], paired=True,
                   vectorized=False, method="BCa", n_resamples=N_BOOT,
                   random_state=SEMILLA).confidence_interval
    k = int(((delta < 0) == (si > 1)).sum())
    pb = binomtest(k, len(delta), 0.5).pvalue
    print("%-34s rho = %+.3f  p = %.3f  IC95 BCa [%+.3f, %+.3f]  signo %d/%d  (binomial p %.3f)"
          % (etiqueta, rho, p, ci.low, ci.high, k, len(delta), pb))
    return rho, k

ligs = list(o["lig"])
todos = list(range(N_CONF))
print("=" * 78)
print("MULTICONFOMERO — criterio: controles/criterio_multiconformero.md")
print("=" * 78)
print("n = 18, par primario %s - %s, Vina, %d confomeros, 1 semilla de docking\n"
      % (PFHT, GLUT, N_CONF))

rho_b, k_b = primario(agrega(ligs, todos, "best"), "PRIMARIA  mejor de los 10")
rho_m, k_m = primario(agrega(ligs, todos, "mean"), "secundaria  media de los 10")

# ------------------------------------------------ dispersion, mitades disjuntas
pares = [c for c in todos if c % 2 == 0]
impares = [c for c in todos if c % 2 == 1]
dp = agrega(ligs, pares, "best")
di = agrega(ligs, impares, "best")
cambios = int(((dp < 0) != (di < 0)).sum())
mediana = float(np.median(np.abs(dp - di)))
maximo = float(np.abs(dp - di).max())
umbral_mag = min(MEDIANA_42_2024, MEDIANA_42_7) / 2

print("\n--- dispersion entre mitades disjuntas de 5 confomeros ---")
print("cambios de signo de Delta: %d de 18   (confomero unico: %s)"
      % (cambios, CAMBIOS_CONF_UNICO))
print("mediana |Delta_par - Delta_impar| = %.3f kcal/mol   maxima %.3f" % (mediana, maximo))
print("umbrales del criterio: cambios <= 2 de 18  Y  mediana <= %.3f" % umbral_mag)
baja_cuenta = cambios <= 2
baja_magnitud = mediana <= umbral_mag
baja = baja_cuenta and baja_magnitud
print("cuenta: %s   magnitud: %s   ->  %s"
      % ("baja" if baja_cuenta else "NO baja",
         "baja" if baja_magnitud else "NO baja",
         "BAJA MATERIALMENTE" if baja else
         ("reduccion PARCIAL" if (baja_cuenta or baja_magnitud) else "NO baja")))

# ------------------------------------------------ veredicto
print("\n" + "=" * 78)
print("VEREDICTO POR EL CRITERIO CONGELADO")
print("=" * 78)
if rho_b <= -0.5 and k_b >= 13:
    print("RAMA A — el remedio funciona. rho <= -0.5 y signo >= 13/18.")
    print("  El acoplamiento multiconformero recupera la prediccion de selectividad.")
    print("  Cambia Abstract, Conclusiones y la segunda recomendacion.")
    print("  Declarar: post hoc respecto del plan original; un solo blanco no generaliza.")
elif rho_b >= 0.5:
    print("RAMA D — senal del signo equivocado. rho >= +0.5.")
    print("  Se reporta tal cual, sin llamarlo remedio, y se declara la direccion.")
elif baja:
    print("RAMA B — estabiliza sin crear senal.")
    print("  El nulo NO es un artefacto de la preparacion: sobrevive a la correccion")
    print("  que elimina la mayor parte de esa varianza. Refuerza 3.9.")
    print("  Recomendacion: acople varios confomeros, pero no espere que rescate")
    print("  una diferencia de puntajes.")
else:
    print("RAMA C — no cambia nada.")
    if baja_cuenta or baja_magnitud:
        print("  (reduccion PARCIAL de la dispersion: se reporta la cifra, pero por el")
        print("   criterio manda C para la recomendacion.)")
    print("  La cantidad es irreparable para este blanco con esta familia de funciones.")
    print("  La recomendacion se endurece.")
print("\nEl desenlace primario pre-especificado del paper NO se toca: sigue siendo")
print("la preparacion 42, rho = -0.031. Esto es un control adicional.")
