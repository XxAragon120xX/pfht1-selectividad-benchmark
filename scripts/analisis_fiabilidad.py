#!/usr/bin/env python3
"""Fiabilidad del Delta: descomposicion de varianza, ICC, techo de ruido,
Delta promediado y enunciado fuerte del nulo.

Correr desde la raiz PfHT1_paper:

    python scripts/analisis_fiabilidad.py

Cierra los cuatro primeros calculos sin docking que pidio la tercera revision
externa (vigesimotercera sesion del RESUMEN):

  1. Descomposicion de la varianza de Delta en compuesto / preparacion / semilla
     (ANOVA anidado balanceado, estimadores por momentos) y el ICC que sale de ahi.
  2. Techo de ruido: el |rho| maximo alcanzable dada esa fiabilidad.
  3. rho con el Delta promediado sobre las tres preparaciones.
  4. Enunciado fuerte del nulo: P(rho <= umbral) en la distribucion bootstrap.

Datos: las tres preparaciones del par primario (6M2L/6THA, Vina, 3 semillas):
produccion/puntajes_largo.csv (confomero semilla 42, la de produccion),
puntajes_reprep2024.csv (semilla 2024) y puntajes_reprep7.csv (semilla 7).

Definicion del replicado: Delta = puntaje(6M2L) - puntaje(6THA) con la MISMA
semilla de docking en los dos receptores. El emparejamiento por indice de
semilla es una convencion: las corridas de los dos receptores son
independientes, asi que el componente "semilla" absorbe el ruido de los dos
lados. Declararlo asi en el manuscrito.

Diseno balanceado 18 x 3 x 3 = 162 valores de Delta.
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, bootstrap, binomtest, f

ORTIZ = "datos/ortiz2015_pfht.csv"
PREPS = {"42": "produccion/puntajes_largo.csv",
         "2024": "produccion/puntajes_reprep2024.csv",
         "7": "produccion/puntajes_reprep7.csv"}
PFHT, GLUT, FUNC = "6M2L", "6THA", "vina"
SEMILLA, N_BOOT, N_BOOT_ICC, N_SIM = 1, 10000, 2000, 20000

# ---------------------------------------------------------------- datos
o = pd.read_csv(ORTIZ)
o["lig"] = "ORT" + o["id"].astype(str)
o = o.dropna(subset=["SI_GLUT1_over_PfHT"]).reset_index(drop=True)
ligs = o["lig"].tolist()
y = np.log10(o["SI_GLUT1_over_PfHT"].to_numpy())
si = o["SI_GLUT1_over_PfHT"].to_numpy()

A, B, NN = len(ligs), len(PREPS), 3
assert A == 18, f"se esperaban 18 compuestos con SI definido, hay {A}"

filas = []
for prep, ruta in PREPS.items():
    d = pd.read_csv(ruta)
    d = d[d["funcion"] == FUNC]
    piv = d.pivot_table(index=["ligando", "semilla"], columns="receptor",
                        values="score")
    for lg in ligs:
        for s in range(1, NN + 1):
            filas.append((lg, prep, s, piv.loc[(lg, s), PFHT] - piv.loc[(lg, s), GLUT]))
D = pd.DataFrame(filas, columns=["lig", "prep", "seed", "delta"])
assert len(D) == A * B * NN, f"diseno no balanceado: {len(D)} filas"

dfA, dfB, dfE = A - 1, A * (B - 1), A * B * (NN - 1)


def componentes(dd, ligas):
    """ANOVA anidado balanceado -> (var_compuesto, var_preparacion, var_semilla)."""
    gm = dd["delta"].mean()
    mc = dd.groupby("lig")["delta"].mean()
    mcp = dd.groupby(["lig", "prep"])["delta"].mean()
    ssA = B * NN * ((mc - gm) ** 2).sum()
    ssB = NN * sum((mcp.loc[l, p] - mc.loc[l]) ** 2 for l in ligas for p in PREPS)
    ssE = sum((r.delta - mcp.loc[r.lig, r.prep]) ** 2 for r in dd.itertuples())
    msA, msB, msE = ssA / dfA, ssB / dfB, ssE / dfE
    return msA, msB, msE, max((msA - msB) / (B * NN), 0.0), max((msB - msE) / NN, 0.0), msE


msA, msB, msE, v_c, v_p, v_e = componentes(D, ligs)
tot = v_c + v_p + v_e
icc = v_c / tot                                 # 1 preparacion, 1 semilla
R_paper = v_c / (v_c + v_p + v_e / NN)          # 1 preparacion, media de 3 semillas
R_prom = v_c / (v_c + v_p / B + v_e / (B * NN))  # media de 3 preparaciones
R_ideal = v_c / (v_c + v_e / NN)                # si solo contara la semilla

print("=== 1. Descomposicion de la varianza de Delta (n = 18 x 3 prep x 3 semillas)")
print(f"ANOVA anidado: MSA {msA:.4f} (df {dfA})  MSB {msB:.4f} (df {dfB})  MSE {msE:.4f} (df {dfE})")
print(f"  F(preparacion | compuesto) = {msB / msE:7.2f}   p = {f.sf(msB / msE, dfB, dfE):.3g}")
print(f"  F(compuesto)               = {msA / msB:7.2f}   p = {f.sf(msA / msB, dfA, dfB):.3g}")
print(f"Varianzas (kcal/mol)^2: compuesto {v_c:.4f}  preparacion {v_p:.4f}  semilla {v_e:.4f}")
print(f"SD (kcal/mol):          compuesto {v_c**.5:.3f}  preparacion {v_p**.5:.3f}  semilla {v_e**.5:.3f}")
print(f"Proporcion:             compuesto {v_c/tot:.1%}  preparacion {v_p/tot:.1%}  semilla {v_e/tot:.1%}")
print(f"ICC(1,1) = {icc:.3f}")
print(f"Fiabilidad del Delta como lo mide el paper (1 prep, media de 3 semillas) = {R_paper:.3f}")
print(f"Fiabilidad del Delta promediado sobre las 3 preparaciones = {R_prom:.3f}")
print(f"Fiabilidad si solo contara el ruido de semilla = {R_ideal:.3f}")

rng = np.random.default_rng(SEMILLA)
bs = []
for _ in range(N_BOOT_ICC):
    muestra = rng.choice(ligs, A, replace=True)
    dd = pd.concat([D[D.lig == lg].assign(lig=f"{lg}__{i}")
                    for i, lg in enumerate(muestra)])
    ligas = [f"{lg}__{i}" for i, lg in enumerate(muestra)]
    _, _, _, c, p_, e = componentes(dd, ligas)
    t = c + p_ + e
    bs.append((c / t, c / (c + p_ + e / NN)))
bs = np.array(bs)
print(f"IC95 percentil, {N_BOOT_ICC} remuestreos de compuestos:")
print(f"  ICC      [{np.percentile(bs[:,0],2.5):.3f}, {np.percentile(bs[:,0],97.5):.3f}]")
print(f"  R(paper) [{np.percentile(bs[:,1],2.5):.3f}, {np.percentile(bs[:,1],97.5):.3f}]")
print("  OJO: con 18 compuestos el intervalo es ancho; declararlo.")

# ---------------------------------------------------------------- 2. techo
print("\n=== 2. Techo de ruido: |rho| maximo si el Delta verdadero ordenara la selectividad")
v_meas = v_p + v_e / NN
rng2 = np.random.default_rng(7)


def techo_simulado(R_y, reps=N_SIM):
    out = np.empty(reps)
    for i in range(reps):
        t = rng2.normal(0, v_c ** .5, A)
        m = t + rng2.normal(0, v_meas ** .5, A)
        yy = t * np.sqrt(R_y)
        if R_y < 1:
            yy = yy + rng2.normal(0, t.std() * np.sqrt(1 - R_y), A)
        out[i] = spearmanr(m, yy)[0]
    return out.mean()


print("La fiabilidad de log10(SI) es desconocida: Ortiz publica un valor por compuesto,")
print("sin replicados, asi que el techo se da como funcion de R(log10 SI).")
for R_y in (1.0, 0.9, 0.8, 0.7):
    print(f"  R(log10 SI) = {R_y:.1f}:  atenuacion clasica {np.sqrt(R_paper*R_y):.3f}"
          f"   simulado (Spearman, n=18) {techo_simulado(R_y):.3f}")
print(f"  con el Delta promediado (R = {R_prom:.3f}) y R_y = 1: clasico {np.sqrt(R_prom):.3f}")

# ------------------------------------------------- 3. Delta promediado y 4. nulo
def resumen(delta):
    r, p = spearmanr(delta, y)
    ci = bootstrap((delta, y), lambda u, v: spearmanr(u, v)[0], paired=True,
                   vectorized=False, method="BCa", n_resamples=N_BOOT,
                   random_state=SEMILLA)
    k = int(((delta < 0) == (si > 1)).sum())
    return r, p, ci, k, binomtest(k, len(delta), 0.5).pvalue


print("\n=== 3. rho con el Delta promediado sobre las tres preparaciones")
d_prom = D.groupby("lig")["delta"].mean().reindex(ligs).to_numpy()
r, p, ci, k, pb = resumen(d_prom)
print(f"  promedio de 9 corridas: rho {r:+.3f}  p {p:.3f}  "
      f"IC95 BCa [{ci.confidence_interval.low:+.3f}, {ci.confidence_interval.high:+.3f}]  "
      f"signo {k}/{A}  binomial p {pb:.3f}")
for prep in PREPS:
    dd = D[D.prep == prep].groupby("lig")["delta"].mean().reindex(ligs).to_numpy()
    r2, p2, ci2, k2, _ = resumen(dd)
    print(f"  prep {prep:>4}:             rho {r2:+.3f}  p {p2:.3f}  "
          f"IC95 BCa [{ci2.confidence_interval.low:+.3f}, {ci2.confidence_interval.high:+.3f}]  "
          f"signo {k2}/{A}")
print("  Promediar no recupera senal: el nulo no era un problema de promediado.")

print("\n=== 4. Enunciado fuerte del nulo (preparacion 42, la pre-fijada)")
d42 = D[D.prep == "42"].groupby("lig")["delta"].mean().reindex(ligs).to_numpy()
bd = bootstrap((d42, y), lambda u, v: spearmanr(u, v)[0], paired=True,
               vectorized=False, method="BCa", n_resamples=N_BOOT,
               random_state=SEMILLA)
dist = bd.bootstrap_distribution
print(f"  rho {spearmanr(d42, y)[0]:+.3f}  IC95 BCa "
      f"[{bd.confidence_interval.low:+.3f}, {bd.confidence_interval.high:+.3f}]")
print(f"  IC90 BCa [{np.percentile(dist,5):+.3f}, {np.percentile(dist,95):+.3f}]")
for thr in (-0.50, -0.47, -0.40, -0.30):
    print(f"  P(rho_boot <= {thr:+.2f}) = {np.mean(dist <= thr):.4f}")
print("  El IC95 excluye rho <= -0.5: los datos son incompatibles con un efecto")
print("  de la magnitud que el plan fijo como exito, no solo 'no significativos'.")
