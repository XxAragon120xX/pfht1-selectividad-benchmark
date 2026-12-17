# -*- coding: utf-8 -*-
"""Consenso entre las doce combinaciones de protocolo.

Lectura segun controles/criterio_consenso.md, congelado y empujado en 9947773
(17 dic 2026 12:53:35 -05) ANTES de ejecutar este script. Las ramas de aquel criterio
no cubrieron el desenlace: ver controles/criterio_consenso_apendice.md.

    python scripts/analisis_consenso.py
"""
import os
import numpy as np, pandas as pd
from scipy.stats import spearmanr, norm

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
SEMILLA, B = 1, 10000
PF, HU, FN = ["6M2L", "6M20"], ["6THA", "7CRZ", "4ZW9"], ["vina", "vinardo"]


def bca(x, y, semilla=SEMILLA, B=B):
    th = spearmanr(x, y)[0]
    rng = np.random.default_rng(semilla); n = len(x); bs = np.empty(B)
    for i in range(B):
        k = rng.integers(0, n, n); bs[i] = spearmanr(x[k], y[k])[0]
    bs = bs[~np.isnan(bs)]
    fr = float(np.mean(bs < th)); z0 = norm.ppf(fr) if 0 < fr < 1 else 0.0
    jk = np.array([spearmanr(np.delete(x, i), np.delete(y, i))[0] for i in range(n)])
    dev = jk.mean() - jk
    s2 = (dev ** 2).sum()
    a = (dev ** 3).sum() / (6 * s2 ** 1.5) if s2 > 0 else 0.0
    q = []
    for p_ in (0.025, 0.975):
        z = norm.ppf(p_)
        q.append(float(np.percentile(bs, 100 * norm.cdf(z0 + (z0 + z) / (1 - a * (z0 + z))))))
    return th, q[0], q[1]


def main():
    d = pd.read_csv(os.path.join(RAIZ, "produccion", "puntajes_canonica.csv"))
    assert len(d) == 2370, "la tabla canonica no tiene 2370 filas: %d" % len(d)
    assert set(d.exhaustiveness) == {16} and set(d.prep_id) == {"prep0"}

    o = pd.read_csv(os.path.join(RAIZ, "datos", "ortiz2015_pfht.csv"))
    o = o.dropna(subset=["SI_GLUT1_over_PfHT"]).reset_index(drop=True)
    assert len(o) == 18, "esperaba 18 compuestos con SI, hay %d" % len(o)
    ligs = ["ORT%d" % i for i in o["id"]]
    y = np.log10(o["SI_GLUT1_over_PfHT"].to_numpy())
    sel = o["SI_GLUT1_over_PfHT"].to_numpy() > 1

    m = (d.groupby(["ligand_id", "receptor", "function"])["score_mode1"]
           .mean().unstack(["receptor", "function"]).loc[ligs])
    D = pd.DataFrame({"%s|%s|%s" % (f, p, h): m[(p, f)] - m[(h, f)]
                      for f in FN for p in PF for h in HU})
    assert D.shape == (18, 12), "esperaba 18x12, hay %s" % (D.shape,)

    lin = []
    lin.append("CONSENSO ENTRE PROTOCOLOS  (semilla %d, %d remuestreos BCa)" % (SEMILLA, B))
    lin.append("criterio: controles/criterio_consenso.md  (congelado en 9947773)")
    lin.append("apendice: controles/criterio_consenso_apendice.md")
    lin.append("")
    lin.append("Las doce combinaciones individuales")
    ind = []
    for c in D.columns:
        v = D[c].to_numpy(); r, p = spearmanr(v, y); s = int(((v < 0) == sel).sum())
        ind.append((c, r, p, s))
        lin.append("  %-22s rho %+0.3f  p %.3f  signo %2d/18" % (c, r, p, s))
    mejor_r = min(ind, key=lambda t: t[1]); peor_r = max(ind, key=lambda t: t[1])
    mejor_s = max(ind, key=lambda t: t[3]); peor_s = min(ind, key=lambda t: t[3])
    lin.append("")
    lin.append("  mejor rho %+0.3f (%s) | peor rho %+0.3f (%s)"
               % (mejor_r[1], mejor_r[0], peor_r[1], peor_r[0]))
    lin.append("  mejor signo %d/18 (%s) | peor signo %d/18 (%s)"
               % (mejor_s[3], mejor_s[0], peor_s[3], peor_s[0]))

    cons = D.mean(axis=1).to_numpy()
    r, lo, hi = bca(cons, y); s = int(((cons < 0) == sel).sum())
    lin.append("")
    lin.append("CONSENSO PRIMARIO: media sin pesos de los doce Delta-score")
    lin.append("  rho %+0.3f   IC95 BCa [%+0.3f, %+0.3f]   ancho %.2f" % (r, lo, hi, hi - lo))
    lin.append("  acierto de signo %d/18" % s)
    lin.append("  umbrales preespecificados rho <= -0.50 o signo >= 13/18: %s"
               % ("alcanzado" if (r <= -0.5 or s >= 13) else "no alcanzado"))

    rk = D.rank(axis=0).mean(axis=1).to_numpy()
    r2, p2 = spearmanr(rk, y)
    lin.append("")
    lin.append("CONSENSO SECUNDARIO (robustez): media de rangos")
    lin.append("  rho %+0.3f  p %.3f   (sin signo por construccion)" % (r2, p2))

    os.makedirs(os.path.join(RAIZ, "resultados"), exist_ok=True)
    sal = os.path.join(RAIZ, "resultados", "consenso.txt")
    open(sal, "w").write("\n".join(lin) + "\n")
    pd.DataFrame(ind, columns=["combinacion", "rho", "p", "signo_de_18"]).to_csv(
        os.path.join(RAIZ, "resultados", "consenso_combinaciones.csv"), index=False)
    print("\n".join(lin))
    print("\nescrito: %s" % sal)


if __name__ == "__main__":
    main()
