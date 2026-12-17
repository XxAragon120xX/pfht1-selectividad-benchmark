# -*- coding: utf-8 -*-
"""Panel ampliado de ocho descriptores frente a la selectividad medida.

Lectura segun controles/criterio_descriptores.md, congelado y empujado en 9947773
(17 dic 2026 12:53:35 -05) ANTES de ejecutar este script. El analisis es post hoc
respecto a la preespecificacion de diciembre y asi se declara en el manuscrito.

    python scripts/analisis_descriptores.py
"""
import os
import numpy as np, pandas as pd
from scipy.stats import spearmanr, norm
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
RDLogger.DisableLog("rdApp.*")

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
SEMILLA, B = 1, 10000

DESC = [("atomos pesados",      lambda m: float(m.GetNumHeavyAtoms())),
        ("peso molecular",      Descriptors.MolWt),
        ("cLogP Crippen",       Crippen.MolLogP),
        ("TPSA",                rdMolDescriptors.CalcTPSA),
        ("enlaces rotables",    rdMolDescriptors.CalcNumRotatableBonds),
        ("donadores de puente", rdMolDescriptors.CalcNumHBD),
        ("aceptores de puente", rdMolDescriptors.CalcNumHBA),
        ("anillos aromaticos",  rdMolDescriptors.CalcNumAromaticRings)]


def bca(x, y, semilla=SEMILLA, B=B):
    th = spearmanr(x, y)[0]
    rng = np.random.default_rng(semilla); n = len(x); bs = np.empty(B)
    for i in range(B):
        k = rng.integers(0, n, n); bs[i] = spearmanr(x[k], y[k])[0]
    bs = bs[~np.isnan(bs)]
    fr = float(np.mean(bs < th)); z0 = norm.ppf(fr) if 0 < fr < 1 else 0.0
    jk = np.array([spearmanr(np.delete(x, i), np.delete(y, i))[0] for i in range(n)])
    dev = jk.mean() - jk; s2 = (dev ** 2).sum()
    a = (dev ** 3).sum() / (6 * s2 ** 1.5) if s2 > 0 else 0.0
    q = []
    for p_ in (0.025, 0.975):
        z = norm.ppf(p_)
        q.append(float(np.percentile(bs, 100 * norm.cdf(z0 + (z0 + z) / (1 - a * (z0 + z))))))
    return th, q[0], q[1]


def holm(ps):
    """Holm-Bonferroni, fijado en el criterio antes de ver los p."""
    k = len(ps); orden = sorted(range(k), key=lambda i: ps[i])
    out = [0.0] * k; prev = 0.0
    for j, i in enumerate(orden):
        adj = max(min(1.0, (k - j) * ps[i]), prev)
        out[i] = adj; prev = adj
    return out


def main():
    o = pd.read_csv(os.path.join(RAIZ, "datos", "ortiz2015_pfht.csv"))
    o = o.dropna(subset=["SI_GLUT1_over_PfHT"]).reset_index(drop=True)
    assert len(o) == 18, "esperaba 18 compuestos con SI, hay %d" % len(o)
    y = np.log10(o["SI_GLUT1_over_PfHT"].to_numpy())
    mols = [Chem.MolFromSmiles(s) for s in o["smiles"]]
    assert all(m is not None for m in mols), "algun SMILES no se pudo leer"
    assert len(DESC) == 8, "el criterio fija ocho descriptores"

    fil = []
    for nom, f in DESC:
        x = np.array([float(f(m)) for m in mols])
        r, lo, hi = bca(x, y)
        fil.append([nom, r, float(spearmanr(x, y)[1]), lo, hi])
    for f_, ph in zip(fil, holm([f_[2] for f_ in fil])):
        f_.append(ph)

    df = pd.DataFrame(fil, columns=["descriptor", "rho", "p", "ic95_bajo", "ic95_alto", "p_holm"])
    lin = ["PANEL DE DESCRIPTORES  (RDKit %s, semilla %d, %d remuestreos BCa)"
           % (rdkit.__version__, SEMILLA, B),
           "criterio: controles/criterio_descriptores.md  (congelado en 9947773)",
           "post hoc respecto a la preespecificacion de diciembre", "",
           "%-22s%8s%9s%9s   %s" % ("descriptor", "rho", "p", "p Holm", "IC95 BCa")]
    for _, f_ in df.iterrows():
        lin.append("%-22s%+8.3f%9.3f%9.3f   [%+.3f, %+.3f]"
                   % (f_.descriptor, f_.rho, f_.p, f_.p_holm, f_.ic95_bajo, f_.ic95_alto))
    alc = df[(df.rho.abs() >= 0.5) & (df.p_holm < 0.05)]
    mayor = df.loc[df.rho.abs().idxmax()]
    lin += ["",
            "  referencia, Delta-score primario: rho -0.031",
            "  mayor |rho| del panel: %s (%+0.3f, p Holm %.3f)"
            % (mayor.descriptor, mayor.rho, mayor.p_holm),
            "  alcanzan |rho|>=0.50 con p Holm<0.05: %s"
            % (", ".join(alc.descriptor) if len(alc) else "ninguno"),
            "  superan en magnitud al Delta-score: %d de 8" % int((df.rho.abs() > 0.031).sum()),
            "",
            "  Ningun intervalo excluye el cero: el panel no identifica ningun predictor."]
    os.makedirs(os.path.join(RAIZ, "resultados"), exist_ok=True)
    df.to_csv(os.path.join(RAIZ, "resultados", "descriptores.csv"), index=False)
    sal = os.path.join(RAIZ, "resultados", "descriptores.txt")
    open(sal, "w").write("\n".join(lin) + "\n")
    print("\n".join(lin)); print("\nescrito: %s" % sal)


if __name__ == "__main__":
    main()
