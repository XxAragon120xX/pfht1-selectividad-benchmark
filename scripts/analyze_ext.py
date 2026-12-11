#!/usr/bin/env python3
"""Analiza el docking en 4 receptores. Uso: python3 analyze_ext.py   (en ext_validation/, con results/ y th_series.csv)
Salidas: scores_all.csv, validation_stats.csv, selectivity_table.csv, validation_scatter.png
Metricas (serie TH-PF, EC50 Pf3D7 como proxy; NO es IC50 de PfHT1):
 - Spearman(-score, pEC50) en compuestos con EC50 medido (excluye censurados '>50' y C3361) + IC95% bootstrap
 - Spearman parcial controlando por numero de atomos pesados (el score de Vina crece con el tamano)
 - AUC activos (EC50<=2 uM) vs inactivos (EC50>=10 uM o censurados) + IC95% bootstrap"""
import csv, glob, os, re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata
from rdkit import Chem
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

RECS = ["6M2L", "6M20", "7CRZ", "4ZW9"]
FN = os.environ.get("SCORES", "vina")   # vina (docking original) | vinardo (rescore_vinardo.csv)
PFX = "" if FN == "vina" else FN + "_"
# Compuestos propios retirados: se reservan para otro trabajo.
MINE = []
th = pd.read_csv("th_series.csv")
th["hac"] = [Chem.MolFromSmiles(s).GetNumHeavyAtoms() for s in th["smiles"]]
rows = []
for rec in RECS:
    for f in glob.glob(f"results/{rec}/*_out.pdbqt"):
        lig = os.path.basename(f).replace("_out.pdbqt", "")
        for l in open(f):
            if l.startswith("REMARK VINA RESULT"):
                rows.append((rec, lig, float(l.split()[3]))); break
sc = pd.DataFrame(rows, columns=["rec", "id", "vina"])
if FN != "vina":
    sc = pd.read_csv(f"rescore_{FN}.csv")[["rec", "id", "vina"]]
wide = sc.pivot(index="id", columns="rec", values="vina")
wide.to_csv(PFX + "scores_all.csv")
print("docking leidos:", len(sc), "|", {r: int((sc.rec == r).sum()) for r in RECS})

def partial_spearman(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    def res(a, b):
        A = np.c_[np.ones_like(b), b]; return a - A @ np.linalg.lstsq(A, a, rcond=None)[0]
    return np.corrcoef(res(rx, rz), res(ry, rz))[0, 1]
def auc(score, y):  # score mayor = mas activo
    pos, neg = score[y == 1], score[y == 0]
    return np.mean([(p > n) + 0.5 * (p == n) for p in pos for n in neg])
rng = np.random.default_rng(42); NB = 5000
stats = []
d = th[th.id != "C3361"].merge(sc, on="id")
for rec in RECS:
    dd = d[d.rec == rec].copy()
    if len(dd) < 8: continue
    meas = dd[(dd.cens_3D7 == 0) & dd.EC50_3D7_uM.notna()].copy()
    for label, sub in [("todos", meas), ("smiles_alta", meas[meas.smiles_confidence == "alta"])]:
        if len(sub) < 8: continue
        x = -sub.vina.values; y = -np.log10(sub.EC50_3D7_uM.values * 1e-6); z = sub.hac.values.astype(float)
        rho = spearmanr(x, y)[0]; prho = partial_spearman(x, y, z)
        bs = []; bp = []
        for _ in range(NB):
            i = rng.integers(0, len(sub), len(sub))
            if len(set(y[i])) < 3: continue
            bs.append(spearmanr(x[i], y[i])[0]); bp.append(partial_spearman(x[i], y[i], z[i]))
        stats.append(dict(rec=rec, subset=label, metric="Spearman(-vina,pEC50)", n=len(sub), value=rho,
                          lo=np.nanpercentile(bs, 2.5), hi=np.nanpercentile(bs, 97.5)))
        stats.append(dict(rec=rec, subset=label, metric="Spearman parcial (ctrl. HAC)", n=len(sub), value=prho,
                          lo=np.nanpercentile(bp, 2.5), hi=np.nanpercentile(bp, 97.5)))
        stats.append(dict(rec=rec, subset=label, metric="Spearman(-vina, HAC) [sesgo tamano]", n=len(sub),
                          value=spearmanr(x, z)[0], lo=np.nan, hi=np.nan))
    # AUC activos/inactivos
    ee = dd.EC50_3D7_uM.fillna(50).values.astype(float); cens = dd.cens_3D7.values
    cls = np.where((ee <= 2) & (cens == 0), 1, np.where((ee >= 10) | (cens == 1), 0, -1))
    k = cls >= 0; s = -dd.vina.values[k]; y = cls[k]
    if y.sum() >= 3 and (1 - y).sum() >= 3:
        a = auc(s, y); ba = []
        for _ in range(NB):
            i = rng.integers(0, len(s), len(s))
            if y[i].sum() == 0 or y[i].sum() == len(i): continue
            ba.append(auc(s[i], y[i]))
        stats.append(dict(rec=rec, subset="activos<=2uM vs inactivos>=10uM", metric="AUC", n=f"{int(y.sum())}/{int((1-y).sum())}",
                          value=a, lo=np.percentile(ba, 2.5), hi=np.percentile(ba, 97.5)))
st = pd.DataFrame(stats); st.to_csv(PFX + "validation_stats.csv", index=False)
print(st.round(3).to_string(index=False))

# tabla de selectividad: PfHT1 (6M20/6M2L) vs GLUT3 (7CRZ/4ZW9); delta negativo = mas favorable en PfHT1
ref = ["1g", "3a", "5b", "C3361"]
sel = wide.copy()
sel["PfHT1_media"] = sel[["6M2L", "6M20"]].mean(axis=1)
sel["GLUT3_media"] = sel[["7CRZ", "4ZW9"]].mean(axis=1)
sel["delta_PfHT1_menos_GLUT3"] = sel["PfHT1_media"] - sel["GLUT3_media"]
sel["grupo"] = ["TH-PF lider" if i in ("1g", "3a", "5b") else "tuyo" if i in MINE else "C3361" if i == "C3361" else "serie TH" for i in sel.index]
sel.round(2).to_csv(PFX + "selectivity_table.csv")
print("\nSELECTIVIDAD (delta<0 = mejor en PfHT1):")
print(sel.loc[[i for i in sel.index if i in ref + MINE], ["PfHT1_media", "GLUT3_media", "delta_PfHT1_menos_GLUT3", "grupo"]].round(2).to_string())

fig, ax = plt.subplots(1, 4, figsize=(16, 3.8), sharey=True)
for a, rec in zip(ax, RECS):
    dd = d[(d.rec == rec) & (d.cens_3D7 == 0) & d.EC50_3D7_uM.notna()]
    if len(dd) == 0: continue
    a.scatter(-dd.vina, -np.log10(dd.EC50_3D7_uM * 1e-6), s=22, c="#4C72B0")
    a.set_title(rec); a.set_xlabel("-Vina (kcal/mol)")
ax[0].set_ylabel("pEC50 Pf3D7")
plt.tight_layout(); plt.savefig(PFX + "validation_scatter.png", dpi=200)
print("listo")
