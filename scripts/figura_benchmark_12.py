#!/usr/bin/env python3
"""Figura: las 12 combinaciones receptor-funcion son nulas.

Correr desde la raiz PfHT1_paper:

    python scripts/figura_benchmark_12.py

Entradas : datos/ortiz2015_pfht.csv, produccion/puntajes_largo.csv
Salida   : figuras/benchmark_12_combinaciones.png
Estilo   : scripts/estilo_figuras.py (Times New Roman)

Definicion (preespecificacion v1.1): Delta = puntaje(PfHT1) - puntaje(GLUT),
Vina o Vinardo, media de las 3 semillas. Delta < 0 = mejor en PfHT1.
Acierto de signo: (Delta < 0) == (SI > 1). Umbral H3 = 13/18; umbral H2 = |rho| >= 0.5.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

RAIZ = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from estilo_figuras import GRIS, META, NEGRO, TRAMA, aplicar  # noqa: E402

SALIDA = RAIZ / "figuras" / "benchmark_12_combinaciones.png"
PFHT1 = ["6M2L", "6M20"]
HUMANO = {"6THA": "hGLUT1 6THA", "7CRZ": "hGLUT3 7CRZ", "4ZW9": "hGLUT3 4ZW9"}
PRIMARIO = ("vina", "6M2L", "6THA")
UMBRAL_SIGNO, AZAR_SIGNO = 13, 9
UMBRAL_RHO = -0.5


def cargar():
    o = pd.read_csv(RAIZ / "datos" / "ortiz2015_pfht.csv")
    o["lig"] = "ORT" + o["id"].astype(str)
    o = o.dropna(subset=["SI_GLUT1_over_PfHT"]).reset_index(drop=True)
    y = np.log10(o["SI_GLUT1_over_PfHT"].to_numpy())
    si = o["SI_GLUT1_over_PfHT"].to_numpy()
    d = pd.read_csv(RAIZ / "produccion" / "puntajes_largo.csv")
    filas = []
    for func in ["vina", "vinardo"]:
        m = (d[d["funcion"] == func]
             .groupby(["ligando", "receptor"])["score"].mean().unstack())
        for pf in PFHT1:
            for hu in HUMANO:
                delta = (m[pf] - m[hu]).reindex(o["lig"]).to_numpy()
                if np.isnan(delta).any():
                    raise SystemExit(f"faltan puntajes: {func} {pf} {hu}")
                rho, p = spearmanr(delta, y)
                filas.append(dict(func=func, pf=pf, hu=hu, rho=rho, p=p,
                                  signo=int(((delta < 0) == (si > 1)).sum())))
    return pd.DataFrame(filas), len(o)


def main():
    aplicar()
    t, n = cargar()
    t["etiqueta"] = [f"{f.capitalize()}   {pf} − {HUMANO[hu]}"
                     for f, pf, hu in zip(t["func"], t["pf"], t["hu"])]
    t["es_primario"] = [(f, pf, hu) == PRIMARIO
                        for f, pf, hu in zip(t["func"], t["pf"], t["hu"])]
    t = t.iloc[::-1].reset_index(drop=True)          # primera fila arriba
    ypos = np.arange(len(t))
    color = [NEGRO if e else GRIS for e in t["es_primario"]]
    tam = [34 if e else 22 for e in t["es_primario"]]

    # Methods: benchmark_12_combinaciones.png
    # 1. Para cada funcion de puntuacion y cada par PfHT1-humano, Delta por ligando
    #    = puntaje(PfHT1) - puntaje(GLUT), promediando las 3 semillas.
    # 2. Spearman de Delta contra log10 del indice de selectividad medido
    #    (IC50 hGLUT1 / IC50 PfHT), sobre los 18 compuestos de Ortiz con SI definido.
    # 3. Acierto de signo = numero de compuestos en que el signo de Delta coincide
    #    con el sentido de la selectividad medida.
    # 4. Los dos umbrales dibujados (rho <= -0.5 y 13/18) se fijaron antes de
    #    dockear cualquier compuesto de este conjunto; 9/18 es el azar.
    # 5. En negro, la combinacion pre-especificada como desenlace primario;
    #    en gris, las once exploratorias.
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.1), width_ratios=[1.35, 1],
                               sharey=True)

    a.axvspan(-0.62, UMBRAL_RHO, color=TRAMA, lw=0, zorder=0)
    a.axvline(0, color="black", lw=0.7, zorder=1)
    a.axvline(UMBRAL_RHO, color=META, lw=0.7, ls=(0, (4, 2)), zorder=1)
    a.hlines(ypos, 0, t["rho"], color=color, lw=0.8, zorder=2)
    a.scatter(t["rho"], ypos, s=tam, color=color, zorder=3)
    a.set_xlim(-0.62, 0.42)
    a.set_xticks(np.arange(-0.6, 0.41, 0.2))
    a.set_xlabel("Spearman $\\rho$ (Delta frente a log$_{10}$ SI)\n"
                 "$\\leftarrow$ zona en que el metodo funcionaria")
    a.text(UMBRAL_RHO + 0.025, len(t) - 0.75, "umbral $\\rho \\leq -0.5$",
           color=META, fontsize=7, ha="left", va="center")
    a.text(-0.125, 1.02, "a", transform=a.transAxes, fontsize=10,
           fontweight="bold", ha="left", va="bottom")

    b.axvspan(UMBRAL_SIGNO, 18.6, color=TRAMA, lw=0, zorder=0)
    b.axvline(AZAR_SIGNO, color="black", lw=0.7, zorder=1)
    b.axvline(UMBRAL_SIGNO, color=META, lw=0.7, ls=(0, (4, 2)), zorder=1)
    b.hlines(ypos, 0, t["signo"], color=color, lw=3.0, zorder=2)
    b.set_xlim(0, 18.6)
    b.set_xticks([0, 9, 13, 18])
    b.set_xlabel(f"Acierto de signo (de {n} compuestos)\n"
                 "$\\rightarrow$ zona en que el metodo funcionaria")
    b.text(AZAR_SIGNO, -0.6, "azar", color=META, fontsize=7, ha="center",
           va="bottom")
    b.text(UMBRAL_SIGNO + 0.25, -0.6, "umbral", color=META, fontsize=7,
           ha="left", va="bottom")
    b.text(-0.05, 1.02, "b", transform=b.transAxes, fontsize=10,
           fontweight="bold", ha="left", va="bottom")

    a.set_yticks(ypos)
    a.set_yticklabels(t["etiqueta"])
    for et, es in zip(a.get_yticklabels(), t["es_primario"]):
        if es:
            et.set_fontweight("bold")
    a.set_ylim(-0.7, len(t) - 0.3)
    for ax in (a, b):
        ax.tick_params(axis="y", length=0)

    fig.text(0.012, 0.975, "Ninguna de las 12 combinaciones predice la "
             "selectividad medida", fontsize=9, va="top")
    fig.text(0.012, 0.015, f"n = {n}; exhaustividad 16, 3 semillas; "
             "en negrita, el desenlace primario pre-especificado",
             fontsize=7, color=META)
    fig.tight_layout(rect=(0, 0.05, 1, 0.93))
    SALIDA.parent.mkdir(exist_ok=True)
    fig.savefig(SALIDA)
    plt.close(fig)
    print(f"escrita {SALIDA}")


if __name__ == "__main__":
    main()
