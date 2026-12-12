#!/usr/bin/env python3
"""Figura: el desenlace primario, Delta frente a la selectividad medida.

Correr desde la raiz PfHT1_paper:

    python scripts/figura_selectividad.py

Entradas : datos/ortiz2015_pfht.csv, produccion/puntajes_largo.csv
Salida   : figuras/selectividad_delta_score.png
Estilo   : scripts/estilo_figuras.py (Times New Roman)

Delta = puntaje(6M2L) - puntaje(6THA), Vina, media de 3 semillas; Delta < 0 =
mejor en PfHT1. Un metodo que funcione da rho negativo. IC95 BCa, 10.000
remuestreos, semilla 1 (igual que scripts/analisis_primario.py).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import bootstrap, spearmanr

RAIZ = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from estilo_figuras import escribir_leyenda, META, NEGRO, TRAMA, aplicar  # noqa: E402

SALIDA = RAIZ / "figuras" / "selectividad_delta_score.png"
PFHT, GLUT, FUNC = "6M2L", "6THA", "vina"
SEMILLA, N_BOOT = 1, 10000


def main():
    aplicar()
    o = pd.read_csv(RAIZ / "datos" / "ortiz2015_pfht.csv")
    o["lig"] = "ORT" + o["id"].astype(str)
    o = o.dropna(subset=["SI_GLUT1_over_PfHT"]).reset_index(drop=True)
    si = o["SI_GLUT1_over_PfHT"].to_numpy()
    y = np.log10(si)

    d = pd.read_csv(RAIZ / "produccion" / "puntajes_largo.csv")
    m = (d[d["funcion"] == FUNC]
         .groupby(["ligando", "receptor"])["score"].mean().unstack())
    delta = (m[PFHT] - m[GLUT]).reindex(o["lig"]).to_numpy()
    if np.isnan(delta).any():
        raise SystemExit("faltan puntajes para algun ligando")

    rho, p = spearmanr(delta, y)
    ci = bootstrap((delta, y), lambda a, b: spearmanr(a, b)[0], paired=True,
                   vectorized=False, method="BCa", n_resamples=N_BOOT,
                   random_state=SEMILLA).confidence_interval
    acierto = (delta < 0) == (si > 1)
    n, k = len(o), int(acierto.sum())

    # Methods: selectividad_delta_score.png
    # 1. Delta por compuesto = puntaje(6M2L) - puntaje(6THA), Vina, media de las
    #    3 semillas; eje x = log10 del indice de selectividad medido por Ortiz.
    # 2. Los 18 compuestos con SI definido; los 3 sin SI quedan fuera, como fija
    #    la pre-especificacion.
    # 3. Spearman sobre los 18 pares, con IC95 por bootstrap BCa de 10.000
    #    remuestreos (semilla 1).
    # 4. Simbolo lleno cuando el signo de Delta coincide con el sentido de la
    #    selectividad medida, hueco cuando no; los dos cuadrantes sombreados son
    #    los de acierto de signo.
    # 5. No se traza recta de ajuste: rho es indistinguible de cero.
    fig, ax = plt.subplots(figsize=(3.5, 3.4))

    lim_x = (y.min() - 0.35, y.max() + 0.35)
    lim_y = (delta.min() - 0.35, delta.max() + 0.35)
    ax.fill_between([0, lim_x[1]], lim_y[0], 0, color=TRAMA, lw=0, zorder=0)
    ax.fill_between([lim_x[0], 0], 0, lim_y[1], color=TRAMA, lw=0, zorder=0)
    ax.axhline(0, color="black", lw=0.7, zorder=1)
    ax.axvline(0, color="black", lw=0.7, zorder=1)

    ax.scatter(y[acierto], delta[acierto], s=26, color=NEGRO, zorder=3)
    ax.scatter(y[~acierto], delta[~acierto], s=26, facecolor="white",
               edgecolor=NEGRO, linewidth=0.9, zorder=3)

    ax.set_xlim(*lim_x)
    ax.set_ylim(*lim_y)
    ax.set_xlabel("measured log$_{10}$ SI (IC$_{50}$ hGLUT1 / PfHT)")
    ax.set_ylabel("score difference $\\Delta$ (kcal mol$^{-1}$)\n"
                  "lower = predicted selective for PfHT1")
    # Sin titulo dentro de la figura: va en la leyenda (convencion de revista).
    ax.text(0.0, 1.02, f"$\\bullet$ sign correct ({k})      "
            f"$\\circ$ sign incorrect ({n - k})",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=7,
            color=META)
    ax.text(0.97, 0.28,
            f"$\\rho$ = {rho:+.3f}   p = {p:.3f}\n95% CI [{ci.low:+.3f}, {ci.high:+.3f}]"
            f"\nsign {k}/{n} (threshold 13/{n}), n = {n}",
            transform=ax.transAxes, ha="right", va="top", fontsize=7, color=META,
            linespacing=1.6)
    escribir_leyenda(
        "Figure S. The score difference does not order measured selectivity.",
        ["Each point is one compound of the primary set with a defined "
         "selectivity ratio (n = %d). The vertical axis is Δ = score(PfHT1 6M2L) "
         "− score(hGLUT1 6THA), Vina, the mean of three docking seeds, so a "
         "negative Δ is a prediction of selectivity for the parasite "
         "transporter; the horizontal axis is the measured ratio of IC50 "
         "values. Filled symbols are compounds whose sign Δ predicts correctly, "
         "open symbols those it does not; the shaded quadrants are where a "
         "correct prediction falls." % n],
        "Spearman ρ = %+.3f (p = %.3f; 95%% BCa CI %+.3f to %+.3f) against a "
        "pre-specified threshold of ρ ≤ −0.5, and sign agreement %d/%d against "
        "a pre-specified threshold of 13/%d. Neither criterion is met."
        % (rho, p, ci.low, ci.high, k, n, n))
    fig.tight_layout()
    SALIDA.parent.mkdir(exist_ok=True)
    fig.savefig(SALIDA)
    plt.close(fig)
    print(f"escrita {SALIDA}")
    print(f"rho = {rho:+.3f}  p = {p:.3f}  IC95 [{ci.low:+.3f}, {ci.high:+.3f}]  "
          f"signo = {k}/{n}")


if __name__ == "__main__":
    main()
