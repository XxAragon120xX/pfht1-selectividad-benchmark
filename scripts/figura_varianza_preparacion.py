# -*- coding: utf-8 -*-
"""Figura: la varianza de preparacion, cuantificada sobre los 18 compuestos.

Por que existe. La varianza de preparacion es el resultado mas transferible del
paper y hasta ahora solo vivia en texto y tablas: la figura de confomeros la
ILUSTRA (cuatro moleculas parecidas) pero no la MIDE. Esta la mide.

Panel a. Para cada uno de los 18 compuestos con SI definido, el Delta en las
tres preparaciones (semillas de confomero ETKDG 42, 2024 y 7), sobre una barra
gris que es la dispersion entre las tres semillas de DOCKING de produccion. La
barra es el ruido que el estudio ya controla promediando semillas; la distancia
entre los tres simbolos es el ruido que no controla. Que la barra sea invisible
al lado de los simbolos ES el hallazgo.

Panel b. Los confomeros de partida de los compuestos que cambian de signo,
reutilizando los paneles que renderiza figura_conformeros_preparacion.py.

Convencion del Delta, la misma de todo el paper:
    Delta = puntaje(PfHT1 6M2L) - puntaje(hGLUT1 6THA), Vina, media de 3 semillas.
    Delta < 0 = predicho selectivo a PfHT1.

Se corre desde la raiz:  python scripts\\figura_varianza_preparacion.py
Necesita los paneles de PyMOL de la figura de confomeros ya renderizados.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RAIZ = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RAIZ / "scripts"))

from estilo_figuras import (escribir_leyenda, panel_recortado,  # noqa: E402
                            ACENTO, ACENTO_2, GRIS, META, NEGRO, TRAMA,
                            aplicar)

PREPS = [42, 2024, 7]
FUENTES = {42: "produccion/puntajes_largo.csv",
           2024: "produccion/puntajes_reprep2024.csv",
           7: "produccion/puntajes_reprep7.csv"}
PF, HU, FUNC = "6M2L", "6THA", "vina"
# Mismos COLORES que el panel b y que figura_conformeros_preparacion.py: las
# tres preparaciones son las mismas entidades en los dos paneles, asi que no
# pueden ir de un color aqui y de otro alli. Y ademas forma distinta por
# preparacion, para que se distingan tambien en gris y en deuteranopia.
MARCA = {42: ("o", NEGRO, "full"),
         2024: ("s", ACENTO, "none"),
         7: ("^", ACENTO_2, "none")}
PANELES = RAIZ / "figuras" / "paneles"
SALIDA = RAIZ / "figuras" / "fig_varianza_preparacion.png"


def delta_por_compuesto(csv):
    """Delta medio sobre semillas y, de paso, la sd entre semillas de cada lado."""
    t = pd.read_csv(RAIZ / csv)
    t = t[(t["funcion"] == FUNC) & (t["receptor"].isin([PF, HU]))]
    g = t.groupby(["ligando", "receptor"])["score"]
    med = g.mean().unstack()
    sd = g.std(ddof=1).unstack()
    falta = [c for c in (PF, HU) if c not in med.columns]
    if falta:
        sys.exit("faltan receptores %s en %s" % (falta, csv))
    out = pd.DataFrame({"delta": med[PF] - med[HU],
                        "sd_pf": sd[PF], "sd_hu": sd[HU]})
    return out.dropna(subset=["delta"])


def main():
    ortiz = pd.read_csv(RAIZ / "datos" / "ortiz2015_pfht.csv")
    # el id del CSV es el numero; el ligando dockeado se llama ORT<n>
    con_si = ["ORT%s" % i for i in
              ortiz.loc[ortiz["SI_GLUT1_over_PfHT"].notna(), "id"]]

    d = {s: delta_por_compuesto(f) for s, f in FUENTES.items()}
    ligs = [l for l in con_si if all(l in d[s].index for s in PREPS)]
    # TRAMPA 12: asertar el n esperado antes de dibujar nada
    if len(ligs) != 18:
        sys.exit("esperaba 18 compuestos con SI definido en las tres "
                 "preparaciones y hay %d" % len(ligs))

    t = pd.DataFrame({s: [d[s].loc[l, "delta"] for l in ligs] for s in PREPS},
                     index=ligs)
    # ruido de semilla de produccion, propagado al Delta: sd(Delta) con 3 semillas
    # por lado  =  sqrt(sd_pf^2/3 + sd_hu^2/3)
    ruido = np.sqrt(d[42].loc[ligs, "sd_pf"] ** 2 / 3
                    + d[42].loc[ligs, "sd_hu"] ** 2 / 3)

    cambia = (np.sign(t[2024]) != np.sign(t[42])) | (np.sign(t[7]) != np.sign(t[42]))
    dif = pd.concat([(t[2024] - t[42]).abs(), (t[7] - t[42]).abs()])

    print("n = %d compuestos" % len(ligs))
    print("|diferencia por repreparacion|: mediana %.3f, maxima %.3f kcal/mol"
          % (dif.median(), dif.max()))
    print("ruido de semilla propagado al Delta: mediana %.3f, maxima %.3f"
          % (ruido.median(), ruido.max()))
    print("cambian de signo: %d de %d  (%s)"
          % (cambia.sum(), len(ligs), ", ".join(t.index[cambia])))

    aplicar()
    fig = plt.figure(figsize=(7.2, 4.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[3.0, 1.0], hspace=0.42)
    axa = fig.add_subplot(gs[0])
    axb = fig.add_subplot(gs[1])

    orden = t[42].sort_values().index.tolist()
    y = np.arange(len(orden))
    axa.axvline(0, color=NEGRO, lw=0.8, zorder=2)

    for i, l in enumerate(orden):
        r = ruido[l]
        # el ruido de semilla, a escala: la barra que el estudio ya controla
        axa.plot([t.loc[l, 42] - r, t.loc[l, 42] + r], [i, i],
                 color=TRAMA, lw=4.0, solid_capstyle="round", zorder=1)
        # el recorrido entre preparaciones
        axa.plot([t.loc[l, :].min(), t.loc[l, :].max()], [i, i],
                 color=GRIS, lw=0.8, zorder=3)
        for s in PREPS:
            m, c, f = MARCA[s]
            axa.plot([t.loc[l, s]], [i], marker=m, ms=4.6, mew=0.9,
                     color=c if f == "full" else "none",
                     markerfacecolor=c if f == "full" else "none",
                     markeredgecolor=c, zorder=4)

    axa.set_yticks(y)
    axa.set_yticklabels([("%s *" % l) if cambia[l] else l for l in orden])
    axa.set_ylim(-0.8, len(orden) - 0.2)
    axa.set_xlabel("score difference $\\Delta$ (kcal mol$^{-1}$)   "
                   "$\\leftarrow$ predicted selective for PfHT1")
    axa.tick_params(axis="y", length=0)
    axa.margins(x=0.06)

    # Los simbolos van como leyenda con los marcadores de verdad, no como
    # caracteres: Times New Roman no trae el triangulo blanco (U+25B3) y
    # matplotlib no trae \square en mathtext. Asi la leyenda no puede
    # desalinearse de lo dibujado.
    from matplotlib.lines import Line2D
    claves = [Line2D([], [], color=MARCA[s][1], marker=MARCA[s][0], ms=4.6, mew=0.9,
                     markerfacecolor=MARCA[s][1] if MARCA[s][2] == "full" else "none",
                     markeredgecolor=MARCA[s][1], ls="none",
                     label="ETKDG seed %d%s" % (s, " (production)" if s == 42 else ""))
              for s in PREPS]
    claves.append(Line2D([], [], color=TRAMA, lw=4.0, solid_capstyle="round",
                         label="seed-to-seed noise"))
    axa.legend(handles=claves, loc="upper left", frameon=False, fontsize=7,
               handletextpad=0.6, labelspacing=0.45, borderaxespad=0.6)

    # --- panel b: los confomeros ya renderizados
    pngs = [PANELES / ("conformeros_%s.png" % l) for l in t.index[cambia]]
    pngs = [p for p in pngs if p.exists()]
    if not pngs:
        sys.exit("faltan los paneles de confomeros: correr antes "
                 "figura_conformeros_preparacion.py")
    axb.set_axis_off()
    sub = axb.get_subplotspec().subgridspec(1, len(pngs), wspace=0.02)
    for j, p in enumerate(pngs):
        a = fig.add_subplot(sub[j])
        a.imshow(panel_recortado(p))
        a.set_axis_off()

    from matplotlib.transforms import Bbox
    for ax, letra in ((axa, "a"), (axb, "b")):
        ax.set_title(letra, loc="left", fontweight="bold")

    escribir_leyenda(
        "Figure V. Re-preparing a ligand moves the score difference far more than "
        "the docking seed does.",
        ["**a**, the score difference Δ for each of the %d compounds of the "
         "primary set with a defined selectivity ratio, in three independent "
         "preparations that differ only in the seed of the conformer generator "
         "(ETKDG 42, 2024 and 7); every other step, including protonation, "
         "minimisation, receptor, box and docking parameters, is identical. "
         "Each score is the mean of three docking seeds. The grey bar behind "
         "each compound is the seed-to-seed noise of the production "
         "preparation, propagated to Δ, which is the variation this study "
         "already controls by averaging; the spread of the three symbols is "
         "the variation it does not. Compounds marked with an asterisk change "
         "the sign of Δ, and so the direction of the predicted selectivity, in "
         "at least one re-preparation." % len(orden),
         "**b**, the three starting conformers of the compounds whose sign "
         "changes, superposed by optimal RMSD."],
        "Across the %d compounds the absolute difference in Δ between "
        "preparations, pooling both re-preparations, has a median of %.2f and a "
        "maximum of %.2f kcal mol−1, against a median of %.2f for the "
        "seed-to-seed dispersion of Δ itself, which is the standard deviation "
        "over three seeds propagated to a difference of two means and is "
        "therefore smaller than the per-receptor dispersions quoted in Section "
        "3.8. Taken one re-preparation at a time, as Section 3.8 reports them, "
        "the medians are 0.16 and 0.47 kcal mol−1. The unit of "
        "replication is the compound. The reading of this experiment, "
        "including what each possible outcome would mean, was fixed in writing "
        "and committed to the public repository before any of these scores was "
        "read (Section 2.7). What makes the geometries differ is not resolved: "
        "a pre-specified test of internal strain against the movement in Δ was "
        "null on all 21 compounds (Section 3.8)."
        % (len(orden), dif.median(), dif.max(), ruido.median()))

    fig.savefig(SALIDA)
    plt.close(fig)
    print("escrito %s" % SALIDA)


if __name__ == "__main__":
    main()
