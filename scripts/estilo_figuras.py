#!/usr/bin/env python3
"""Estilo comun de las figuras de datos del paper de selectividad PfHT1.

Times New Roman, tres tamanos de letra (9 / 8 / 7 pt), marco abierto, 400 dpi.
En Windows toma Times New Roman directamente; en Linux cae en Liberation Serif
o Nimbus Roman, que tienen las mismas metricas que Times New Roman, asi que la
figura sale igual de tamano aunque el trazo difiera un poco.
"""
import matplotlib as mpl

# Negro para lo focal, gris para lo demas: legible tambien impreso en blanco y negro.
NEGRO, GRIS, META = "#000000", "#8a8a8a", "#4d4d4d"
TRAMA = "#ededed"          # sombreado de fondo, muy claro


def aplicar():
    mpl.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Liberation Serif", "Nimbus Roman",
                       "Tinos", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.7, "axes.edgecolor": "black",
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.width": 0.7, "ytick.major.width": 0.7,
        "xtick.major.size": 3, "ytick.major.size": 3,
        "legend.frameon": False,
        "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })
