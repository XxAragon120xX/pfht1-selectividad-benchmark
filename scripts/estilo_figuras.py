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
# Acentos: se LEEN de estilo_pymol.py, que es la fuente unica, en vez de
# repetirlos aqui. Si se repitieran, una figura 2D y una 3D podrian acabar
# usando colores distintos para la misma entidad sin que nadie lo notara
# (paso al escribir esto: #d55e00 contra #d95f02).
def _hex(t):
    return "#%02x%02x%02x" % tuple(int(round(255 * c)) for c in t)


try:
    from estilo_pymol import ACENTO as _A1, ACENTO_2 as _A2
    ACENTO, ACENTO_2 = _hex(_A1), _hex(_A2)
except ImportError:                      # pragma: no cover
    ACENTO, ACENTO_2 = "#d95f02", "#0072b2"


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


def escribir_leyenda(titulo, trozos, cola="", destino=None):
    """Escribe la leyenda de una figura a figuras/leyendas/<figura>.md.

    Peticion suya del 11 dic: los paneles llevan solo la letra y toda la
    descripcion va al pie. El pie no se dibuja dentro del PNG, se escribe
    aparte para pegarlo en el manuscrito, asi que no puede solaparse con nada
    y se corrige sin volver a renderizar.
    """
    import inspect
    import os
    from pathlib import Path

    if destino is None:
        llamador = inspect.stack()[1].filename
        nombre = Path(llamador).stem.replace("figura_", "fig_")
        destino = Path(llamador).resolve().parent.parent / "figuras" / "leyendas"
        destino.mkdir(parents=True, exist_ok=True)
        destino = destino / ("%s.md" % nombre)
    texto = titulo.strip()
    for t in trozos:
        texto += " " + t.strip()
    if cola:
        texto += " " + cola.strip()
    Path(destino).write_text(texto + "\n", encoding="utf-8")
    print("leyenda escrita: %s" % destino)
    return destino


def panel_recortado(png, margen=0.02):
    """Lee un panel de PyMOL y le quita el margen vacio.

    PyMOL rinde con fondo transparente y deja mucho aire alrededor de la
    molecula, que al montar varios paneles se acumula en una banda blanca.
    Se recorta a la caja de lo que realmente se dibujo, con un margen
    proporcional, y se devuelve el array para imshow.
    """
    import numpy as np
    from PIL import Image

    im = Image.open(str(png))
    im = im.convert("RGBA")
    caja = im.split()[-1].getbbox()          # caja del canal alfa
    if caja is None:                          # panel sin nada: se deja igual
        return np.asarray(im)
    x0, y0, x1, y1 = caja
    mx = int((x1 - x0) * margen)
    my = int((y1 - y0) * margen)
    caja = (max(0, x0 - mx), max(0, y0 - my),
            min(im.width, x1 + mx), min(im.height, y1 + my))
    return np.asarray(im.crop(caja))
