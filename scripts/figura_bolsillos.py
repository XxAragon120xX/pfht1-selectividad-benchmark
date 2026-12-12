#!/usr/bin/env python3
"""Figura estructural DESCRIPTIVA: el sitio de union en PfHT1, hGLUT1 y hGLUT3.

Correr desde la raiz PfHT1_paper, en el Python de WINDOWS (necesita PyMOL):

    python scripts\\figura_bolsillos.py
    python scripts\\figura_bolsillos.py --etiquetas    <- con nombres de residuo

ADVERTENCIA DE ALCANCE, a proposito y en el propio script. Esta figura NO
sostiene ninguna afirmacion del paper: ilustra donde ocurre el docking. El
resultado del trabajo es que el docking NO predice selectividad, y mirar dos
bolsillos no explica por que: eso lo dicen los controles de redocking (modo de
fallo) y el sesgo por tamano. Si la figura acaba sugiriendo una explicacion
estructural que no medimos, sobra. Pie de figura puramente descriptivo, y por eso
las etiquetas de residuo estan APAGADAS por omision: nombrar tres cadenas
laterales invita a una lectura mecanistica que estos datos no respaldan.

Que hace. Superpone 6THA y 7CRZ sobre 6M2L con 'super' de PyMOL (independiente de
secuencia; con ~30 % de identidad el emparejamiento por numero de residuo no vale,
trampa 4), fija UNA sola camara y renderiza los tres paneles con esa misma vista,
de modo que lo que se ve son diferencias reales y no cambios de angulo. El C3361
cristalografico de 6M2L se dibuja en los tres paneles como referencia espacial
comun, y el pie lo declara.

Cifras: el RMSD de cada superposicion se lee de la salida de PyMOL, y los
residuos de bolsillo se cuentan sobre los PDB ya alineados que PyMOL guarda.
Todo queda en figuras/anotaciones_bolsillos.csv.

Entradas : ortiz_prep/{6M2L,6THA,7CRZ}.pdb, controles/ref/ref_C3361_6M2L.pdb
Salidas  : figuras/fig_bolsillos.png
           figuras/anotaciones_bolsillos.csv
           figuras/paneles/bolsillo_{6M2L,6THA,7CRZ}.png
Estilo   : scripts/estilo_figuras.py + scripts/estilo_pymol.py

Variables de entorno: PFHT1_RAIZ, PFHT1_FIGURAS, PFHT1_PYMOL, PFHT1_SIN_RENDER.
"""

# ============================================================================
# RETIRADA DEL PAPER el 2026-12-12. No se borra; simplemente no se usa.
#
# Por que. Los paneles b y c salen SIN PROTEINA. No es maquetacion: 'super'
# deja 6THA a 24.2 A y 7CRZ a 26.2 A del sitio de union, cuando una
# superposicion correcta pondria la cavidad sobre la cavidad (~0 A). De ahi
# los "0 residuos a 5 A" del CSV de anotaciones. Medido el 12 dic.
#
# Causa probable: pseudosimetria interna de los transportadores MFS, dos haces
# de seis helices parecidos entre si, asi que 'super' encaja el haz equivocado
# (trampa 27). Y ademas cargaba ortiz_prep/*.pdb, que NO son los receptores
# dockeados (trampa 26).
#
# Si alguna vez se resucita, dos cosas, en este orden:
#   1. cargar docking_local/receptors/*.pdbqt, que YA vienen alineados en dos
#      familias (6M2L+6M20+6THA, y 7CRZ+4ZW9), con lo que para el par primario
#      no hace falta ningun 'super';
#   2. asertar la distancia al sitio despues de alinear, como hace ahora
#      figura_mecanismo_3d.py, en vez de fiarse del RMSD que imprime PyMOL.
#
# Y aun arreglada, la objecion de fondo sigue en pie, y es del propio script:
# esta figura no sostiene ninguna afirmacion del paper, y en un trabajo cuyo
# mensaje es no sobreinterpretar el docking, un bolsillo dibujado invita justo
# a la lectura estructural que estos datos no respaldan.
# ============================================================================
import csv
import math
import os
import re
import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.pyplot as plt

RAIZ = Path(os.environ.get("PFHT1_RAIZ", Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from estilo_figuras import META, NEGRO, aplicar                        # noqa: E402
from estilo_pymol import (PREAMBULO, ejecutar_pymol, guardar_png)      # noqa: E402

FIGDIR = Path(os.environ.get("PFHT1_FIGURAS", RAIZ / "figuras"))
PANELES = FIGDIR / "paneles"
TMP = FIGDIR / "_tmp_bolsillos"
SALIDA = FIGDIR / "fig_bolsillos.png"
CSV_ANOT = FIGDIR / "anotaciones_bolsillos.csv"
REF_LIG = RAIZ / "controles" / "ref" / "ref_C3361_6M2L.pdb"
RADIO = 5.0
ETIQUETAS = "--etiquetas" in sys.argv

# (receptor, letra, proteina, pdb de deposito)
RECEPTORES = [("6M2L", "a", "PfHT1 (P. falciparum)", "3.70"),
              ("6THA", "b", "hGLUT1", "2.40"),
              ("7CRZ", "c", "hGLUT3", "2.30")]


def escribir_pml():
    TMP.mkdir(parents=True, exist_ok=True)
    PANELES.mkdir(parents=True, exist_ok=True)
    p = lambda x: str(x).replace("\\", "/")
    l = [PREAMBULO, "delete all"]
    for rec, _, _, _ in RECEPTORES:
        f = RAIZ / "ortiz_prep" / ("%s.pdb" % rec)
        if not f.exists():
            sys.exit("falta el receptor %s" % f)
        l.append("load %s, r%s" % (p(f), rec))
        l.append("remove r%s and not polymer" % rec)
    l.append("load %s, ligref" % p(REF_LIG))
    # superposicion independiente de secuencia sobre 6M2L
    for rec, _, _, _ in RECEPTORES[1:]:
        l.append('print "SUPER %s"' % rec)
        l.append("super r%s, r6M2L" % rec)
        l.append("save %s, r%s" % (p(TMP / ("alineado_%s.pdb" % rec)), rec))
    l.append("""
hide everything
show cartoon, polymer
color grey80, polymer
show sticks, ligref
color ref_gris, ligref
orient ligref
turn x, -12
zoom ligref, 7
""")
    if ETIQUETAS:
        l.append("set label_size, 14\nset label_color, grey30")
    for rec, _, _, _ in RECEPTORES:
        png = PANELES / ("bolsillo_%s.png" % rec)
        l.append("""
# ---------------- {rec} ----------------
hide everything
show cartoon, r{rec} and polymer
color grey80, r{rec}
show sticks, ligref
color ref_gris, ligref
select bols, byres (r{rec} and polymer within {rad} of ligref)
show lines, bols and sidechain
color grey60, bols
{etq}
{png}
print "panel listo: {rec}"
""".format(rec=rec, rad=RADIO, png=guardar_png(png, 1300, 1200),
           etq=('label bols and name CA, "%s%s" % (resn, resi)'
                if ETIQUETAS else "")))
    ruta = TMP / "bolsillos.pml"
    ruta.write_text("\n".join(l))
    print("escrito %s" % ruta)
    return ruta


def rmsd_de_salida(texto):
    """RMSD de cada 'super', en el orden en que se pidieron."""
    out, rec = {}, None
    for linea in texto.splitlines():
        m = re.search(r"SUPER (\w+)", linea)
        if m:
            rec = m.group(1)
        m = re.search(r"RMSD\s*=\s*([\d.]+)", linea)
        if m and rec and rec not in out:
            out[rec] = float(m.group(1))
    return out


def coords(path, solo_ligando=False):
    out = []
    for linea in open(path):
        if not linea.startswith(("ATOM", "HETATM")):
            continue
        if solo_ligando and linea.startswith("ATOM"):
            continue
        try:
            out.append((linea[17:20].strip(), linea[22:27].strip(),
                        float(linea[30:38]), float(linea[38:46]),
                        float(linea[46:54])))
        except ValueError:
            continue
    return out


def residuos_bolsillo(pdb_rec, lig):
    cerca = set()
    for resn, resi, x, y, z in coords(pdb_rec):
        for _, _, lx, ly, lz in lig:
            if math.dist((x, y, z), (lx, ly, lz)) <= RADIO:
                cerca.add((resn, resi))
                break
    return sorted(cerca, key=lambda t: int(re.sub(r"\D", "", t[1]) or 0))


def main():
    ruta = escribir_pml()
    salida = ""
    if os.environ.get("PFHT1_SIN_RENDER"):
        print("PFHT1_SIN_RENDER=1: no renderizo")
    else:
        salida = ejecutar_pymol(ruta)
        print(salida.strip()[-600:])
    rmsd = rmsd_de_salida(salida)

    lig = coords(REF_LIG, solo_ligando=False)
    filas = []
    for rec, _, prote, res in RECEPTORES:
        pdb = (RAIZ / "ortiz_prep" / ("%s.pdb" % rec) if rec == "6M2L"
               else TMP / ("alineado_%s.pdb" % rec))
        bols = residuos_bolsillo(pdb, lig) if pdb.exists() else []
        filas.append({"receptor": rec, "proteina": prote, "resolucion_A": res,
                      "rmsd_super_vs_6M2L": "%.2f" % rmsd[rec] if rec in rmsd else "",
                      "n_residuos_bolsillo": len(bols),
                      "residuos": " ".join("%s%s" % r for r in bols)})
        print("%-5s %-22s residuos a %.1f A del C3361: %d%s"
              % (rec, prote, RADIO, len(bols),
                 "" if rec not in rmsd else "   super RMSD %.2f A" % rmsd[rec]))

    FIGDIR.mkdir(parents=True, exist_ok=True)
    with open(CSV_ANOT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(filas[0].keys()))
        w.writeheader()
        for f in filas:
            w.writerow(f)
    print("escrito %s" % CSV_ANOT)

    aplicar()
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.05))
    for ax, (rec, letra, prote, res), fila in zip(axes, RECEPTORES, filas):
        png = PANELES / ("bolsillo_%s.png" % rec)
        if not png.exists():
            sys.exit("falta el panel %s" % png)
        ax.imshow(mpimg.imread(png))
        ax.set_axis_off()
        ax.set_title("%s  %s" % (letra, prote), loc="left", fontsize=9)
        pie = ["%s · %s Å" % (rec, res),
               "%d residues within %.0f Å" % (fila["n_residuos_bolsillo"], RADIO)]
        if fila["rmsd_super_vs_6M2L"]:
            pie.append("superposed on 6M2L, RMSD %s Å" % fila["rmsd_super_vs_6M2L"])
        else:
            pie.append("reference frame")
        ax.annotate("\n".join(pie), xy=(0.5, -0.02), xycoords="axes fraction",
                    ha="center", va="top", fontsize=8, color=META, linespacing=1.5)
    fig.text(0.5, 0.035, "same camera in all three panels; C3361 from 6M2L shown "
             "throughout as a common spatial reference", ha="center", va="bottom",
             fontsize=8, color=NEGRO)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.19, wspace=0.04)
    fig.savefig(SALIDA)
    plt.close(fig)
    print("escrito %s" % SALIDA)


if __name__ == "__main__":
    main()
