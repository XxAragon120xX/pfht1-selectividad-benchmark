#!/usr/bin/env python3
"""Figura: los controles de redocking y los dos modos de fallo.

Correr desde la raiz PfHT1_paper:

    python scripts/figura_controles_redocking.py

Entradas : controles/salidas/redock_glucosa_6M20_s*.pdbqt  (9 modos x 3 semillas)
           controles/salidas_anomero/C3361_alfa_{6M2L,7CRZ}_s*.pdbqt
           controles/ref/ref_{glucosa_6M20,C3361_6M2L,C3361_7CRZ}.pdb
           controles/puntajes_pose_cristalina.csv  (lo escribe
             controles/score_pose_cristalina.py)
Salida   : figuras/fig1_redocking_controls.png
Estilo   : scripts/estilo_figuras.py (Times New Roman)

RMSD con correccion de simetria (spyrmsd, sin realineamiento), igual que
controles/rmsd_9modos.py. Criterio pre-fijado: RMSD <= 2.5 A en el modo 1.
Los puntajes son kcal/mol de Vina; mas negativo = mejor.

Variables de entorno opcionales, para correr fuera del arbol del proyecto:
  PFHT1_RAIZ     raiz del proyecto (por omision, el padre de scripts/)
  PFHT1_FIGURAS  carpeta de salida (por omision, <raiz>/figuras)
"""
import csv
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem, RDLogger

try:
    from spyrmsd import rmsd as srmsd
except ImportError:                                  # pragma: no cover
    sys.exit("falta spyrmsd (el mismo que usa controles/rmsd_9modos.py y que el "
             "manuscrito cita como Meli & Biggin).\n"
             "Instalar con:  pip install spyrmsd\n"
             "No se sustituye por el RMSD de RDKit a proposito: los valores de la "
             "Tabla 3 salieron de spyrmsd y cambiar de implementacion meteria una "
             "diferencia que habria que justificar.")

RDLogger.DisableLog("rdApp.*")

RAIZ = Path(os.environ.get("PFHT1_RAIZ", Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from estilo_figuras import escribir_leyenda, GRIS, META, NEGRO, TRAMA, aplicar  # noqa: E402

FIGDIR = Path(os.environ.get("PFHT1_FIGURAS", RAIZ / "figuras"))
SALIDA = FIGDIR / "fig1_redocking_controls.png"
CTRL = RAIZ / "controles"
UMBRAL = 2.5
SEMILLAS = (1, 2, 3)

# (etiqueta corta, etiqueta de dos lineas, plantilla de salida, pdb de referencia)
CONTROLES = [
    ("glucosa/6M20", "D-glucose\n6M20 (PfHT1)",
     CTRL / "salidas" / "redock_glucosa_6M20_s{s}.pdbqt",
     CTRL / "ref" / "ref_glucosa_6M20.pdb"),
    ("C3361/6M2L", "C3361\n6M2L (PfHT1)",
     CTRL / "salidas_anomero" / "C3361_alfa_6M2L_s{s}.pdbqt",
     CTRL / "ref" / "ref_C3361_6M2L.pdb"),
    ("C3361/7CRZ", "C3361\n7CRZ (hGLUT3)",
     CTRL / "salidas_anomero" / "C3361_alfa_7CRZ_s{s}.pdbqt",
     CTRL / "ref" / "ref_C3361_7CRZ.pdb"),
]


# ---------------------------------------------------------------- lectura
def bloques(path):
    """Cada MODEL de un pdbqt multi-modelo, como bloque de texto PDB."""
    out, cur = [], []
    for linea in open(path):
        if linea.startswith("MODEL"):
            cur = []
        elif linea.startswith("ENDMDL"):
            if cur:
                out.append("".join(cur))
            cur = []
        elif linea.startswith(("ATOM", "HETATM")):
            cur.append(linea)
    if not out and cur:
        out.append("".join(cur))
    return out


def puntajes(path):
    return [float(l.split()[3]) for l in open(path)
            if l.startswith("REMARK VINA RESULT")]


def sin_altloc(texto):
    """Blanquea la columna 17 (altLoc).

    Trampa conocida del proyecto: la glucosa de 6M20 esta depositada con
    altLoc 'B', y tanto el parser por omision de RDKit como los filtros de
    residuo corrientes la descartan, dejando una referencia vacia. Sin esto
    el RMSD de la glucosa revienta con "Bad Conformer Id".
    """
    out = []
    for linea in texto.splitlines(True):
        if linea.startswith(("ATOM", "HETATM")) and len(linea) > 16:
            linea = linea[:16] + " " + linea[17:]
        out.append(linea)
    return "".join(out)


def leer(bloque):
    m = Chem.MolFromPDBBlock(sin_altloc(bloque), removeHs=True, sanitize=False)
    if m is None:
        return None
    m = Chem.RemoveHs(m, sanitize=False)
    try:
        Chem.SanitizeMol(m, Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES)
    except Exception:
        pass
    return m


def a_spy(m):
    conf = m.GetConformer()
    coords = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y,
                        conf.GetAtomPosition(i).z] for i in range(m.GetNumAtoms())])
    nums = np.array([a.GetAtomicNum() for a in m.GetAtoms()])
    return coords, nums, Chem.GetAdjacencyMatrix(m)


def rmsd_sim(mdock, mref):
    c1, a1, A1 = a_spy(mdock)
    c2, a2, A2 = a_spy(mref)
    if len(a1) != len(a2):
        return None
    return srmsd.symmrmsd(c1, c2, a1, a2, A1, A2, minimize=False)


def recolectar():
    """Para cada control: RMSD y puntaje de los 9 modos en cada semilla."""
    datos = {}
    for corto, _, plantilla, refpdb in CONTROLES:
        mref = leer(open(refpdb).read())
        if mref is None:
            sys.exit("no pude leer la referencia %s" % refpdb)
        rmsds, scores, es_modo1 = [], [], []
        for s in SEMILLAS:
            f = Path(str(plantilla).format(s=s))
            if not f.exists():
                sys.exit("falta %s" % f)
            bs, ps = bloques(f), puntajes(f)
            for i, (b, p) in enumerate(zip(bs, ps)):
                m = leer(b)
                r = rmsd_sim(m, mref) if m is not None else None
                if r is None:
                    continue
                rmsds.append(r)
                scores.append(p)
                es_modo1.append(i == 0)
        datos[corto] = (np.array(rmsds), np.array(scores), np.array(es_modo1))
        print("%-14s n=%2d modos  modo1 %s  mejor %.2f A" % (
            corto, len(rmsds),
            "/".join("%.2f" % x for x in np.array(rmsds)[np.array(es_modo1)]),
            min(rmsds)))
    return datos


def leer_pose_cristalina():
    f = CTRL / "puntajes_pose_cristalina.csv"
    if not f.exists():
        sys.exit("falta %s: correr primero controles/score_pose_cristalina.py" % f)
    return list(csv.DictReader(open(f)))


# ---------------------------------------------------------------- figura
def main():
    datos = recolectar()
    cristal = leer_pose_cristalina()

    aplicar()
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.2, 3.2), gridspec_kw={"width_ratios": [1.45, 1.0]})

    # ---- panel a: RMSD de los 27 modos por control
    rng = np.random.default_rng(1)
    xs = np.arange(len(CONTROLES))
    ax1.axhspan(0, UMBRAL, color=TRAMA, zorder=0)
    ax1.axhline(UMBRAL, color=GRIS, lw=0.7, ls=(0, (4, 2)), zorder=1)
    for x, (corto, etiqueta, _, _) in zip(xs, CONTROLES):
        r, _, m1 = datos[corto]
        jit = rng.uniform(-0.11, 0.11, size=len(r))
        # los modos 2-9 huecos, el modo 1 lleno: el estilo del paper usa
        # lleno frente a hueco en vez de dos colores
        ax1.scatter(x + jit[~m1], r[~m1], s=11, facecolors="none",
                    edgecolors=GRIS, linewidths=0.6, zorder=2)
        ax1.scatter(x + jit[m1], r[m1], s=26, color=NEGRO, zorder=3)
    ax1.set_xticks(xs)
    ax1.set_xticklabels([e for _, e, _, _ in CONTROLES])
    ax1.set_ylabel("RMSD to crystallographic pose (Å)")
    ax1.set_ylim(0, max(datos[c][0].max() for c, _, _, _ in CONTROLES) * 1.12)
    ax1.set_title("a", loc="left", fontweight="bold")
    ax1.annotate("↓ lower = better", xy=(0.015, 0.955), xycoords="axes fraction",
                 color=META, fontsize=8, ha="left", va="top")
    ax1.annotate("pre-set criterion, ≤ %.1f Å" % UMBRAL,
                 xy=(0.985, UMBRAL), xycoords=("axes fraction", "data"),
                 xytext=(0, 3), textcoords="offset points",
                 color=META, fontsize=8, ha="right", va="bottom")
    ax1.scatter([], [], s=26, color=NEGRO, label="mode 1")
    ax1.scatter([], [], s=11, facecolors="none", edgecolors=GRIS, linewidths=0.6,
                label="modes 2-9")
    ax1.legend(loc="upper right", handletextpad=0.4, borderaxespad=0.2,
               title="9 modes × 3 seeds", alignment="left")
    ax1.get_legend().get_title().set_fontsize(8)
    ax1.get_legend().get_title().set_color(META)

    # ---- panel b: pose cristalina minimizada frente a la que el docking halla
    ys = np.arange(len(cristal))[::-1]
    for y, fila in zip(ys, cristal):
        sm, sd = float(fila["cristal_min"]), float(fila["dock_modo1"])
        ax2.plot([sm, sd], [y, y], color=GRIS, lw=0.9, zorder=1)
        ax2.scatter([sm], [y], s=30, color=NEGRO, zorder=3)
        ax2.scatter([sd], [y], s=30, facecolors="none", edgecolors=NEGRO,
                    linewidths=0.9, zorder=3)
        d = sm - sd
        peor = d > 0
        texto = ("%+.2f" % d).replace("-", "\u2212")   # signo menos tipografico,
        # para que case con el de los ejes de matplotlib
        ax2.annotate("%s kcal/mol\n%s" % (texto, "scoring failure" if peor
                                          else "sampling failure"),
                     xy=((sm + sd) / 2, y), xytext=(0, 11 if peor else -22),
                     textcoords="offset points", color=META, fontsize=8,
                     ha="center", va="bottom" if peor else "bottom")
    ax2.set_yticks(ys)
    ax2.set_yticklabels(["%s\n%s" % (f["receptor"], f["proteina"]) for f in cristal])
    ax2.set_xlabel("Vina score (kcal/mol)")
    ax2.set_ylim(-0.75, len(cristal) - 0.25)
    ax2.set_title("b", loc="left", fontweight="bold")
    ax2.annotate("← lower = better", xy=(0.015, 0.955), xycoords="axes fraction",
                 color=META, fontsize=8, ha="left", va="top")
    ax2.scatter([], [], s=30, color=NEGRO, label="crystallographic pose, minimised")
    ax2.scatter([], [], s=30, facecolors="none", edgecolors=NEGRO, linewidths=0.9,
                label="pose the search returned (mode 1)")
    ax2.legend(loc="lower center", bbox_to_anchor=(0.5, -0.50), handletextpad=0.4)

    for ax in (ax1, ax2):
        ax.margins(0.05)
    fig.tight_layout()
    FIGDIR.mkdir(parents=True, exist_ok=True)
    escribir_leyenda(
        "Figure R. Redocking controls: the setup is not broken, and the two "
        "proteins fail in different ways.",
        ["**a**, RMSD to the crystallographic pose for all nine binding modes "
         "of each control, at three docking seeds. Filled symbols are mode 1, "
         "the pose a user would take; open symbols are modes 2 to 9. The "
         "shaded band is the pre-set success criterion of 2.5 Å. D-glucose "
         "recovers its pose in 6M20 in every seed; the reference inhibitor "
         "C3361 does not, in either protein.",
         "**b**, the minimised crystallographic pose and the pose the search "
         "returned, by Vina score. In PfHT1 6M2L the search finds a pose that "
         "scores 1.00 kcal/mol better than the crystallographic one, so the "
         "function prefers an incorrect pose: a scoring failure. In hGLUT3 "
         "7CRZ the crystallographic pose scores 0.76 kcal/mol better than "
         "anything the search returned, so the pose was never found: a "
         "sampling failure."],
        "The glucose control is a weak check, because glucose is small and "
        "nearly rigid while the compounds under test are neither; it rules out "
        "gross errors in receptor preparation and box placement, not more. The "
        "diagnosis of two failure modes rests on a single ligand, C3361, which "
        "is not a member of the test set. At eightfold search effort the "
        "margin in 7CRZ narrows to 0.13 kcal/mol, so that panel is better read "
        "as sampling failure or near-degenerate scoring (Section 3.2).")
    fig.savefig(SALIDA)
    plt.close(fig)
    print("\nescrito %s" % SALIDA)


if __name__ == "__main__":
    main()
