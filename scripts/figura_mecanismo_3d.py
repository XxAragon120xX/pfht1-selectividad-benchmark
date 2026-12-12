#!/usr/bin/env python3
"""Figura estructural: los dos modos de fallo, en 3D.

Correr desde la raiz PfHT1_paper, en el Python de WINDOWS (necesita rdkit,
spyrmsd y PyMOL; el VM del puente no los tiene, trampa 8):

    python scripts\\figura_mecanismo_3d.py

Que muestra, panel por panel: la pose cristalografica (gris oscuro) frente a la
que devolvio la busqueda (acento), en los tres controles de redocking.
  a  glucosa / 6M20  -> el montaje funciona (RMSD ~1 A)
  b  C3361  / 6M2L   -> falla la PUNTUACION (prefiere una pose incorrecta)
  c  C3361  / 7CRZ   -> falla el MUESTREO (no encuentra la pose)
Es el panel que matplotlib no puede hacer, y el complemento 3D de
figuras/fig1_redocking_controls.png, que lleva los mismos controles en 2D.

NINGUNA cifra de la figura esta escrita a mano:
  - los RMSD se recalculan con spyrmsd, con el mismo codigo que
    figura_controles_redocking.py (sin realinear, con correccion de simetria);
  - los puntajes salen de controles/puntajes_pose_cristalina.csv;
  - lo anotado queda tambien en figuras/anotaciones_mecanismo_3d.csv para
    poder cotejarlo con la Tabla 3 y la Tabla 4 del manuscrito.
La pose dibujada es la del MODO 1 de la SEMILLA 1, y la anotacion da las tres
semillas, para que el lector no confunda el modo 1 con el mejor de los 9 modos.

Entradas : ortiz_prep/{6M20,6M2L,7CRZ}.pdb
           controles/salidas/redock_glucosa_6M20_s*.pdbqt
           controles/salidas_anomero/C3361_alfa_{6M2L,7CRZ}_s*.pdbqt
           controles/ref/ref_{glucosa_6M20,C3361_6M2L,C3361_7CRZ}.pdb
           controles/puntajes_pose_cristalina.csv
Salidas  : figuras/fig_mecanismo_3d.png
           figuras/anotaciones_mecanismo_3d.csv
           figuras/paneles/mecanismo_{6M20,6M2L,7CRZ}.png  (paneles sueltos)
Estilo   : scripts/estilo_figuras.py (texto) + scripts/estilo_pymol.py (3D)

Variables de entorno: PFHT1_RAIZ, PFHT1_FIGURAS, PFHT1_PYMOL (ruta de pymol),
PFHT1_SIN_RENDER=1 para montar la figura con los paneles ya renderizados.
"""
import csv
import os
import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.pyplot as plt

RAIZ = Path(os.environ.get("PFHT1_RAIZ", Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from estilo_figuras import escribir_leyenda, panel_recortado, GRIS, META, NEGRO, aplicar                 # noqa: E402
from estilo_pymol import (estilo_ligando,
                           ACENTO, PREAMBULO, ejecutar_pymol,          # noqa: E402
                          estilo_bolsillo, estilo_proteina, guardar_png,
                          pdbqt_a_pdb)
# el RMSD y la lectura de poses son los mismos que en la figura 2D: se importan
# en vez de copiarse, para que no puedan divergir
from figura_controles_redocking import bloques, leer, rmsd_sim, sin_altloc  # noqa: E402

FIGDIR = Path(os.environ.get("PFHT1_FIGURAS", RAIZ / "figuras"))
PANELES = FIGDIR / "paneles"
TMP = FIGDIR / "_tmp_mecanismo"
SALIDA = FIGDIR / "fig_mecanismo_3d.png"
CSV_ANOT = FIGDIR / "anotaciones_mecanismo_3d.csv"
CTRL = RAIZ / "controles"
SEMILLAS = (1, 2, 3)

# (receptor, letra, titulo, ligando, plantilla de salidas, referencia)
CONTROLES = [
    ("6M20", "a", "Glucose returns to its crystal pose", "D-glucose",
     CTRL / "salidas" / "redock_glucosa_6M20_s{s}.pdbqt",
     CTRL / "ref" / "ref_glucosa_6M20.pdb"),
    ("6M2L", "b", "In PfHT1 the score prefers a wrong pose", "C3361",
     CTRL / "salidas_anomero" / "C3361_alfa_6M2L_s{s}.pdbqt",
     CTRL / "ref" / "ref_C3361_6M2L.pdb"),
    ("7CRZ", "c", "In hGLUT3 the search never finds the pose", "C3361",
     CTRL / "salidas_anomero" / "C3361_alfa_7CRZ_s{s}.pdbqt",
     CTRL / "ref" / "ref_C3361_7CRZ.pdb"),
]
PROTE = {"6M20": "PfHT1", "6M2L": "PfHT1", "7CRZ": "hGLUT3"}


def rmsds_modo1(plantilla, refpdb):
    """RMSD del modo 1 en cada semilla, y el mejor de los 9 x 3 modos."""
    mref = leer(open(refpdb).read())
    if mref is None:
        sys.exit("no pude leer la referencia %s" % refpdb)
    m1, todos = [], []
    for s in SEMILLAS:
        f = Path(str(plantilla).format(s=s))
        if not f.exists():
            sys.exit("falta %s" % f)
        for i, b in enumerate(bloques(f)):
            m = leer(b)
            r = rmsd_sim(m, mref) if m is not None else None
            if r is None:
                continue
            todos.append(r)
            if i == 0:
                m1.append(r)
    if len(m1) != len(SEMILLAS):
        sys.exit("esperaba %d modos 1 y hay %d en %s"
                 % (len(SEMILLAS), len(m1), plantilla))
    return m1, min(todos), len(todos)


def leer_pose_cristalina():
    f = CTRL / "puntajes_pose_cristalina.csv"
    if not f.exists():
        sys.exit("falta %s: correr primero controles/score_pose_cristalina.py" % f)
    return {fila["receptor"]: fila for fila in csv.DictReader(open(f))}


def _separacion(pdb_a, pdb_b):
    """Distancia minima entre dos PDB, en A. Para asertar que el receptor y el
    ligando estan en el mismo marco de coordenadas (trampa 26)."""
    import math

    def xyz(ruta):
        out = []
        for l in open(str(ruta), errors="replace"):
            if l[:6].strip() in ("ATOM", "HETATM") and len(l) > 54:
                try:
                    out.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
                except ValueError:
                    pass
        return out

    A, B = xyz(pdb_a), xyz(pdb_b)
    if not A or not B:
        return 1e9
    return min(math.dist(a, b) for a in A for b in B)


def preparar_y_renderizar():
    """Escribe los .pdb de trabajo, el .pml, y renderiza los tres paneles."""
    TMP.mkdir(parents=True, exist_ok=True)
    PANELES.mkdir(parents=True, exist_ok=True)
    pml = [PREAMBULO]
    for rec, _, _, _, plantilla, refpdb in CONTROLES:
        # pose cristalografica de referencia, sin altLoc (trampa 1)
        cris = TMP / ("cristal_%s.pdb" % rec)
        cris.write_text(sin_altloc(open(refpdb).read()))
        # modo 1 de la semilla 1, con el elemento reescrito
        f = Path(str(plantilla).format(s=SEMILLAS[0]))
        dock = TMP / ("dock_%s.pdb" % rec)
        dock.write_text(pdbqt_a_pdb(bloques(f)[0]))
        # TRAMPA 26: ortiz_prep/*.pdb NO son los receptores dockeados y para
        # 6M20 estan a 25 A del sitio. El que produjo el resultado es el de
        # docking_local/receptors, y ademas ya viene alineado.
        rpdbqt = RAIZ / "docking_local" / "receptors" / ("%s.pdbqt" % rec)
        if not rpdbqt.exists():
            sys.exit("falta el receptor dockeado %s" % rpdbqt)
        prot = TMP / ("receptor_%s.pdb" % rec)
        prot.write_text(pdbqt_a_pdb(open(rpdbqt).read()))
        # comprobacion dura: el receptor tiene que envolver la pose cristalina
        if _separacion(prot, cris) > 5.0:
            sys.exit("el receptor %s queda a %.1f A de la pose cristalina: marco "
                     "de coordenadas equivocado (trampa 26)"
                     % (rec, _separacion(prot, cris)))
        png = PANELES / ("mecanismo_%s.png" % rec)
        pml.append("""
# ---------------- {rec} ----------------
delete all
load {prot}, prot
load {cris}, crystal
load {dock}, docked
remove prot and not polymer
hide everything
{est_prot}
{est_cris}
{est_dock}
{est_bols}
orient crystal
turn x, -12
zoom crystal or docked, 2.6
{png}
print "panel listo: {rec}"
""".format(rec=rec,
           prot=str(prot).replace("\\", "/"),
           cris=str(cris).replace("\\", "/"),
           dock=str(dock).replace("\\", "/"),
           est_cris=estilo_ligando("crystal", "ref_gris"),
           est_dock=estilo_ligando("docked", "acento"),
           est_prot=estilo_proteina("prot"),
           est_bols=estilo_bolsillo("pocket", "crystal or docked"),
           png=guardar_png(png)))
    ruta = TMP / "mecanismo_3d.pml"
    ruta.write_text("\n".join(pml))
    print("escrito %s" % ruta)
    if os.environ.get("PFHT1_SIN_RENDER"):
        print("PFHT1_SIN_RENDER=1: no renderizo, uso los paneles que haya")
        return
    print(ejecutar_pymol(ruta).strip()[-800:])


def main():
    datos, cristal = {}, leer_pose_cristalina()
    for rec, _, _, _, plantilla, refpdb in CONTROLES:
        m1, mejor, n = rmsds_modo1(plantilla, refpdb)
        datos[rec] = dict(modo1=m1, mejor=mejor, n=n)
        print("%-5s modo 1: %s A   mejor de %d modos: %.2f A"
              % (rec, ", ".join("%.2f" % x for x in m1), n, mejor))

    preparar_y_renderizar()

    # cifras anotadas, para cotejarlas con las Tablas 3 y 4
    FIGDIR.mkdir(parents=True, exist_ok=True)
    with open(CSV_ANOT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["receptor", "proteina", "rmsd_modo1_s1", "rmsd_modo1_s2",
                    "rmsd_modo1_s3", "rmsd_mejor_modo", "n_modos",
                    "cristal_min", "dock_modo1", "diferencia", "diagnostico"])
        for rec, _, _, _, _, _ in CONTROLES:
            d, c = datos[rec], cristal.get(rec, {})
            w.writerow([rec, PROTE[rec]] + ["%.2f" % x for x in d["modo1"]]
                       + ["%.2f" % d["mejor"], d["n"],
                          c.get("cristal_min", ""), c.get("dock_modo1", ""),
                          c.get("diferencia", ""), c.get("diagnostico", "")])
    print("escrito %s" % CSV_ANOT)

    # ------------------------------------------------------------ montaje
    aplicar()
    leyenda = []
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.70))
    for ax, (rec, letra, titulo, lig, _, _) in zip(axes, CONTROLES):
        png = PANELES / ("mecanismo_%s.png" % rec)
        if not png.exists():
            sys.exit("falta el panel %s: correr sin PFHT1_SIN_RENDER" % png)
        ax.imshow(panel_recortado(png))
        ax.set_axis_off()
        # Peticion suya del 11 dic: en el panel va SOLO la letra. Todo lo
        # descriptivo baja a la leyenda, que es la convencion de revista y
        # ademas evita que los pies de panel se pisen entre si.
        ax.set_title(letra, loc="left", fontsize=9, fontweight="bold")
        d, c = datos[rec], cristal.get(rec)
        trozo = ["**%s**, %s in %s (%s). Mode 1 RMSD %s Å across three seeds; "
                 "best of %d modes %.2f Å."
                 % (letra, lig, rec, PROTE[rec],
                    "/".join("%.1f" % x for x in d["modo1"]), d["n"], d["mejor"])]
        if c:
            dif = float(c["diferencia"])
            trozo.append(
                "The minimised crystallographic pose scores %s kcal/mol relative "
                "to mode 1, a %s."
                % (("%+.2f" % dif).replace("-", "−"),
                   "scoring failure" if dif > 0 else
                   "sampling failure, or near-degenerate scoring"))
        leyenda.append(" ".join(trozo))
    fig.subplots_adjust(left=0.01, right=0.99, top=0.92, bottom=0.02, wspace=0.04)
    escribir_leyenda(
        "Figure M. Redocking controls in three dimensions.",
        leyenda,
        "Grey, the crystallographic pose; orange, the pose the search returned "
        "(mode 1, seed 1). Ligands are drawn ball-and-stick, the receptor as a "
        "translucent cartoon with the side chains within 5 Å of the ligand as "
        "thin lines. Receptors are the ones used for docking "
        "(docking_local/receptors), not the deposited coordinates. "
        "Panels are not at a common scale: a is magnified, because glucose is much "
        "smaller than C3361, so apparent displacements should be read from the "
        "RMSD values quoted above and not compared by eye across panels. "
        "This figure reproduces Tables 3 and 4; the RMSD is imported from "
        "figura_controles_redocking.py so that the two figures cannot diverge.")
    fig.savefig(SALIDA)
    plt.close(fig)
    print("escrito %s" % SALIDA)


if __name__ == "__main__":
    main()
