#!/usr/bin/env python3
"""Figura 2 (estructural): los dos modos de fallo del docking, en 3D + diagnóstico.

Correr desde la raiz PfHT1_paper en Windows (requiere rdkit, spyrmsd y PyMOL):
    python scripts\\figura_mecanismo_3d.py

Diseño editorial:
  - PyMOL renderiza los 3 paneles 3D sin texto sobre fondo transparente, con
    hélices cilíndricas translúcidas, carbonos codificados por estado
    (gris oscuro = cristal; naranja Okabe-Ito = modo 1) preservando heteroátomos
    (O, N, S), cadenas laterales ancladas por puentes de hidrógeno cristalográficos
    (<= 3.3 A) en sticks finos, e iluminación con oclusión ambiental.
  - Matplotlib ensambla la figura en Times New Roman (9/8/7 pt) con una banda
    diagnóstica inferior (RMSD vs umbral 2.0 A y delta-score) calculada
    directamente desde las trayectorias y controles/puntajes_pose_cristalina.csv.
"""
import csv
import os
import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

RAIZ = Path(os.environ.get("PFHT1_RAIZ", Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from estilo_figuras import (  # noqa: E402
    ACENTO,
    GRIS,
    META,
    NEGRO,
    TRAMA,
    aplicar,
    escribir_leyenda,
    panel_recortado,
)
from estilo_pymol import (  # noqa: E402
    ACENTO as ACENTO_RGB,
    GRIS_OSCURO,
    ejecutar_pymol,
    guardar_png,
    pdbqt_a_pdb,
)
from figura_controles_redocking import bloques, leer, rmsd_sim, sin_altloc  # noqa: E402

FIGDIR = Path(os.environ.get("PFHT1_FIGURAS", RAIZ / "figuras"))
PANELES = FIGDIR / "paneles"
TMP = FIGDIR / "_tmp_mecanismo"
SALIDA = FIGDIR / "fig_mecanismo_3d.png"
CSV_ANOT = FIGDIR / "anotaciones_mecanismo_3d.csv"
CTRL = RAIZ / "controles"
SEMILLAS = (1, 2, 3)

CONTROLES = [
    (
        "6M20",
        "a",
        "D-glucose / PfHT1 (6M20)",
        "Valid redocking",
        "D-glucose",
        CTRL / "salidas" / "redock_glucosa_6M20_s{s}.pdbqt",
        CTRL / "ref" / "ref_glucosa_6M20.pdb",
    ),
    (
        "6M2L",
        "b",
        "C3361 / PfHT1 (6M2L)",
        "Scoring failure",
        "C3361",
        CTRL / "salidas_anomero" / "C3361_alfa_6M2L_s{s}.pdbqt",
        CTRL / "ref" / "ref_C3361_6M2L.pdb",
    ),
    (
        "7CRZ",
        "c",
        "C3361 / hGLUT3 (7CRZ)",
        "Sampling failure",
        "C3361",
        CTRL / "salidas_anomero" / "C3361_alfa_7CRZ_s{s}.pdbqt",
        CTRL / "ref" / "ref_C3361_7CRZ.pdb",
    ),
]
PROTE = {"6M20": "PfHT1", "6M2L": "PfHT1", "7CRZ": "hGLUT3"}

# Preámbulo de estudio de alta calidad (sin texto en PyMOL)
PREAMBULO_ESTUDIO = """
set ray_opaque_background, 0
set antialias, 2
set orthoscopic, on
set depth_cue, 0
set ray_trace_fog, 0

# Iluminación de estudio + oclusión ambiental suave
set ray_trace_mode, 1
set ray_trace_gain, 0.08
set ray_trace_color, grey30
set ambient, 0.38
set direct, 0.55
set reflect, 0.25
set specular, 0.22
set shininess, 18
set ray_shadows, 1
set shadow_intensity, 0.22
set ambient_occlusion_mode, 1
set ambient_occlusion_scale, 18
set ambient_occlusion_smooth, 10

# Hélices cilíndricas translúcidas para contexto arquitectónico limpio
set cartoon_cylindrical_helices, 1
set cartoon_helix_radius, 1.35
set cartoon_transparency, 0.82
set cartoon_fancy_helices, 1

# Geometría molecular
set stick_radius, 0.14
set sphere_scale, 0.23
set line_width, 1.1
set dash_width, 1.8
set dash_gap, 0.32
set dash_radius, 0.045
set label_size, -1

# Paleta del manuscrito
set_color ref_c, [%.3f, %.3f, %.3f]
set_color dock_c, [%.3f, %.3f, %.3f]
set_color prot_c, [0.82, 0.84, 0.87]
set_color pocket_c, [0.52, 0.55, 0.60]
set_color hbond_c, [0.25, 0.28, 0.32]
""" % (GRIS_OSCURO + ACENTO_RGB)


def rmsds_modo1(plantilla, refpdb):
    """RMSD del modo 1 en cada semilla y el mejor de los 9 x 3 modos."""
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
        sys.exit(
            "esperaba %d modos 1 y hay %d en %s"
            % (len(SEMILLAS), len(m1), plantilla)
        )
    return m1, min(todos), len(todos)


def leer_pose_cristalina():
    f = CTRL / "puntajes_pose_cristalina.csv"
    if not f.exists():
        sys.exit("falta %s: correr primero controles/score_pose_cristalina.py" % f)
    return {fila["receptor"]: fila for fila in csv.DictReader(open(f))}


def _separacion(pdb_a, pdb_b):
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
    """Genera los PDB de trabajo, el script .pml y renderiza los 3 paneles 3D."""
    TMP.mkdir(parents=True, exist_ok=True)
    PANELES.mkdir(parents=True, exist_ok=True)
    pml = [PREAMBULO_ESTUDIO]

    for rec, _, _, _, _, plantilla, refpdb in CONTROLES:
        cris = TMP / ("cristal_%s.pdb" % rec)
        cris.write_text(sin_altloc(open(refpdb).read()))

        f = Path(str(plantilla).format(s=SEMILLAS[0]))
        dock = TMP / ("dock_%s.pdb" % rec)
        dock.write_text(pdbqt_a_pdb(bloques(f)[0]))

        rpdbqt = RAIZ / "docking_local" / "receptors" / ("%s.pdbqt" % rec)
        if not rpdbqt.exists():
            sys.exit("falta el receptor dockeado %s" % rpdbqt)
        prot = TMP / ("receptor_%s.pdb" % rec)
        prot.write_text(pdbqt_a_pdb(open(rpdbqt).read()))

        if _separacion(prot, cris) > 5.0:
            sys.exit(
                "el receptor %s queda a %.1f A de la pose cristalina (trampa 26)"
                % (rec, _separacion(prot, cris))
            )

        png = PANELES / ("mecanismo_%s.png" % rec)
        pml.append(
            """
# ---------------- {rec} ----------------
delete all
load {prot}, prot
load {cris}, crystal
load {dock}, docked
remove prot and not polymer
hide everything

# 1. Arquitectura de la proteína (hélices cilíndricas translúcidas)
show cartoon, prot and polymer
color prot_c, prot

# 2. Bolsillo circundante (5 A) en líneas muy finas + residuos con H-bond en sticks delgados
select pocket_all, byres (prot and polymer within 5.0 of (crystal or docked))
show lines, pocket_all and sidechain
color grey70, pocket_all and sidechain

select hb_res, byres ((prot and polymer and (elem N or elem O)) within 3.3 of (crystal and (elem N or elem O)))
show sticks, hb_res and sidechain
set stick_radius, 0.075, hb_res
color pocket_c, hb_res and sidechain and elem C
util.cnc hb_res and sidechain

# 3. Puentes de hidrógeno cristalográficos (anclaje nativo)
distance hbonds, crystal and (elem N or elem O), hb_res and sidechain and (elem N or elem O), 3.3, mode=2
hide labels, hbonds
color hbond_c, hbonds

# 4. Pose cristalográfica (referencia: carbonos gris oscuro + heteroátomos químicos)
show sticks, crystal
show spheres, crystal
set stick_radius, 0.13, crystal
set sphere_scale, 0.21, crystal
color ref_c, crystal and elem C
util.cnc crystal

# 5. Pose predicha Modo 1 (acento: carbonos naranja Okabe-Ito + heteroátomos químicos)
show sticks, docked
show spheres, docked
set stick_radius, 0.145, docked
set sphere_scale, 0.23, docked
color dock_c, docked and elem C
util.cnc docked

# 6. Encuadre limpio orientado al sitio de unión
orient crystal
turn x, -15
turn y, 10
zoom crystal or docked, 3.0
{png}
print "panel listo: {rec}"
""".format(
                rec=rec,
                prot=str(prot).replace("\\", "/"),
                cris=str(cris).replace("\\", "/"),
                dock=str(dock).replace("\\", "/"),
                png=guardar_png(png, ancho=1600, alto=1400),
            )
        )

    ruta = TMP / "mecanismo_3d.pml"
    ruta.write_text("\n".join(pml))
    print("escrito %s" % ruta)
    if os.environ.get("PFHT1_SIN_RENDER"):
        print("PFHT1_SIN_RENDER=1: no renderizo, uso los paneles que haya")
        return
    print(ejecutar_pymol(ruta).strip()[-800:])


def main():
    datos, cristal = {}, leer_pose_cristalina()
    for rec, _, _, _, _, plantilla, refpdb in CONTROLES:
        m1, mejor, n = rmsds_modo1(plantilla, refpdb)
        datos[rec] = dict(modo1=m1, mejor=mejor, n=n)
        print(
            "%-5s modo 1: %s A | mejor de %d modos: %.2f A"
            % (rec, ", ".join("%.2f" % x for x in m1), n, mejor)
        )

    preparar_y_renderizar()

    # Guardar CSV auditado para cotejar con Tablas 3 y 4
    FIGDIR.mkdir(parents=True, exist_ok=True)
    with open(CSV_ANOT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            [
                "receptor",
                "proteina",
                "rmsd_modo1_s1",
                "rmsd_modo1_s2",
                "rmsd_modo1_s3",
                "rmsd_mejor_modo",
                "n_modos",
                "cristal_min",
                "dock_modo1",
                "diferencia",
                "diagnostico",
            ]
        )
        for rec, _, _, _, _, _, _ in CONTROLES:
            d, c = datos[rec], cristal.get(rec, {})
            w.writerow(
                [rec, PROTE[rec]]
                + ["%.2f" % x for x in d["modo1"]]
                + [
                    "%.2f" % d["mejor"],
                    d["n"],
                    c.get("cristal_min", ""),
                    c.get("dock_modo1", ""),
                    c.get("diferencia", ""),
                    c.get("diagnostico", ""),
                ]
            )
    print("escrito %s" % CSV_ANOT)

    # ------------------------------------------------------------ montaje editorial
    aplicar()
    fig = plt.figure(figsize=(7.2, 3.55))
    gs = fig.add_gridspec(
        2,
        3,
        height_ratios=[4.3, 1.15],
        left=0.02,
        right=0.98,
        top=0.88,
        bottom=0.14,
        wspace=0.08,
        hspace=0.06,
    )

    max_rmsd = max(
        max(datos[r]["modo1"][0], datos[r]["mejor"]) for r, *_ in CONTROLES
    )
    xlim_bar = max(6.5, max_rmsd * 1.18)

    leyenda_texto = []
    for col, (rec, letra, subtitulo, estado, lig, _, _) in enumerate(CONTROLES):
        # --- Panel superior: render 3D ---
        ax3d = fig.add_subplot(gs[0, col])
        png = PANELES / ("mecanismo_%s.png" % rec)
        if not png.exists():
            sys.exit("falta el panel %s: correr sin PFHT1_SIN_RENDER" % png)
        ax3d.imshow(panel_recortado(png, margen=0.025))
        ax3d.set_axis_off()
        ax3d.text(
            0.01,
            0.99,
            letra,
            transform=ax3d.transAxes,
            fontsize=9,
            fontweight="bold",
            va="top",
            ha="left",
            color=NEGRO,
        )
        ax3d.text(
            0.10,
            0.985,
            subtitulo,
            transform=ax3d.transAxes,
            fontsize=8,
            va="top",
            ha="left",
            color=META,
        )

        # --- Panel inferior: barra diagnóstica RMSD + Delta Score ---
        axb = fig.add_subplot(gs[1, col])
        d = datos[rec]
        c = cristal.get(rec, {})
        r_m1 = d["modo1"][0]
        r_best = d["mejor"]

        # Zona de éxito (< 2.0 A) sombreada sutilmente
        axb.axvspan(0, 2.0, color=TRAMA, zorder=0)
        axb.axvline(2.0, color=META, linestyle="--", linewidth=0.7, zorder=1)

        # Barras horizontales: Mejor pose muestreada vs Modo 1 (top-1)
        y_pos = [0, 1]
        vals = [r_best, r_m1]
        cols = [GRIS, ACENTO if r_m1 > 2.0 else NEGRO]
        axb.barh(y_pos, vals, height=0.48, color=cols, edgecolor="none", zorder=2)

        for y, v in zip(y_pos, vals):
            axb.text(
                v + xlim_bar * 0.025,
                y,
                "%.2f Å" % v,
                va="center",
                ha="left",
                fontsize=7,
                color=NEGRO,
            )

        axb.set_yticks(y_pos)
        if col == 0:
            axb.set_yticklabels(["Best of 27", "Mode 1"], fontsize=7)
        else:
            axb.set_yticklabels(["", ""])
        axb.set_xlim(0, xlim_bar)
        axb.set_ylim(-0.55, 1.65)
        axb.set_xlabel("Heavy-atom RMSD (Å)", fontsize=7, labelpad=2)
        axb.tick_params(axis="x", labelsize=7)
        axb.spines["left"].set_linewidth(0.6)
        axb.spines["bottom"].set_linewidth(0.6)

        # Etiqueta diagnóstica superior derecha de la barra
        if c:
            dif = float(c["diferencia"])
            dif_txt = ("%+.2f" % dif).replace("-", "−")
            axb.text(
                0.98,
                1.04,
                "%s (ΔE = %s kcal/mol)" % (estado, dif_txt),
                transform=axb.transAxes,
                ha="right",
                va="bottom",
                fontsize=7,
                color=ACENTO if r_m1 > 2.0 else NEGRO,
            )

        # Construcción automática de la leyenda del manuscrito
        trozo = [
            "**%s**, %s in %s (%s). Mode 1 RMSD %s Å across three seeds; "
            "best of %d modes %.2f Å."
            % (
                letra,
                lig,
                rec,
                PROTE[rec],
                "/".join("%.1f" % x for x in d["modo1"]),
                d["n"],
                d["mejor"],
            )
        ]
        if c:
            dif = float(c["diferencia"])
            trozo.append(
                "The minimised crystallographic pose scores %s kcal/mol relative "
                "to mode 1, diagnosing a %s."
                % (
                    ("%+.2f" % dif).replace("-", "−"),
                    "scoring failure"
                    if dif > 0
                    else "sampling failure, or near-degenerate scoring",
                )
            )
        leyenda_texto.append(" ".join(trozo))

    # Leyenda visual compacta centrada en el borde superior
    handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="#2e2e2e",
            markerfacecolor="#2e2e2e",
            markersize=4.5,
            lw=1.3,
            label="Crystallographic pose (C grey; O/N/S by element)",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            color=ACENTO,
            markerfacecolor=ACENTO,
            markersize=4.5,
            lw=1.3,
            label="Predicted Mode 1 (seed 1; C orange)",
        ),
        Line2D(
            [0],
            [0],
            color="#404752",
            linestyle=":",
            lw=1.1,
            label="Crystal polar contact (≤ 3.3 Å)",
        ),
        Patch(facecolor=TRAMA, edgecolor="none", label="Success zone (< 2.0 Å)"),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.99),
        ncol=4,
        fontsize=7,
        frameon=False,
        columnspacing=1.2,
        handletextpad=0.5,
    )

    escribir_leyenda(
        "Figure 2. Structural diagnosis of redocking controls in three dimensions.",
        leyenda_texto,
        "Top panels show the docked receptor architecture (translucent cylindrical "
        "helices), binding-pocket side chains within 5 Å (thin lines), side chains "
        "forming crystallographic polar contacts ≤ 3.3 Å (thin sticks; dashed lines), "
        "the crystallographic ligand reference (dark grey carbons), and the top-ranked "
        "AutoDock Vina pose from seed 1 (orange carbons), rendered in ball-and-stick "
        "with element-coloured heteroatoms. Bottom panels quantify heavy-atom "
        "symmetry-corrected RMSD for Mode 1 (seed 1) and the lowest-RMSD pose among "
        "all 27 sampled modes (9 modes × 3 seeds) relative to the 2.0 Å threshold "
        "(shaded), annotated with the Vina score gap ΔE = E_crystal,min − E_Mode 1.",
    )

    fig.savefig(SALIDA, dpi=400)
    plt.close(fig)
    print("escrito %s" % SALIDA)


if __name__ == "__main__":
    main()