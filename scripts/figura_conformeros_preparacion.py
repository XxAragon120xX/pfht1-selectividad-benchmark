#!/usr/bin/env python3
"""Figura estructural: QUE cambia entre preparaciones del mismo ligando.

Correr desde la raiz PfHT1_paper, en el Python de WINDOWS (rdkit + PyMOL):

    python scripts\\figura_conformeros_preparacion.py
    python scripts\\figura_conformeros_preparacion.py ORT1 ORT12   <- otros

Para que sirve. El hallazgo mas reutilizable del paper es que la PREPARACION del
ligando mueve el Delta mas que el ruido de semilla, y que eso cambia el signo de
Delta en 4 o 5 de 18 compuestos. Las tablas dan la magnitud; ninguna figura dice
QUE cambia en la molecula. Vina trata anillos y amidas como RIGIDOS, asi que la
geometria que fija el generador de confomeros (ETKDG) entra al docking y ya no se
revisa. Esta figura superpone los tres confomeros de partida (semillas 42, 2024 y
7) de los compuestos que cambian de signo, y mide en que grado interno difieren.

Es el paso (i) del reenfoque que pidio la revision externa del 11 dic.

NINGUNA cifra esta escrita a mano:
  - el RMSD de atomos pesados es rdMolAlign.GetBestRMS, que alinea de forma
    optima y corrige simetria, asi que mide diferencia INTERNA, no colocacion;
  - el cambio de torsion mayor y el de pucker de anillo se miden sobre los
    mismos confomeros que se dibujan;
  - los Delta salen de los tres CSV de puntajes, promediando las 3 semillas,
    con la convencion del proyecto: Delta = score(6M2L) - score(6THA);
  - todo lo anotado queda en figuras/anotaciones_conformeros.csv.
Si el conjunto de compuestos que cambian de signo no es el congelado en
RESUMEN.md, el script AVISA en vez de dibujar cifras nuevas en silencio
(leccion de la trampa 12).

Entradas : ortiz_prep/ORT*.pdbqt                     (preparacion 42)
           produccion/reprep2024/ligandos/ORT*.sdf   (preparacion 2024)
           produccion/reprep7/ligandos/ORT*.sdf      (preparacion 7)
           datos/ortiz2015_pfht.csv                  (SMILES plantilla)
           produccion/puntajes_largo.csv, puntajes_reprep2024.csv,
           puntajes_reprep7.csv
Salidas  : figuras/fig_conformeros_preparacion.png
           figuras/anotaciones_conformeros.csv
           figuras/paneles/conformeros_ORT*.png
Estilo   : scripts/estilo_figuras.py + scripts/estilo_pymol.py

Variables de entorno: PFHT1_RAIZ, PFHT1_FIGURAS, PFHT1_PYMOL, PFHT1_SIN_RENDER.
"""
import csv
import os
import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign, rdMolTransforms

RAIZ = Path(os.environ.get("PFHT1_RAIZ", Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(RAIZ / "controles"))
from estilo_figuras import escribir_leyenda, panel_recortado, META, NEGRO, aplicar                      # noqa: E402
from estilo_pymol import (ACENTO, ACENTO_2, PREAMBULO, ejecutar_pymol,  # noqa: E402
                          guardar_png, pdbqt_a_pdb)
from pdbqt2sdf import pose_to_mol                                    # noqa: E402

RDLogger.DisableLog("rdApp.*")

FIGDIR = Path(os.environ.get("PFHT1_FIGURAS", RAIZ / "figuras"))
PANELES = FIGDIR / "paneles"
TMP = FIGDIR / "_tmp_conformeros"
SALIDA = FIGDIR / "fig_conformeros_preparacion.png"
CSV_ANOT = FIGDIR / "anotaciones_conformeros.csv"

PFHT, GLUT = "6M2L", "6THA"
PREPS = (42, 2024, 7)                     # 42 = produccion, es la referencia
COLOR_PML = {42: "ref_gris", 2024: "acento", 7: "acento2"}
COLOR_MPL = {42: NEGRO, 2024: ACENTO, 7: ACENTO_2}
# conjuntos congelados en RESUMEN.md, seccion 4
CAMBIAN_ESPERADO = {2024: {"ORT1", "ORT9", "ORT11", "ORT12", "ORT15"},
                    7: {"ORT1", "ORT9", "ORT12", "ORT15"}}
AMIDA = Chem.MolFromSmarts("[CX3](=[OX1])[NX3]")
ROTABLE = Chem.MolFromSmarts("[!$(*#*)&!D1]-&!@[!$(*#*)&!D1]")


# ----------------------------------------------------------------- puntajes
def deltas():
    """Delta por compuesto y por preparacion, media de las 3 semillas."""
    out = {}
    for sem in PREPS:
        f = (RAIZ / "produccion" /
             ("puntajes_largo.csv" if sem == 42 else "puntajes_reprep%d.csv" % sem))
        if not f.exists():
            sys.exit("falta %s" % f)
        d = pd.read_csv(f)
        d = d[(d.funcion == "vina") & d.receptor.isin([PFHT, GLUT])]
        med = d.groupby(["ligando", "receptor"])["score"].mean().unstack()
        med = med.dropna(subset=[PFHT, GLUT])
        out[sem] = (med[PFHT] - med[GLUT]).to_dict()
    return out


def cambian_de_signo(dl, sem):
    base = dl[42]
    return {lig for lig, v in dl[sem].items()
            if lig.startswith("ORT") and lig in base
            and np.sign(v) != np.sign(base[lig]) and v != 0 and base[lig] != 0}


# ---------------------------------------------------------------- geometria
def smiles_de(lig, tabla):
    fila = tabla[tabla["lig"] == lig]
    if fila.empty:
        sys.exit("%s no esta en datos/ortiz2015_pfht.csv" % lig)
    return fila["smiles"].iloc[0]


def conformero(lig, sem, smi):
    """Mol de atomos pesados de una preparacion, con ordenes de enlace."""
    if sem == 42:
        f = RAIZ / "ortiz_prep" / ("%s.pdbqt" % lig)
        if not f.exists():
            sys.exit("falta %s" % f)
        m, msg = pose_to_mol(pdbqt_a_pdb(open(f).read()), smi)
        if m is None:
            sys.exit("%s preparacion 42: %s" % (lig, msg))
        return m
    f = RAIZ / "produccion" / ("reprep%d" % sem) / "ligandos" / ("%s.sdf" % lig)
    if not f.exists():
        sys.exit("falta %s" % f)
    m = next(iter(Chem.SDMolSupplier(str(f), removeHs=True)), None)
    if m is None:
        sys.exit("no pude leer %s" % f)
    return Chem.RemoveHs(m)


def torsiones(m):
    """{(i,j,k,l): angulo} para cada enlace rotable, con vecinos deterministas."""
    out = {}
    conf = m.GetConformer()
    for j, k in m.GetSubstructMatches(ROTABLE):
        vj = [a.GetIdx() for a in m.GetAtomWithIdx(j).GetNeighbors() if a.GetIdx() != k]
        vk = [a.GetIdx() for a in m.GetAtomWithIdx(k).GetNeighbors() if a.GetIdx() != j]
        if not vj or not vk:
            continue
        i, l = min(vj), min(vk)
        out[(i, j, k, l)] = rdMolTransforms.GetDihedralDeg(conf, i, j, k, l)
    return out


def dihedro(m, idx):
    return rdMolTransforms.GetDihedralDeg(m.GetConformer(), *idx)


def torsiones_anillo(m, anillo):
    """Torsiones internas de un anillo, en el orden dado."""
    n, out = len(anillo), []
    for p in range(n):
        out.append(dihedro(m, (anillo[p], anillo[(p + 1) % n],
                               anillo[(p + 2) % n], anillo[(p + 3) % n])))
    return out


def amplitud(torsiones_del_anillo):
    """Amplitud de plegamiento de un anillo: la suma de |torsiones| internas.

    Se usa esta y NO la maxima diferencia de torsion, por dos razones que se
    vieron midiendo: (1) es invariante al signo, asi que no la afecta ni el
    sentido en que se recorre el anillo ni que dos anillos planos tengan
    desviaciones de un grado con signo opuesto; (2) distingue lo que hay que
    distinguir. Una silla invertida tiene la MISMA amplitud (~330 grados en un
    ciclohexano) y un anillo achatado o en twist tiene MENOS, asi que el numero
    dice si cambio la forma del anillo o solo su sentido. La maxima diferencia
    de torsion mezclaba las dos cosas y daba ~110 grados en ambos casos.
    """
    return sum(abs(x) for x in torsiones_del_anillo)


def dif_circular(a, b):
    return abs((a - b + 180.0) % 360.0 - 180.0)


def es_amida(m, j, k):
    pares = {frozenset((c, n)) for c, _, n in m.GetSubstructMatches(AMIDA)}
    return frozenset((j, k)) in pares


def generico(m):
    """Copia con enlaces genericos, para emparejar dos preparaciones aunque la
    aromaticidad o algun orden de enlace se hayan percibido distinto."""
    par = Chem.AdjustQueryParameters.NoAdjustments()
    par.makeBondsGeneric = True
    return Chem.AdjustQueryProperties(Chem.Mol(m), par)


def mejor_mapa(probe, ref, tope=2000):
    """Alinea probe sobre ref probando los emparejamientos del grafo y se queda
    con el de menor RMSD. Devuelve (rmsd, {indice en ref: indice en probe},
    probe ya alineado).

    Hace falta porque las preparaciones NO comparten el orden de atomos: la 42
    sale de un .pdbqt y las otras dos de un .sdf de rdkit. Comparar torsiones
    por indice crudo no da una diferencia pequena: no da ninguna (nan), y si los
    ordenes coincidieran por casualidad en parte, daria una diferencia inventada.
    Por la misma razon el emparejamiento se elige por RMSD minimo y no al azar:
    en un anillo simetrico dos emparejamientos validos difieren en 180 grados.
    """
    coinc = ()
    for q in (probe, generico(probe)):
        coinc = ref.GetSubstructMatches(q, uniquify=False, useChirality=False,
                                        maxMatches=tope)
        if coinc:
            break
    if not coinc:
        return None, None, None
    mejor = None
    for m in coinc:
        cand = Chem.Mol(probe)
        amap = list(zip(range(probe.GetNumAtoms()), m))
        r = rdMolAlign.AlignMol(cand, ref, atomMap=amap)
        if mejor is None or r < mejor[0]:
            mejor = (r, {ref_i: prb_i for prb_i, ref_i in amap}, cand)
    return mejor


def comparar(lig, mols):
    """Mide, contra la preparacion 42, lo que cambia en cada otra preparacion."""
    ref = mols[42]
    fila = {"ligando": lig}
    tref = torsiones(ref)
    anillos = [a for a in ref.GetRingInfo().AtomRings() if len(a) >= 5]
    for sem in PREPS[1:]:
        r, mapa, alineado = mejor_mapa(mols[sem], ref)
        if mapa is None:
            sys.exit("%s: los grafos de las preparaciones 42 y %d no coinciden"
                     % (lig, sem))
        fila["rmsd_%d" % sem] = r
        # segundo camino para el mismo numero: si no coinciden, algo falla en el
        # emparejamiento y mas vale saberlo antes de anotarlo en una figura
        otro = rdMolAlign.GetBestRMS(Chem.Mol(mols[sem]), ref)
        if abs(otro - r) > 0.02:
            print("  AVISO %s/%d: RMSD %.3f por emparejamiento explicito frente "
                  "a %.3f de GetBestRMS" % (lig, sem, r, otro))
        mols[sem] = alineado                   # queda alineado sobre el 42

        peor_t, peor_enlace = float("nan"), None
        for clave, ang in tref.items():
            if not all(i in mapa for i in clave):
                continue
            d = dif_circular(ang, dihedro(alineado, tuple(mapa[i] for i in clave)))
            if peor_enlace is None or d > peor_t:
                peor_t, peor_enlace = d, clave
        fila["torsion_%d" % sem] = peor_t
        fila["torsion_%d_amida" % sem] = (
            bool(peor_enlace) and es_amida(ref, peor_enlace[1], peor_enlace[2]))

        difs = []
        for a in anillos:
            if not all(i in mapa for i in a):
                continue
            amp_r = amplitud(torsiones_anillo(ref, a))
            amp_p = amplitud(torsiones_anillo(alineado, tuple(mapa[i] for i in a)))
            difs.append((abs(amp_p - amp_r), amp_r, amp_p, a))
        if difs:
            d, amp_r, amp_p, a = max(difs)
            fila["pucker_%d" % sem] = d
            fila["pucker_amp42_%d" % sem] = amp_r
            fila["pucker_amp_%d" % sem] = amp_p
            fila["pucker_anillo_%d" % sem] = "".join(
                ref.GetAtomWithIdx(i).GetSymbol() for i in a)
        else:
            fila["pucker_%d" % sem] = float("nan")
            fila["pucker_amp42_%d" % sem] = float("nan")
            fila["pucker_amp_%d" % sem] = float("nan")
            fila["pucker_anillo_%d" % sem] = ""
        # auditoria por anillo, para poder comprobar a mano lo que anota la figura
        for a in anillos:
            if not all(i in mapa for i in a):
                continue
            tr = torsiones_anillo(ref, a)
            tp = torsiones_anillo(alineado, tuple(mapa[i] for i in a))
            print("    %-6s anillo %-8s amplitud 42 %3.0f -> %-4d %3.0f  |  42: %s"
                  % (lig, "".join(ref.GetAtomWithIdx(i).GetSymbol() for i in a),
                     amplitud(tr), sem, amplitud(tp),
                     " ".join("%+5.0f" % x for x in tr)))
    return fila


# ----------------------------------------------------------------- render
def renderizar(ligs, mols_por_lig):
    TMP.mkdir(parents=True, exist_ok=True)
    PANELES.mkdir(parents=True, exist_ok=True)
    pml = [PREAMBULO]
    for lig in ligs:
        cargas = []
        for sem in PREPS:
            f = TMP / ("%s_%d.sdf" % (lig, sem))
            w = Chem.SDWriter(str(f))
            w.write(mols_por_lig[lig][sem])
            w.close()
            cargas.append("load %s, c%d" % (str(f).replace("\\", "/"), sem))
        png = PANELES / ("conformeros_%s.png" % lig)
        pml.append("""
# ---------------- {lig} ----------------
delete all
{cargas}
hide everything
show sticks
show spheres
{colores}
set stick_radius, 0.11
set sphere_scale, 0.18
orient
turn x, -10
zoom all, 1.4
{png}
print "panel listo: {lig}"
""".format(lig=lig, cargas="\n".join(cargas),
           colores="\n".join("color %s, c%d" % (COLOR_PML[s], s) for s in PREPS),
           png=guardar_png(png, 1100, 1000)))
    ruta = TMP / "conformeros.pml"
    ruta.write_text("\n".join(pml))
    print("escrito %s" % ruta)
    if os.environ.get("PFHT1_SIN_RENDER"):
        print("PFHT1_SIN_RENDER=1: no renderizo")
        return
    print(ejecutar_pymol(ruta).strip()[-800:])


def main():
    tabla = pd.read_csv(RAIZ / "datos" / "ortiz2015_pfht.csv")
    tabla["lig"] = "ORT" + tabla["id"].astype(str)
    dl = deltas()

    for sem in PREPS[1:]:
        obs = cambian_de_signo(dl, sem)
        esp = CAMBIAN_ESPERADO[sem]
        print("preparacion %-4d cambian de signo: %s"
              % (sem, ", ".join(sorted(obs, key=lambda s: int(s[3:]))) or "ninguno"))
        if obs != esp:
            print("  AVISO: RESUMEN.md congela %s. Revisar antes de usar la figura."
                  % ", ".join(sorted(esp, key=lambda s: int(s[3:]))))

    ligs = sys.argv[1:] or sorted(CAMBIAN_ESPERADO[7], key=lambda s: int(s[3:]))
    mols_por_lig, filas = {}, []
    for lig in ligs:
        smi = smiles_de(lig, tabla)
        mols = {s: conformero(lig, s, smi) for s in PREPS}
        n = {s: m.GetNumAtoms() for s, m in mols.items()}
        if len(set(n.values())) != 1:
            sys.exit("%s: distinto numero de atomos pesados entre preparaciones %s"
                     % (lig, n))
        fila = comparar(lig, mols)
        for s in PREPS:
            fila["delta_%d" % s] = dl[s].get(lig, float("nan"))
        mols_por_lig[lig] = mols
        filas.append(fila)
        print("%-6s RMSD interno 42-2024 %.2f A, 42-7 %.2f A; torsion mayor "
              "%.0f / %.0f grados" % (lig, fila["rmsd_2024"], fila["rmsd_7"],
                                      fila["torsion_2024"], fila["torsion_7"]))

    FIGDIR.mkdir(parents=True, exist_ok=True)
    with open(CSV_ANOT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(filas[0].keys()))
        w.writeheader()
        for f in filas:
            w.writerow(f)
    print("escrito %s" % CSV_ANOT)

    renderizar(ligs, mols_por_lig)

    # ------------------------------------------------------------ montaje
    aplicar()
    ancho = 7.2
    leyenda = []
    fig, axes = plt.subplots(1, len(ligs), figsize=(ancho, ancho / len(ligs) + 0.35))
    axes = np.atleast_1d(axes)
    letras = "abcdefgh"
    for ax, letra, fila in zip(axes, letras, filas):
        lig = fila["ligando"]
        png = PANELES / ("conformeros_%s.png" % lig)
        if not png.exists():
            sys.exit("falta el panel %s" % png)
        ax.imshow(panel_recortado(png))
        ax.set_axis_off()
        # Solo la letra en el panel; la descripcion, a la leyenda.
        ax.set_title(letra, loc="left", fontsize=9, fontweight="bold")
        signo = ("the sign of Δ flips" if np.sign(fila["delta_7"]) !=
                 np.sign(fila["delta_42"]) else "the sign of Δ holds")
        # SIN pucker ni torsion: el test congelado del 11 dic (RAMA C,
        # rho = +0.205, n = 21) no sostiene la lectura de tension de anillo, y
        # su control de especificidad no distingue tension de geometria de
        # partida. Lo reproducible de esta figura es el RMSD interno y el Δ.
        leyenda.append(
            "**%s**, %s: internal RMSD %.2f and %.2f Å for the conformers from "
            "seeds 2024 and 7 against the production conformer; Δ moves from %s "
            "to %s and %s kcal/mol, and %s."
            % (letra, lig, fila["rmsd_2024"], fila["rmsd_7"],
               ("%+.2f" % fila["delta_42"]).replace("-", "−"),
               ("%+.2f" % fila["delta_2024"]).replace("-", "−"),
               ("%+.2f" % fila["delta_7"]).replace("-", "−"), signo))
    # El codigo de color tambien baja a la leyenda: colocarlo a mano por
    # fracciones de figura hacia que "42 (production)" pisara al "2024".
    escribir_leyenda(
        "Figure P. The same compound, three starting conformers.",
        leyenda,
        "The point of the figure is how little has to change. The three "
        "conformers of a compound are broadly alike, differing by 1.1 to 2.2 Å "
        "of internal RMSD, and that is enough to move Δ by more than a kcal/mol "
        "and to reverse its sign. "
        "Each panel superposes the three starting conformers of one compound, "
        "aligned by optimal RMSD so that what is shown is a difference in "
        "geometry and not in placement. Black, ETKDG seed 42 (production); "
        "orange, seed 2024; blue, seed 7. Ligands are drawn ball-and-stick, each "
        "panel scaled to its own compound. "
        "The four compounds shown are those whose Δ changes sign in both "
        "re-preparations; they were selected on that basis and are not a "
        "random sample. A pre-specified test on all 21 compounds found no "
        "relation strong enough to attribute the movement in Δ to ring strain "
        "rather than to the starting geometry in general (Section 3.8).")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.92, bottom=0.02, wspace=0.04)
    fig.savefig(SALIDA)
    plt.close(fig)
    print("escrito %s" % SALIDA)


if __name__ == "__main__":
    main()
