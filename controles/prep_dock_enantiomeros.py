#!/usr/bin/env python3
"""Sensibilidad a la estereoquimica no declarada.

ChemDiv deposita F052-1406, F052-1303 y F052-1336 con el carbono con metilo de
la 2-metilpiperidina DEFINIDO (ver datos/verificacion_catalogo_pubchem.md).
Nuestras estructuras lo dejan sin especificar, asi que el enantiomero que se
dockeo es arbitrario. Esto acota cuanto importa: dockea los DOS enantiomeros de
los tres y deja los puntajes para que
scripts/analisis_enantiomeros.py recorra las 8 combinaciones posibles.

Correr desde la raiz PfHT1_paper:

    python controles\\prep_dock_enantiomeros.py

36 corridas: 3 compuestos x 2 enantiomeros x 2 receptores (6M2L, 6THA) x
3 semillas. Vina, exhaustividad 16, 9 modos: los MISMOS parametros de
produccion, para que los puntajes sean comparables con puntajes_largo.csv.

Preparacion identica a ortiz_prep/prep_ortiz.py: RDKit ETKDGv3 (seed 42),
MMFF con UFF de respaldo, obabel con cargas gasteiger, SIN -p 7.4.
Reanudable: salta lo que ya exista.
"""
import csv
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdCIPLabeler
from rdkit.Chem.EnumerateStereoisomers import (EnumerateStereoisomers,
                                               StereoEnumerationOptions)

RDLogger.DisableLog("rdApp.*")

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
VINA = os.path.join(RAIZ, "docking_local", "vina.exe")
if not os.path.exists(VINA):
    VINA = os.path.join(RAIZ, "docking_local", "vina")
RECDIR = os.path.join(RAIZ, "docking_local", "receptors")
BASE = os.path.join(AQUI, "enantiomeros")
LIGDIR = os.path.join(BASE, "ligandos")
SALDIR = os.path.join(BASE, "salidas")
RECEPTORES = ["6M2L", "6THA"]
SEMILLAS = [1, 2, 3]
# ids de datos/ortiz2015_pfht.csv con estereocentro no declarado
OBJETIVO = {"10": "F052-1406", "11": "F052-1336", "12": "F052-1303"}

if not os.path.exists(VINA):
    sys.exit("no encuentro vina en docking_local/")
for d in (LIGDIR, SALDIR):
    os.makedirs(d, exist_ok=True)


# ----------------------------------------------------------- preparacion
def prep(nombre, mol):
    """Mismo protocolo que ortiz_prep/prep_ortiz.py."""
    pdbqt = os.path.join(LIGDIR, nombre + ".pdbqt")
    if os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0:
        return pdbqt, "ya estaba"
    m = Chem.AddHs(Chem.Mol(mol))
    p = AllChem.ETKDGv3()
    p.randomSeed = 42
    if AllChem.EmbedMolecule(m, p) == -1:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(m, p) == -1:
            sys.exit("no pude generar confomero para " + nombre)
    try:
        if AllChem.MMFFOptimizeMolecule(m, maxIters=5000) == -1:
            raise RuntimeError
        ff = "MMFF"
    except Exception:
        AllChem.UFFOptimizeMolecule(m, maxIters=5000)
        ff = "UFF"
    m.SetProp("_Name", nombre)
    sdf = os.path.join(LIGDIR, nombre + ".sdf")
    with Chem.SDWriter(sdf) as w:
        w.write(m)
    subprocess.run(["obabel", sdf, "-O", pdbqt, "--partialcharge", "gasteiger"],
                   capture_output=True, text=True)
    if not (os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0):
        sys.exit("obabel fallo para " + nombre)
    return pdbqt, ff


filas = {r["id"]: r for r in csv.DictReader(
    open(os.path.join(RAIZ, "datos", "ortiz2015_pfht.csv")))}
ligandos = []
print("=" * 72)
print("ENANTIOMEROS DE LOS TRES COMPUESTOS CON ESTEREOCENTRO SIN DECLARAR")
print("=" * 72)
for lid, codigo in OBJETIVO.items():
    base = Chem.MolFromSmiles(filas[lid]["smiles"])
    opts = StereoEnumerationOptions(onlyUnassigned=True, unique=True)
    isomeros = list(EnumerateStereoisomers(base, options=opts))
    if len(isomeros) != 2:
        sys.exit("ORT%s dio %d estereoisomeros, esperaba 2" % (lid, len(isomeros)))
    for iso in isomeros:
        Chem.AssignStereochemistry(iso, cleanIt=True, force=True)
        # rdCIPLabeler da las etiquetas CIP correctas; las de
        # FindMolChiralCenters por omision son las viejas de RDKit
        rdCIPLabeler.AssignCIPLabels(iso)
        etiquetas = [a.GetPropsAsDict().get("_CIPCode") for a in iso.GetAtoms()
                     if a.HasProp("_CIPCode")]
        if len(etiquetas) != 1:
            sys.exit("ORT%s: esperaba un centro CIP, hay %d" % (lid, len(etiquetas)))
        cip = etiquetas[0]
        nombre = "ORT%s_%s" % (lid, cip)
        ruta, ff = prep(nombre, iso)
        ligandos.append(nombre)
        print("  %-10s %-12s CIP %s  %-9s %s" % (
            nombre, codigo, cip, ff, Chem.MolToSmiles(iso)))

# ----------------------------------------------------------- docking
def caja(rec):
    p = os.path.join(RECDIR, rec + "_box.txt")
    return dict(x.strip().split("=") for x in open(p) if "=" in x)


CAJAS = {r: caja(r) for r in RECEPTORES}


def trabajo(t):
    rec, lig, s = t
    d = os.path.join(SALDIR, rec)
    os.makedirs(d, exist_ok=True)
    out = os.path.join(d, "%s_s%d.pdbqt" % (lig, s))
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return t, "salta"
    b = CAJAS[rec]
    cmd = [VINA, "--receptor", os.path.join(RECDIR, rec + ".pdbqt"),
           "--ligand", os.path.join(LIGDIR, lig + ".pdbqt"),
           "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"],
           "--center_z", b["CENTER_Z"],
           "--size_x", b["SIZE_X"], "--size_y", b["SIZE_Y"], "--size_z", b["SIZE_Z"],
           "--cpu", "1", "--exhaustiveness", "16", "--num_modes", "9",
           "--seed", str(s), "--out", out]
    try:
        with open(os.path.join(d, "%s_s%d.log" % (lig, s)), "w") as lg:
            r = subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT, timeout=14400)
        if r.returncode != 0:
            if os.path.exists(out):
                os.remove(out)
            return t, "ERROR(%d)" % r.returncode
        return t, "ok"
    except subprocess.TimeoutExpired:
        if os.path.exists(out):
            os.remove(out)
        return t, "TIMEOUT"


tareas = [(r, l, s) for r in RECEPTORES for l in ligandos for s in SEMILLAS]
nproc = max(1, (os.cpu_count() or 4) - 1)
print("\n%d corridas, %d en paralelo" % (len(tareas), nproc))
t0, hechas, fallos = time.time(), 0, []
with ThreadPoolExecutor(max_workers=nproc) as ex:
    for f in as_completed({ex.submit(trabajo, t): t for t in tareas}):
        t, st = f.result()
        hechas += 1
        if st not in ("ok", "salta"):
            fallos.append((t, st))
        if hechas % 6 == 0 or hechas == len(tareas):
            print("  %d/%d  %.1f min" % (hechas, len(tareas), (time.time() - t0) / 60))
if fallos:
    print("\nFALLOS:", fallos)

filas_csv = []
for rec in RECEPTORES:
    for lig in ligandos:
        for s in SEMILLAS:
            f = os.path.join(SALDIR, rec, "%s_s%d.pdbqt" % (lig, s))
            if not os.path.exists(f):
                continue
            for l in open(f):
                if l.startswith("REMARK VINA RESULT"):
                    filas_csv.append("vina,%s,%s,%d,%s" % (rec, lig, s, l.split()[3]))
                    break
csv_out = os.path.join(AQUI, "puntajes_enantiomeros.csv")
with open(csv_out, "w") as fh:
    fh.write("funcion,receptor,ligando,semilla,score\n")
    fh.write("\n".join(filas_csv) + "\n")
print("\n%d filas -> %s  (esperadas %d)" % (len(filas_csv), csv_out, len(tareas)))
print("Ahora: python scripts\\analisis_enantiomeros.py")
