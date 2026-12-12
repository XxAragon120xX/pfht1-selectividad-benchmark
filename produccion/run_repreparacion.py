#!/usr/bin/env python3
"""Varianza de PREPARACION: repara los 21 ligandos de Ortiz desde un confomero
independiente y redockea el par primario con los MISMOS parametros de produccion.

Motivo (seccion 3.8): al repreparar tres compuestos, los puntajes se movieron
hasta 1.2 kcal/mol y el signo de Delta cambio en dos de los tres, mientras que
las semillas dentro de una preparacion coinciden a 0.01-0.08. Esto mide cuantos
de los 18 estan afectados, en vez de dejarlo en tres casos.

Correr desde la raiz PfHT1_paper:

    python produccion\\run_repreparacion.py            <- semilla de confomero 2024
    python produccion\\run_repreparacion.py 7           <- otra semilla

Lo UNICO que cambia frente a produccion es la semilla de ETKDG. Todo lo demas
es identico: MMFF con UFF de respaldo, obabel gasteiger sin -p 7.4, Vina,
exhaustividad 16, 9 modos, semillas de docking 1/2/3. 126 corridas.
Reanudable. Al terminar escribe produccion/puntajes_reprep<semilla>.csv, que
come scripts/analisis_primario.py, y un resumen por compuesto.
"""
import csv, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")

SEMILLA_CONF = int(sys.argv[1]) if len(sys.argv) > 1 else 2024
AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
VINA = os.path.join(RAIZ, "docking_local", "vina.exe")
if not os.path.exists(VINA):
    VINA = os.path.join(RAIZ, "docking_local", "vina")
RECDIR = os.path.join(RAIZ, "docking_local", "receptors")
BASE = os.path.join(AQUI, "reprep%d" % SEMILLA_CONF)
LIGDIR, SALDIR = os.path.join(BASE, "ligandos"), os.path.join(BASE, "salidas")
RECEPTORES, SEMILLAS = ["6M2L", "6THA"], [1, 2, 3]

if not os.path.exists(VINA):
    sys.exit("no encuentro vina en docking_local/")
for d in (LIGDIR, SALDIR):
    os.makedirs(d, exist_ok=True)

filas = list(csv.DictReader(open(os.path.join(RAIZ, "datos", "ortiz2015_pfht.csv"))))
print("=" * 72)
print("REPREPARACION CON SEMILLA DE CONFOMERO %d  (produccion uso 42)" % SEMILLA_CONF)
print("=" * 72)
ligandos = []
for r in filas:
    nombre = "ORT" + r["id"]
    pdbqt = os.path.join(LIGDIR, nombre + ".pdbqt")
    ligandos.append(nombre)
    if os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0:
        continue
    m = Chem.AddHs(Chem.MolFromSmiles(r["smiles"]))
    p = AllChem.ETKDGv3(); p.randomSeed = SEMILLA_CONF
    if AllChem.EmbedMolecule(m, p) == -1:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(m, p) == -1:
            sys.exit("no pude generar confomero para " + nombre)
    try:
        if AllChem.MMFFOptimizeMolecule(m, maxIters=5000) == -1:
            raise RuntimeError
    except Exception:
        AllChem.UFFOptimizeMolecule(m, maxIters=5000)
    m.SetProp("_Name", nombre)
    sdf = os.path.join(LIGDIR, nombre + ".sdf")
    with Chem.SDWriter(sdf) as w:
        w.write(m)
    subprocess.run(["obabel", sdf, "-O", pdbqt, "--partialcharge", "gasteiger"],
                   capture_output=True, text=True)
    if not (os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0):
        sys.exit("obabel fallo para " + nombre)
print("%d ligandos preparados en %s" % (len(ligandos), LIGDIR))

def caja(rec):
    return dict(x.strip().split("=") for x in
                open(os.path.join(RECDIR, rec + "_box.txt")) if "=" in x)
CAJAS = {r: caja(r) for r in RECEPTORES}

def trabajo(t):
    rec, lig, s = t
    d = os.path.join(SALDIR, rec); os.makedirs(d, exist_ok=True)
    out = os.path.join(d, "%s_s%d.pdbqt" % (lig, s))
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return t, "salta"
    b = CAJAS[rec]
    cmd = [VINA, "--receptor", os.path.join(RECDIR, rec + ".pdbqt"),
           "--ligand", os.path.join(LIGDIR, lig + ".pdbqt"),
           "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"],
           "--center_z", b["CENTER_Z"], "--size_x", b["SIZE_X"],
           "--size_y", b["SIZE_Y"], "--size_z", b["SIZE_Z"],
           "--cpu", "1", "--exhaustiveness", "16", "--num_modes", "9",
           "--seed", str(s), "--out", out]
    try:
        with open(os.path.join(d, "%s_s%d.log" % (lig, s)), "w") as lg:
            r = subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT, timeout=14400)
        if r.returncode != 0:
            if os.path.exists(out): os.remove(out)
            return t, "ERROR(%d)" % r.returncode
        return t, "ok"
    except subprocess.TimeoutExpired:
        if os.path.exists(out): os.remove(out)
        return t, "TIMEOUT"

tareas = [(r, l, s) for r in RECEPTORES for l in ligandos for s in SEMILLAS]
nproc = max(1, (os.cpu_count() or 4) - 1)
print("\n%d corridas, %d en paralelo" % (len(tareas), nproc))
t0, hechas, fallos = time.time(), 0, []
with ThreadPoolExecutor(max_workers=nproc) as ex:
    for f in as_completed({ex.submit(trabajo, t): t for t in tareas}):
        t, st = f.result(); hechas += 1
        if st not in ("ok", "salta"): fallos.append((t, st))
        if hechas % 6 == 0 or hechas == len(tareas):
            tr = time.time() - t0
            print("  %d/%d  %.1f min  ETA %.0f min" % (
                hechas, len(tareas), tr / 60, tr / hechas * (len(tareas) - hechas) / 60),
                flush=True)
if fallos:
    print("\nFALLOS:", fallos)

filas_csv = []
for rec in RECEPTORES:
    for lig in ligandos:
        for s in SEMILLAS:
            f = os.path.join(SALDIR, rec, "%s_s%d.pdbqt" % (lig, s))
            if not os.path.exists(f): continue
            for l in open(f):
                if l.startswith("REMARK VINA RESULT"):
                    filas_csv.append("vina,%s,%s,%d,%s" % (rec, lig, s, l.split()[3]))
                    break
csv_out = os.path.join(AQUI, "puntajes_reprep%d.csv" % SEMILLA_CONF)
with open(csv_out, "w") as fh:
    fh.write("funcion,receptor,ligando,semilla,score\n")
    fh.write("\n".join(filas_csv) + "\n")
print("\n%d filas -> %s  (esperadas %d)" % (len(filas_csv), csv_out, len(tareas)))
print("\nAhora:")
print("  python scripts\\analisis_primario.py produccion\\puntajes_reprep%d.csv" % SEMILLA_CONF)
print("  python scripts\\analisis_reprep.py %d" % SEMILLA_CONF)
