#!/usr/bin/env python3
"""Acoplamiento MULTICONFOMERO del par primario: el remedio al problema que el
paper senala (secciones 3.8 y 3.9).

21 ligandos de Ortiz x 10 confomeros ETKDGv3 (semilla unica 2026) x 2 receptores
(6M2L, 6THA) x 1 semilla de docking = 420 corridas. Vina, exhaustividad 16,
9 modos, receptores de docking_local/receptors/. Todo lo demas identico a
produccion.

CRITERIO DE LECTURA CONGELADO: controles/criterio_multiconformero.md.
NO LANZAR sin haberlo commiteado Y EMPUJADO antes.

Correr desde la raiz PfHT1_paper, en el Python de Windows (necesita rdkit):

    python produccion\\run_multiconformero.py

Reanudable. Al terminar escribe produccion/puntajes_multiconf.csv y encadena
scripts/analisis_multiconformero.py en el mismo trabajo.
"""
import csv, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
RDLogger.DisableLog("rdApp.*")

SEMILLA_CONF = 2026
N_CONF = 10
SEMILLA_DOCK = 1
AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
VINA = os.path.join(RAIZ, "docking_local", "vina.exe")
if not os.path.exists(VINA):
    VINA = os.path.join(RAIZ, "docking_local", "vina")
RECDIR = os.path.join(RAIZ, "docking_local", "receptors")
BASE = os.path.join(AQUI, "multiconf%d" % SEMILLA_CONF)
LIGDIR, SALDIR = os.path.join(BASE, "ligandos"), os.path.join(BASE, "salidas")
RECEPTORES = ["6M2L", "6THA"]

if not os.path.exists(VINA):
    sys.exit("no encuentro vina en docking_local/")
if not os.path.isdir(RECDIR):
    sys.exit("no encuentro docking_local/receptors/ (trampa 26: nunca ortiz_prep)")
for d in (LIGDIR, SALDIR):
    os.makedirs(d, exist_ok=True)

filas = list(csv.DictReader(open(os.path.join(RAIZ, "datos", "ortiz2015_pfht.csv"))))
print("=" * 72)
print("MULTICONFOMERO: %d confomeros por ligando, semilla %d, docking s=%d"
      % (N_CONF, SEMILLA_CONF, SEMILLA_DOCK))
print("criterio congelado: controles/criterio_multiconformero.md")
print("=" * 72)

# ---------------------------------------------------- preparacion
tareas = []
rmsd_min_global = None
for r in filas:
    nombre = "ORT" + r["id"]
    faltan = [c for c in range(N_CONF)
              if not (os.path.exists(os.path.join(LIGDIR, "%s_c%d.pdbqt" % (nombre, c)))
                      and os.path.getsize(os.path.join(LIGDIR, "%s_c%d.pdbqt" % (nombre, c))) > 0)]
    if faltan:
        m = Chem.AddHs(Chem.MolFromSmiles(r["smiles"]))
        p = AllChem.ETKDGv3()
        p.randomSeed = SEMILLA_CONF
        p.pruneRmsThresh = -1.0          # no podar: la guardia de RMSD lo comprueba
        ids = list(AllChem.EmbedMultipleConfs(m, numConfs=N_CONF, params=p))
        if len(ids) < N_CONF:
            p.useRandomCoords = True
            ids = list(AllChem.EmbedMultipleConfs(m, numConfs=N_CONF, params=p))
        if len(ids) != N_CONF:
            sys.exit("solo %d/%d confomeros para %s" % (len(ids), N_CONF, nombre))
        for cid in ids:
            try:
                if AllChem.MMFFOptimizeMolecule(m, confId=cid, maxIters=5000) == -1:
                    raise RuntimeError
            except Exception:
                AllChem.UFFOptimizeMolecule(m, confId=cid, maxIters=5000)
        # GUARDIA: los confomeros tienen que ser distintos (criterio, seccion 6)
        mm = Chem.Mol(m)
        peor = min(rdMolAlign.GetBestRMS(mm, mm, prbId=a, refId=b)
                   for i, a in enumerate(ids) for b in ids[i + 1:])
        if peor <= 0.1:
            sys.exit("CONFOMEROS DUPLICADOS en %s: RMSD minimo %.3f A. "
                     "El experimento no vale. Abortado." % (nombre, peor))
        rmsd_min_global = peor if rmsd_min_global is None else min(rmsd_min_global, peor)
        for cid in ids:
            base = os.path.join(LIGDIR, "%s_c%d" % (nombre, cid))
            m.SetProp("_Name", "%s_c%d" % (nombre, cid))
            with Chem.SDWriter(base + ".sdf") as w:
                w.write(m, confId=cid)
            subprocess.run(["obabel", base + ".sdf", "-O", base + ".pdbqt",
                            "--partialcharge", "gasteiger"],
                           capture_output=True, text=True)
            if not (os.path.exists(base + ".pdbqt") and os.path.getsize(base + ".pdbqt") > 0):
                sys.exit("obabel fallo para %s_c%d" % (nombre, cid))
    for c in range(N_CONF):
        for rec in RECEPTORES:
            tareas.append((rec, nombre, c))

print("%d ligandos x %d confomeros preparados en %s" % (len(filas), N_CONF, LIGDIR))
if rmsd_min_global is not None:
    print("guardia de confomeros distintos: RMSD minimo entre pares %.3f A (> 0.1 exigido)"
          % rmsd_min_global)

# ---------------------------------------------------- docking
def caja(rec):
    return dict(x.strip().split("=") for x in
                open(os.path.join(RECDIR, rec + "_box.txt")) if "=" in x)
CAJAS = {r: caja(r) for r in RECEPTORES}

def trabajo(t):
    rec, lig, c = t
    d = os.path.join(SALDIR, rec); os.makedirs(d, exist_ok=True)
    out = os.path.join(d, "%s_c%d.pdbqt" % (lig, c))
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return t, "salta"
    b = CAJAS[rec]
    cmd = [VINA, "--receptor", os.path.join(RECDIR, rec + ".pdbqt"),
           "--ligand", os.path.join(LIGDIR, "%s_c%d.pdbqt" % (lig, c)),
           "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"],
           "--center_z", b["CENTER_Z"], "--size_x", b["SIZE_X"],
           "--size_y", b["SIZE_Y"], "--size_z", b["SIZE_Z"],
           "--cpu", "1", "--exhaustiveness", "16", "--num_modes", "9",
           "--seed", str(SEMILLA_DOCK), "--out", out]
    try:
        with open(os.path.join(d, "%s_c%d.log" % (lig, c)), "w") as lg:
            rr = subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT, timeout=14400)
        if rr.returncode != 0:
            if os.path.exists(out): os.remove(out)
            return t, "ERROR(%d)" % rr.returncode
        return t, "ok"
    except subprocess.TimeoutExpired:
        if os.path.exists(out): os.remove(out)
        return t, "TIMEOUT"

nproc = max(1, (os.cpu_count() or 4) - 1)
print("\n%d corridas, %d en paralelo" % (len(tareas), nproc))
t0, hechas, fallos = time.time(), 0, []
with ThreadPoolExecutor(max_workers=nproc) as ex:
    for f in as_completed({ex.submit(trabajo, t): t for t in tareas}):
        t, st = f.result(); hechas += 1
        if st not in ("ok", "salta"): fallos.append((t, st))
        if hechas % 20 == 0 or hechas == len(tareas):
            tr = time.time() - t0
            print("  %d/%d  %.1f min  ETA %.0f min" % (
                hechas, len(tareas), tr / 60,
                tr / hechas * (len(tareas) - hechas) / 60), flush=True)
if fallos:
    print("\nFALLOS:", fallos)

# ---------------------------------------------------- CSV
filas_csv = []
for rec in RECEPTORES:
    for r in filas:
        lig = "ORT" + r["id"]
        for c in range(N_CONF):
            f = os.path.join(SALDIR, rec, "%s_c%d.pdbqt" % (lig, c))
            if not os.path.exists(f): continue
            for l in open(f):
                if l.startswith("REMARK VINA RESULT"):
                    filas_csv.append("vina,%s,%s,%d,%d,%s"
                                     % (rec, lig, c, SEMILLA_DOCK, l.split()[3]))
                    break
csv_out = os.path.join(AQUI, "puntajes_multiconf.csv")
with open(csv_out, "w") as fh:
    fh.write("funcion,receptor,ligando,confomero,semilla,score\n")
    fh.write("\n".join(filas_csv) + "\n")
print("\n%d filas -> %s  (esperadas %d)" % (len(filas_csv), csv_out, len(tareas)))
if len(filas_csv) != len(tareas):
    sys.exit("GUARDIA: faltan corridas. No se analiza un conjunto incompleto (trampa 12).")

# ---------------------------------------------------- analisis encadenado
print("\n" + "#" * 72)
print("# analisis encadenado, aplicando el criterio congelado")
print("#" * 72, flush=True)
subprocess.run([sys.executable, os.path.join("scripts", "analisis_multiconformero.py")],
               cwd=RAIZ)
