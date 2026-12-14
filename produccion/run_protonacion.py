#!/usr/bin/env python3
"""Control de protonacion a pH 7.4. Criterio congelado en
controles/criterio_protonacion.md, que se commitea Y SE EMPUJA antes de correr esto.

    python produccion\\run_protonacion.py

UN solo compuesto cambia de estado de protonacion a pH 7.4 en el conjunto de
Ortiz: ORT9 (TCMDC-125281), la N-etilpiperazina. Los otros 20 no tienen grupo
ionizable en ese rango. Ver la seccion 2 del criterio para la regla y para los
falsos positivos descartados.

6 corridas: ORT9 x {6M2L, 6THA} x 3 semillas de docking. Todo identico a
produccion salvo el estado de protonacion: ETKDG semilla 42, MMFF94 con UFF de
respaldo, misma caja, Vina exhaustividad 16, 9 modos, semillas 1/2/3.

Al terminar escribe produccion/puntajes_protonacion.csv (el conjunto completo
con SOLO ORT9 sustituido) y encadena scripts/analisis_primario.py sobre el.
Reanudable.
"""
import csv, os, shutil, subprocess, sys, time

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors
RDLogger.DisableLog("rdApp.*")

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
VINA = os.path.join(RAIZ, "docking_local", "vina.exe")
if not os.path.exists(VINA):
    VINA = os.path.join(RAIZ, "docking_local", "vina")
RECDIR = os.path.join(RAIZ, "docking_local", "receptors")
BASE = os.path.join(AQUI, "protonacion")
LIGDIR, SALDIR = os.path.join(BASE, "ligandos"), os.path.join(BASE, "salidas")
RECEPTORES, SEMILLAS = ["6M2L", "6THA"], [1, 2, 3]

LIG = "ORT9"
SEMILLA_CONF = 42          # la de produccion. Aqui NO se cambia.
HAC_ESPERADO = 31          # atomos pesados de ORT9; protonar no los mueve
LOG = os.path.join(AQUI, "log_protonacion.txt")

if not os.path.exists(VINA):
    sys.exit("no encuentro vina en docking_local/")
if shutil.which("obabel") is None:
    sys.exit("no encuentro obabel en el PATH")
for d in (LIGDIR, SALDIR):
    os.makedirs(d, exist_ok=True)

lg = open(LOG, "w", encoding="utf-8", buffering=1)
def di(s=""):
    print(s, flush=True); lg.write(s + "\n")

di("=" * 74)
di("CONTROL DE PROTONACION A pH 7.4  -  un compuesto, 6 corridas")
di("criterio: controles/criterio_protonacion.md")
di("inicio: " + time.strftime("%Y-%m-%d %H:%M:%S"))
di("=" * 74)

filas = list(csv.DictReader(open(os.path.join(RAIZ, "datos", "ortiz2015_pfht.csv"))))
fila = next(r for r in filas if "ORT" + r["id"] == LIG)
smi = fila["smiles"]
di("\nORT9 = %s" % fila["code"])
di("SMILES de entrada: %s" % smi)
di("SI = %s   HAC declarado = %s" % (fila["SI_GLUT1_over_PfHT"], fila["hac"]))
assert int(fila["hac"]) == HAC_ESPERADO, "HAC de ORT9 no es el esperado"

# ---------------------------------------------------------------- preparacion
pdbqt = os.path.join(LIGDIR, LIG + "_pH74.pdbqt")
if not (os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    p = AllChem.ETKDGv3(); p.randomSeed = SEMILLA_CONF
    if AllChem.EmbedMolecule(m, p) == -1:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(m, p) == -1:
            sys.exit("no pude generar confomero para " + LIG)
    try:
        if AllChem.MMFFOptimizeMolecule(m, maxIters=5000) == -1:
            raise RuntimeError
    except Exception:
        AllChem.UFFOptimizeMolecule(m, maxIters=5000)
    m.SetProp("_Name", LIG)
    sdf = os.path.join(LIGDIR, LIG + ".sdf")
    with Chem.SDWriter(sdf) as w:
        w.write(m)
    # PRIMARIO del criterio: obabel -p 7.4, la herramienta que ya esta en la tuberia
    r = subprocess.run(["obabel", sdf, "-O", pdbqt, "-p", "7.4",
                        "--partialcharge", "gasteiger"],
                       capture_output=True, text=True)
    if not (os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0):
        sys.exit("obabel fallo:\n" + r.stderr)
di("\npreparado: %s" % pdbqt)

# --- guardias: protonar anade H, no atomos pesados; y hay que ver la carga ---
pesados = sum(1 for l in open(pdbqt)
              if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() not in ("H", "HD"))
di("atomos pesados en el pdbqt: %d  (esperados %d)" % (pesados, HAC_ESPERADO))
assert pesados == HAC_ESPERADO, (
    "la protonacion cambio el conteo de atomos pesados: %d vs %d" % (pesados, HAC_ESPERADO))

carga = sum(float(l[70:76]) for l in open(pdbqt) if l.startswith(("ATOM", "HETATM")))
di("carga total gasteiger del pdbqt: %+.2f" % carga)
nH = sum(1 for l in open(pdbqt)
         if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() in ("H", "HD"))
di("hidrogenos polares escritos: %d" % nH)

# --- comprobacion de SITIO del criterio: el monocation escrito a mano --------
mono = "CC[NH+]1CCN(Cc2ccc(NC(=O)c3cc4ccc5cccnc5c4[nH]3)cc2)CC1"
mm = Chem.MolFromSmiles(mono)
di("\ncomprobacion de sitio (criterio 3): monocation de referencia")
di("  SMILES: %s" % mono)
di("  carga formal del monocation de referencia: %+d" % Chem.GetFormalCharge(mm))
di("  NOTA: si obabel protono otro nitrogeno, o los dos, SE DECLARA y se reporta")
di("        el de obabel, que es el que un lector reproduciria (criterio 3).")

# ---------------------------------------------------------------- docking ----
def caja(rec):
    return dict(x.strip().split("=") for x in
                open(os.path.join(RECDIR, rec + "_box.txt")) if "=" in x)
CAJAS = {r: caja(r) for r in RECEPTORES}

tareas = [(r, s) for r in RECEPTORES for s in SEMILLAS]
di("\n%d corridas" % len(tareas))
t0 = time.time()
for rec, s in tareas:
    d = os.path.join(SALDIR, rec); os.makedirs(d, exist_ok=True)
    out = os.path.join(d, "%s_s%d.pdbqt" % (LIG, s))
    if os.path.exists(out) and os.path.getsize(out) > 0:
        di("  %s semilla %d: ya estaba" % (rec, s)); continue
    b = CAJAS[rec]
    cmd = [VINA, "--receptor", os.path.join(RECDIR, rec + ".pdbqt"),
           "--ligand", pdbqt,
           "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"],
           "--center_z", b["CENTER_Z"], "--size_x", b["SIZE_X"],
           "--size_y", b["SIZE_Y"], "--size_z", b["SIZE_Z"],
           "--cpu", "1", "--exhaustiveness", "16", "--num_modes", "9",
           "--seed", str(s), "--out", out]
    with open(os.path.join(d, "%s_s%d.log" % (LIG, s)), "w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, timeout=14400)
    if r.returncode != 0:
        if os.path.exists(out): os.remove(out)
        sys.exit("vina fallo en %s semilla %d" % (rec, s))
    di("  %s semilla %d: ok" % (rec, s))
di("[docking: %.1f min]" % ((time.time() - t0) / 60))

# ---------------------------------------------------------------- lectura ----
prot = {}
for rec in RECEPTORES:
    for s in SEMILLAS:
        f = os.path.join(SALDIR, rec, "%s_s%d.pdbqt" % (LIG, s))
        for l in open(f):
            if l.startswith("REMARK VINA RESULT"):
                prot[(rec, s)] = float(l.split()[3]); break
assert len(prot) == 6, "faltan puntajes protonados"

# conjunto completo con SOLO ORT9 sustituido -------------------------------
FUENTE = os.path.join(AQUI, "puntajes_largo.csv")
orig = list(csv.DictReader(open(FUENTE)))
salida, sustituidas, tocados = [], 0, set()
for r in orig:
    if (r["ligando"] == LIG and r["funcion"] == "vina"
            and r["receptor"] in RECEPTORES and int(r["semilla"]) in SEMILLAS):
        r = dict(r); r["score"] = "%.3f" % prot[(r["receptor"], int(r["semilla"]))]
        sustituidas += 1; tocados.add(r["ligando"])
    salida.append(r)
di("\nfilas sustituidas: %d  (esperadas 6)" % sustituidas)
di("ligandos tocados: %s" % ", ".join(sorted(tocados)))
assert sustituidas == 6, "no se sustituyeron exactamente las 6 filas"
assert tocados == {LIG}, "se toco mas de un ligando: " + ", ".join(sorted(tocados))

CSV = os.path.join(AQUI, "puntajes_protonacion.csv")
with open(CSV, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=orig[0].keys()); w.writeheader(); w.writerows(salida)
di("escrito: %s  (%d filas)" % (CSV, len(salida)))

# ---------------------------------------------------------------- Delta ------
def media(rec, fuente):
    v = [float(r["score"]) for r in fuente
         if r["ligando"] == LIG and r["funcion"] == "vina" and r["receptor"] == rec]
    return sum(v) / len(v)
d_prod = media("6M2L", orig) - media("6THA", orig)
d_prot = media("6M2L", salida) - media("6THA", salida)
disp = max(abs(prot[(r, a)] - prot[(r, b)])
           for r in RECEPTORES for a in SEMILLAS for b in SEMILLAS)
di("\n" + "-" * 74)
di("Delta de ORT9  produccion  = %+.3f kcal/mol" % d_prod)
di("Delta de ORT9  pH 7.4      = %+.3f kcal/mol" % d_prot)
di("desplazamiento             = %+.3f kcal/mol" % (d_prot - d_prod))
di("dispersion entre semillas del protonado (max) = %.3f" % disp)
di("cambio de signo de Delta: %s" % ("SI -> RAMA D" if (d_prod < 0) != (d_prot < 0) else "no"))
di("-" * 74)

di("\nAhora el desenlace primario sobre el conjunto sustituido:")
lg.flush()
pr = subprocess.run([sys.executable, os.path.join("scripts", "analisis_primario.py"), CSV],
                    cwd=RAIZ, capture_output=True, text=True)
di(pr.stdout + pr.stderr)
di("Compare contra produccion: rho -0.031, p 0.903, signo 8/18.")
di("Aplique las ramas de controles/criterio_protonacion.md seccion 4.")
di("\nlog: " + LOG)
lg.close()
