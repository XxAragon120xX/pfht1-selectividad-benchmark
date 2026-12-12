#!/usr/bin/env python3
"""Cierra el hueco del 2s de Huang: lo prepara, lo dockea y encadena el analisis
de sensibilidad en el mismo trabajo.

Correr desde la raiz PfHT1_paper, en el Python de Windows (necesita rdkit y obabel):

    python produccion\\run_2s_huang.py

Contexto. `docking_local/ligand_list.txt` tenia 64 lineas y solo 63 archivos .pdbqt:
Windows no distingue `2s` (glucoconjugado de Huang, 37 atomos pesados) de `2S`
(compuesto propio, 26), asi que los dos compartieron `2S.pdbqt` y el 2s de Huang
nunca se dockeo. Ver CORRECCION_HUANG.md.

Que hace, en un solo trabajo:
  1. Prepara el 2s con el protocolo identico a prep_ext.py: ETKDGv3 semilla 42,
     MMFF (UFF de reserva), obabel gasteiger, SIN -p 7.4. Lo escribe como
     `H_2s.pdbqt` (prefijo de conjunto) para que la colision no pueda repetirse.
  2. ASERCION antes de dockear: el .pdbqt tiene que tener 37 atomos pesados, los
     del SMILES. Si no, se detiene.
  3. 30 corridas: 5 receptores x 2 funciones x 3 semillas, exhaustividad 16,
     num_modes 9, las mismas cajas y el mismo binario de produccion. Reanudable.
  4. Recoge los puntajes en `produccion/puntajes_2s_huang.csv`, etiquetados con el
     id del conjunto (`2s`), no con el nombre de archivo.
  5. Analisis de SENSIBILIDAD: recalcula las Tablas 8, 9, 10 y 11 con n = 56/51
     (primario, sin el 2s) y con n = 57/52 (con el 2s) y las imprime al lado.
     Para la tendencia de resolucion da el p asintotico y el p EXACTO por
     permutaciones, que con n = 5 receptores es el que vale.

NO toca `puntajes_largo.csv`, ni `ligand_list.txt`, ni ningun dato de produccion.
El analisis primario del paper sigue siendo n = 56/51; esto produce la frase de
sensibilidad y nada mas.

Log: produccion/log_2s_huang.txt
"""
import csv
import itertools
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

# ---------------------------------------------------------------- rutas
AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
if not os.path.isdir(os.path.join(RAIZ, "docking_local")):
    sys.exit("No encuentro docking_local/. Corre esto desde la raiz PfHT1_paper.")

VINA = os.path.join(RAIZ, "docking_local", "vina.exe")
if not os.path.exists(VINA):
    VINA = os.path.join(RAIZ, "docking_local", "vina")
RECDIR = os.path.join(RAIZ, "docking_local", "receptors")
LIGDIR = os.path.join(RAIZ, "docking_local", "ligands_ext")
SALIDAS = os.path.join(AQUI, "salidas_2s")
CSV_OUT = os.path.join(AQUI, "puntajes_2s_huang.csv")
LOG = os.path.join(AQUI, "log_2s_huang.txt")

ID = "2s"                 # id del conjunto, el que va al CSV y al analisis
ARCHIVO = "H_2s"          # nombre de archivo, con prefijo de conjunto
HAC_ESPERADO = 37
RECEPTORES = ["6M2L", "6M20", "6THA", "7CRZ", "4ZW9"]
FUNCIONES = ["vina", "vinardo"]
SEMILLAS = [1, 2, 3]
RESOLUCION = {"6M2L": 3.70, "6M20": 2.60, "6THA": 2.40, "7CRZ": 2.30, "4ZW9": 1.50}
N_BOOT, SEMILLA_BOOT = 10000, 1

_log = open(LOG, "w", encoding="utf-8")


def di(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    _log.write(s + "\n")
    _log.flush()


def titulo(t):
    di("\n" + "#" * 78)
    di("# " + t)
    di("#" * 78)


def contar_pesados(path):
    n = 0
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")):
            el = (l[76:78].strip() or l[12:16].strip()[0]).upper()
            if el not in ("H", "HD", "HS"):
                n += 1
    return n


T0 = time.time()
di("=" * 78)
di("2s DE HUANG: PREPARACION, 30 CORRIDAS Y SENSIBILIDAD")
di("inicio:", time.strftime("%Y-%m-%d %H:%M:%S"))
di("=" * 78)

# ---------------------------------------------------------------- 1. preparar
titulo("1. preparacion del 2s, protocolo identico a prep_ext.py")

filas = list(csv.DictReader(open(os.path.join(RAIZ, "datos", "th_series.csv"))))
fila = next((r for r in filas if r["id"] == ID), None)
if fila is None:
    sys.exit("No encuentro el id %r en datos/th_series.csv" % ID)
SMILES = fila["smiles"].strip()

pdbqt = os.path.join(LIGDIR, ARCHIVO + ".pdbqt")
if os.path.exists(pdbqt) and os.path.getsize(pdbqt) > 0:
    di("  %s.pdbqt ya existe, no se vuelve a preparar" % ARCHIVO)
else:
    from rdkit import Chem
    from rdkit import RDLogger
    from rdkit.Chem import AllChem
    RDLogger.DisableLog("rdApp.*")

    mol = Chem.MolFromSmiles(SMILES)
    if mol is None:
        sys.exit("SMILES del 2s no parseable")
    di("  atomos pesados del SMILES: %d" % mol.GetNumHeavyAtoms())
    mol = Chem.AddHs(mol)
    p = AllChem.ETKDGv3()
    p.randomSeed = 42
    if AllChem.EmbedMolecule(mol, p) == -1:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, p) == -1:
            sys.exit("embed fallido")
    try:
        if AllChem.MMFFOptimizeMolecule(mol, maxIters=5000) == -1:
            raise RuntimeError
        di("  minimizacion: MMFF")
    except Exception:
        AllChem.UFFOptimizeMolecule(mol, maxIters=5000)
        di("  minimizacion: UFF (MMFF no aplicable)")
    mol.SetProp("_Name", ARCHIVO)
    sdf = os.path.join(LIGDIR, ARCHIVO + ".sdf")
    with Chem.SDWriter(sdf) as w:
        w.write(mol)
    r = subprocess.run(["obabel", sdf, "-O", pdbqt, "--partialcharge", "gasteiger"],
                       capture_output=True, text=True)
    if not os.path.exists(pdbqt):
        sys.exit("obabel fallo: " + r.stderr[:300])
    di("  escrito %s" % pdbqt)

# ---------------------------------------------------------------- 2. asercion
titulo("2. asercion de integridad antes de dockear")
hac = contar_pesados(pdbqt)
di("  atomos pesados en el .pdbqt : %d" % hac)
di("  esperados del SMILES        : %d" % HAC_ESPERADO)
if hac != HAC_ESPERADO:
    sys.exit("ABORTADO: el .pdbqt no corresponde al SMILES del 2s. "
             "Era exactamente el error que esto viene a cerrar.")
di("  COINCIDE. Sigue el docking.")

# ---------------------------------------------------------------- 3. docking
titulo("3. 30 corridas: 5 receptores x 2 funciones x 3 semillas")


def caja(rec):
    return dict(x.strip().split("=")
                for x in open(os.path.join(RECDIR, "%s_box.txt" % rec)) if "=" in x)


def trabajo(t):
    func, rec, s = t
    d = os.path.join(SALIDAS, func, rec)
    os.makedirs(d, exist_ok=True)
    out = os.path.join(d, "%s_s%d.pdbqt" % (ARCHIVO, s))
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return t, "salta"
    b = caja(rec)
    cmd = [VINA, "--receptor", os.path.join(RECDIR, "%s.pdbqt" % rec),
           "--ligand", pdbqt,
           "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"],
           "--center_z", b["CENTER_Z"],
           "--size_x", b["SIZE_X"], "--size_y", b["SIZE_Y"], "--size_z", b["SIZE_Z"],
           "--cpu", "1", "--exhaustiveness", "16", "--num_modes", "9",
           "--seed", str(s), "--out", out]
    if func == "vinardo":
        cmd += ["--scoring", "vinardo"]
    try:
        with open(os.path.join(d, "%s_s%d.log" % (ARCHIVO, s)), "w") as lg:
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


tareas = [(f, r, s) for f in FUNCIONES for r in RECEPTORES for s in SEMILLAS]
nproc = max(1, (os.cpu_count() or 8) - 1)
di("  %d corridas, %d en paralelo" % (len(tareas), nproc))
t0 = time.time()
malas = []
hechas = 0
with ThreadPoolExecutor(nproc) as ex:
    for fu in as_completed([ex.submit(trabajo, t) for t in tareas]):
        t, st = fu.result()
        hechas += 1
        if st not in ("ok", "salta"):
            malas.append((t, st))
            di("  !!", t, st)
        if hechas % 5 == 0 or hechas == len(tareas):
            el = (time.time() - t0) / 60
            di("  %d/%d  %.1f min" % (hechas, len(tareas), el))
di("  fallidas: %d" % len(malas))
if malas:
    sys.exit("Hay corridas fallidas. Vuelve a lanzarlo: es reanudable.")

# ---------------------------------------------------------------- 4. recoger
titulo("4. recoger los puntajes")


def mejor(path):
    """Puntaje del modo 1 del .pdbqt de salida de Vina."""
    for l in open(path):
        if l.startswith("REMARK VINA RESULT"):
            return float(l.split()[3])
    return None


with open(CSV_OUT, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["funcion", "receptor", "ligando", "semilla", "score"])
    n = 0
    for func in FUNCIONES:
        for rec in RECEPTORES:
            for s in SEMILLAS:
                p = os.path.join(SALIDAS, func, rec, "%s_s%d.pdbqt" % (ARCHIVO, s))
                v = mejor(p)
                if v is None:
                    sys.exit("No pude leer el puntaje de " + p)
                w.writerow([func, rec, ID, s, "%.3f" % v])
                n += 1
di("  %d filas -> %s" % (n, CSV_OUT))
di("  etiquetadas como ligando=%r (id del conjunto); archivo %s.pdbqt" % (ID, ARCHIVO))

# ---------------------------------------------------------------- 5. sensibilidad
titulo("5. analisis de sensibilidad: n = 56/51 frente a n = 57/52")

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen
from scipy.stats import rankdata, spearmanr, t as tdist
RDLogger.DisableLog("rdApp.*")

EXCLUIR = {"C3361", "2s"}
info = {r["id"]: r for r in filas}

d = pd.read_csv(os.path.join(AQUI, "puntajes_largo.csv"))
d2 = pd.read_csv(CSV_OUT)
dd = pd.concat([d, d2], ignore_index=True)
m = (dd[dd.funcion == "vina"].groupby(["ligando", "receptor"])["score"]
     .mean().unstack())

o = pd.read_csv(os.path.join(RAIZ, "datos", "ortiz2015_pfht.csv"))
o["lig"] = "ORT" + o["id"].astype(str)
ortiz = {r.lig: int(r.hac) for r in o.itertuples()}
ligs_o = [l for l in ortiz if l in m.index]
h_o = np.array([ortiz[l] for l in ligs_o], float)


def parcial(x, y, controles):
    M = np.column_stack([rankdata(x), rankdata(y)] + [rankdata(c) for c in controles])
    Pm = np.linalg.inv(np.corrcoef(M, rowvar=False))
    r = -Pm[0, 1] / np.sqrt(Pm[0, 0] * Pm[1, 1])
    gl = len(x) - 2 - len(controles)
    tv = r * np.sqrt(gl / max(1e-12, 1 - r * r))
    return r, 2 * tdist.sf(abs(tv), gl)


def p_exacto(x, y):
    """p de dos colas por permutaciones. Con n = 5 son 120 y se enumeran todas."""
    r0 = abs(spearmanr(x, y).statistic)
    c = sum(1 for perm in itertools.permutations(y)
            if abs(spearmanr(x, perm).statistic) >= r0 - 1e-12)
    tot = 1
    for i in range(1, len(y) + 1):
        tot *= i
    return c / tot, c, tot


def bloque(con_2s):
    excl = EXCLUIR - {"2s"} if con_2s else EXCLUIR
    huang = [r["id"] for r in filas if r["id"] not in excl]
    hac_h, clogp = {}, {}
    for lid in huang:
        mol = Chem.MolFromSmiles(info[lid]["smiles"].strip())
        hac_h[lid] = mol.GetNumHeavyAtoms()
        clogp[lid] = Crippen.MolLogP(mol)
    huang = [l for l in huang if l in m.index]
    h_h = np.array([hac_h[l] for l in huang], float)
    res = {"n": len(huang), "rango": (int(h_h.min()), int(h_h.max()))}

    res["t8"] = {rec: spearmanr(m.loc[huang, rec].to_numpy(), h_h)[0]
                 for rec in RECEPTORES}
    rng = np.random.default_rng(SEMILLA_BOOT)
    res["t9"], res["t10"] = {}, {}
    for pf in ("6M2L", "6M20"):
        delta = (m.loc[huang, pf] - m.loc[huang, "6THA"]).to_numpy()
        res["t9"][pf] = spearmanr(delta, h_h)[0]
        a = m.loc[huang, pf].to_numpy()
        b = m.loc[huang, "6THA"].to_numpy()
        obs = spearmanr(a, h_h)[0] - spearmanr(b, h_h)[0]
        nn = len(huang)
        reps = np.empty(N_BOOT)
        for i in range(N_BOOT):
            idx = rng.integers(0, nn, nn)
            reps[i] = (spearmanr(a[idx], h_h[idx])[0]
                       - spearmanr(b[idx], h_h[idx])[0])
        lo, hi = np.percentile(reps, [2.5, 97.5])
        res["t10"][pf] = (obs, lo, hi,
                          2 * min((reps <= 0).mean(), (reps >= 0).mean()))

    sinc = [l for l in huang if info[l]["cens_3D7"] == "0"
            and info[l]["EC50_3D7_uM"].strip()]
    pec = np.array([-np.log10(float(info[l]["EC50_3D7_uM"]) * 1e-6) for l in sinc])
    hc = np.array([hac_h[l] for l in sinc], float)
    cl = np.array([clogp[l] for l in sinc], float)
    res["n_sinc"] = len(sinc)
    res["t11"] = {rec: parcial(-m.loc[sinc, rec].to_numpy(), pec, [hc, cl])
                  for rec in RECEPTORES}
    xr = [RESOLUCION[r] for r in RECEPTORES]
    yr = [res["t11"][r][0] for r in RECEPTORES]
    rr = spearmanr(xr, yr)
    pe, c, tot = p_exacto(xr, yr)
    res["resol"] = (rr.statistic, rr.pvalue, pe, c, tot)
    res["t_triv"] = (spearmanr(hc, pec), spearmanr(cl, pec))
    return res


sin2s = bloque(False)
con2s = bloque(True)

di("\nconjunto de Huang")
di("  primario (sin 2s) : n = %d, atomos pesados %d-%d, sin censurar %d"
   % (sin2s["n"], *sin2s["rango"], sin2s["n_sinc"]))
di("  con el 2s         : n = %d, atomos pesados %d-%d, sin censurar %d"
   % (con2s["n"], *con2s["rango"], con2s["n_sinc"]))

di("\nTabla 8  rho(puntaje absoluto, atomos pesados)")
di("  receptor   sin 2s    con 2s     dif")
for rec in RECEPTORES:
    a, b = sin2s["t8"][rec], con2s["t8"][rec]
    di("  %-8s  %+.3f    %+.3f    %+.3f" % (rec, a, b, b - a))

di("\nTabla 9  rho(Delta, atomos pesados), filas de Huang")
for pf in ("6M2L", "6M20"):
    a, b = sin2s["t9"][pf], con2s["t9"][pf]
    di("  %s vs 6THA   sin 2s %+.3f    con 2s %+.3f    dif %+.3f" % (pf, a, b, b - a))

di("\nTabla 10  bootstrap pareado (10.000, semilla 1)")
for pf in ("6M2L", "6M20"):
    for et, r in (("sin 2s", sin2s), ("con 2s", con2s)):
        o_, lo, hi, p = r["t10"][pf]
        di("  Huang %s vs 6THA  %s: %+.3f  IC [%+.3f, %+.3f]  p %.4f"
           % (pf, et, o_, lo, hi, p))

di("\nTabla 11  parcial(-puntaje, pEC50 | atomos pesados, clogP)")
di("  receptor   sin 2s (p)          con 2s (p)")
for rec in RECEPTORES:
    a, pa = sin2s["t11"][rec]
    b, pb = con2s["t11"][rec]
    di("  %-8s  %+.3f (%.4f)     %+.3f (%.4f)" % (rec, a, pa, b, pb))
for et, r in (("sin 2s", sin2s), ("con 2s", con2s)):
    orden = sorted(RECEPTORES, key=lambda k: r["t11"][k][0], reverse=True)
    di("  orden por desempeno, %s: %s" % (et, " > ".join(orden)))

di("\nTendencia de resolucion (EXPLORATORIA, n = 5 receptores)")
di("  orden por resolucion, mejor primero: %s"
   % " > ".join(sorted(RECEPTORES, key=lambda k: RESOLUCION[k])))
for et, r in (("sin 2s", sin2s), ("con 2s", con2s)):
    rho, pa, pe, c, tot = r["resol"]
    di("  %s: rho = %+.2f   p asintotico %.4f   p EXACTO 2 colas %.4f (%d/%d)"
       % (et, rho, pa, pe, c, tot))
di("  p exacto mas pequeno posible con n = 5: %.4f" % (2.0 / 120))
di("  NOTA: con n = 5 el p asintotico no es fiable. El que se reporta es el exacto.")

di("\nControles triviales")
for et, r in (("sin 2s", sin2s), ("con 2s", con2s)):
    (rh, ph), (rc, pc) = r["t_triv"]
    di("  %s: rho(atomos pesados, pEC50) %+.3f (p %.3f)   rho(clogP, pEC50) %+.3f (p %.3f)"
       % (et, rh, ph, rc, pc))

di("\n" + "=" * 78)
di("fin:", time.strftime("%Y-%m-%d %H:%M:%S"),
   "  duracion total %.1f min" % ((time.time() - T0) / 60))
di("El analisis primario del paper sigue siendo n = 56/51.")
di("De aqui sale solo la frase de sensibilidad. Log:", LOG)
di("=" * 78)
_log.close()
