#!/usr/bin/env python3
"""Docking de produccion del benchmark de selectividad PfHT1/GLUT1.
Correr desde PfHT1_paper\\produccion:

    python run_produccion.py 1        <- solo la fase 1
    python run_produccion.py 1 2      <- fases 1 y 2
    python run_produccion.py todo

Es reanudable: si lo cortas y lo vuelves a correr, salta lo ya hecho.
Parametros congelados en la pre-especificacion 1.1: exhaustiveness 16,
num_modes 9, semillas 1/2/3.
"""
import os, subprocess, sys, time, itertools
from concurrent.futures import ThreadPoolExecutor, as_completed

RAIZ   = ".."
VINA   = os.path.join(RAIZ, "docking_local", "vina.exe")
if not os.path.exists(VINA): VINA = os.path.join(RAIZ, "docking_local", "vina")
RECDIR = os.path.join(RAIZ, "docking_local", "receptors")
LIG_H  = os.path.join(RAIZ, "docking_local", "ligands_ext")   # serie de Huang + C3361
LIG_O  = os.path.join(RAIZ, "ortiz_prep")                     # ORT1..ORT21
SEMILLAS = [1, 2, 3]
NPROC  = max(1, (os.cpu_count() or 8) - 1)

# Chequeo de integridad antes de dockear. Existe porque una colision de nombres
# insensible a mayusculas (2s de Huang / 2S propio) hizo que un compuesto nunca se
# dockeara y sus puntajes fueran de otro. Saltarlo: python run_produccion.py --sin-chequeo ...
if "--sin-chequeo" not in sys.argv:
    sys.path.insert(0, os.path.join(RAIZ, "scripts"))
    from chequeo_integridad import chequear
    chequear(duro=True)
else:
    print("AVISO: chequeo de integridad omitido a peticion.")

ORTIZ = [f"ORT{i}" for i in range(1, 22)]
HUANG = [l.strip() for l in open(os.path.join(RAIZ, "docking_local", "ligand_list.txt")) if l.strip()]

# fase: (nombre, ligandos, receptores, funciones)
FASES = {
 1: ("primario: Ortiz en 6M2L y 6THA con vina",      ORTIZ, ["6M2L", "6THA"],                 ["vina"]),
 2: ("Ortiz en 6M2L y 6THA con vinardo",             ORTIZ, ["6M2L", "6THA"],                 ["vinardo"]),
 3: ("Ortiz en los receptores secundarios",          ORTIZ, ["6M20", "7CRZ", "4ZW9"],         ["vina", "vinardo"]),
 4: ("Huang en 6THA (receptor nuevo)",               HUANG, ["6THA"],                         ["vina", "vinardo"]),
 5: ("Huang en los 4 originales, con 3 semillas",   HUANG, ["6M2L","6M20","7CRZ","4ZW9"],    ["vina", "vinardo"]),
}

def ruta_lig(n):
    """Resuelve el id del ligando a su archivo, admitiendo prefijo de conjunto
    (H_ Huang, P_ propios). El id es el que va al CSV; el archivo puede ir prefijado
    para que dos ids que solo difieran en mayusculas no compartan archivo."""
    from chequeo_integridad import ALIAS, PREFIJOS
    nombres = ([ALIAS[n]] if n in ALIAS else []) + [pref + n for pref in PREFIJOS]
    for carpeta in (LIG_O, LIG_H):
        for nm in nombres:
            p = os.path.join(carpeta, nm + ".pdbqt")
            if os.path.exists(p):
                return p
    return os.path.join(LIG_H, n + ".pdbqt")   # deja que Vina de el error con el nombre

def caja(rec):
    return dict(x.strip().split("=") for x in open(os.path.join(RECDIR, f"{rec}_box.txt")) if "=" in x)

def trabajo(t):
    func, rec, lig, s = t
    d = os.path.join("salidas", func, rec); os.makedirs(d, exist_ok=True)
    out = os.path.join(d, f"{lig}_s{s}.pdbqt")
    if os.path.exists(out) and os.path.getsize(out) > 0: return t, "salta"
    b = caja(rec)
    cmd = [VINA, "--receptor", os.path.join(RECDIR, f"{rec}.pdbqt"), "--ligand", ruta_lig(lig),
           "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"], "--center_z", b["CENTER_Z"],
           "--size_x", b["SIZE_X"], "--size_y", b["SIZE_Y"], "--size_z", b["SIZE_Z"],
           "--cpu", "1", "--exhaustiveness", "16", "--num_modes", "9",
           "--seed", str(s), "--out", out]
    if func == "vinardo": cmd += ["--scoring", "vinardo"]
    try:
        with open(os.path.join(d, f"{lig}_s{s}.log"), "w") as lg:
            r = subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT, timeout=14400)
        if r.returncode != 0:
            if os.path.exists(out): os.remove(out)
            return t, f"ERROR({r.returncode})"
        return t, "ok"
    except subprocess.TimeoutExpired:
        if os.path.exists(out): os.remove(out)
        return t, "TIMEOUT"

args = [x for x in sys.argv[1:] if x != "--sin-chequeo"] or ["1"]
fases = list(FASES) if "todo" in args else [int(a) for a in args]

for nf in fases:
    nombre, ligs, recs, funcs = FASES[nf]
    tareas = [(f, r, l, s) for f in funcs for r in recs for l in ligs for s in SEMILLAS]
    print(f"\n=== FASE {nf}: {nombre}")
    print(f"    {len(tareas)} corridas, {NPROC} en paralelo")
    t0 = time.time(); hechas = 0; malas = []
    with ThreadPoolExecutor(NPROC) as ex:
        futs = [ex.submit(trabajo, t) for t in tareas]
        for fu in as_completed(futs):
            t, st = fu.result(); hechas += 1
            if st not in ("ok", "salta"): malas.append((t, st)); print("  !!", t, st, flush=True)
            if hechas % 10 == 0 or hechas == len(tareas):
                el = (time.time() - t0) / 60
                queda = el / hechas * (len(tareas) - hechas)
                print(f"    {hechas}/{len(tareas)}  {el:.0f} min  (faltan ~{queda:.0f} min)", flush=True)
    print(f"    FASE {nf} terminada. fallidas: {len(malas)}")
print("\nListo. Avisale a Claude.")
