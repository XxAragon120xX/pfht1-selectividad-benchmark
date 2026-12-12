#!/usr/bin/env python3
"""Sensibilidad a la exhaustividad del par PRIMARIO: Ortiz completo en 6M2L y 6THA,
Vina, 3 semillas, exhaustividad 128 (produccion fue 16).

Motivo: el primer comentario de un revisor sera que exhaustiveness 16 es bajo.
Esto demuestra que el nulo no depende de ese parametro.

Correr desde la raiz PfHT1_paper:

    python produccion\run_exh_alto.py            <- exh 128
    python produccion\run_exh_alto.py 64         <- exh 64, mas rapido

Reanudable: salta lo que ya exista. Al terminar escribe
produccion/puntajes_exh<EXH>.csv con el mismo formato que puntajes_largo.csv,
que es lo que come scripts/analisis_primario.py:

    python scripts\analisis_primario.py produccion\puntajes_exh128.csv
"""
import os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed

EXH    = sys.argv[1] if len(sys.argv) > 1 else "128"
AQUI   = os.path.dirname(os.path.abspath(__file__))
RAIZ   = os.path.dirname(AQUI)
VINA   = os.path.join(RAIZ, "docking_local", "vina.exe")
if not os.path.exists(VINA): VINA = os.path.join(RAIZ, "docking_local", "vina")
RECDIR = os.path.join(RAIZ, "docking_local", "receptors")
LIG_O  = os.path.join(RAIZ, "ortiz_prep")
SAL    = os.path.join(AQUI, "salidas_exh" + EXH)
SEMILLAS = [1, 2, 3]
RECEPTORES = ["6M2L", "6THA"]
LIGANDOS = ["ORT%d" % i for i in range(1, 22)]
NPROC = max(1, (os.cpu_count() or 4) - 1)

if not os.path.exists(VINA): sys.exit("no encuentro vina en docking_local/")

def caja(rec):
    p = os.path.join(RECDIR, rec + "_box.txt")
    return dict(x.strip().split("=") for x in open(p) if "=" in x)

CAJAS = {r: caja(r) for r in RECEPTORES}

def trabajo(t):
    rec, lig, s = t
    d = os.path.join(SAL, rec); os.makedirs(d, exist_ok=True)
    out = os.path.join(d, "%s_s%d.pdbqt" % (lig, s))
    if os.path.exists(out) and os.path.getsize(out) > 0: return t, "salta"
    b = CAJAS[rec]
    cmd = [VINA, "--receptor", os.path.join(RECDIR, rec + ".pdbqt"),
           "--ligand", os.path.join(LIG_O, lig + ".pdbqt"),
           "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"], "--center_z", b["CENTER_Z"],
           "--size_x", b["SIZE_X"], "--size_y", b["SIZE_Y"], "--size_z", b["SIZE_Z"],
           "--cpu", "1", "--exhaustiveness", EXH, "--num_modes", "9",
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

tareas = [(r, l, s) for r in RECEPTORES for l in LIGANDOS for s in SEMILLAS]
print("exhaustividad %s | %d corridas | %d en paralelo" % (EXH, len(tareas), NPROC))
t0, hechas, fallos = time.time(), 0, []
with ThreadPoolExecutor(max_workers=NPROC) as ex:
    futs = {ex.submit(trabajo, t): t for t in tareas}
    for f in as_completed(futs):
        t, st = f.result(); hechas += 1
        if st not in ("ok", "salta"): fallos.append((t, st))
        if hechas % 6 == 0 or hechas == len(tareas):
            tr = time.time() - t0
            eta = tr / hechas * (len(tareas) - hechas) / 60.0
            print("  %d/%d  %.1f min transcurridos  ETA %.0f min" % (
                hechas, len(tareas), tr / 60.0, eta), flush=True)

if fallos:
    print("\nFALLOS (%d):" % len(fallos))
    for t, st in fallos: print("  ", t, st)

# ------- recolectar al formato de puntajes_largo.csv -------
filas = []
for rec in RECEPTORES:
    for lig in LIGANDOS:
        for s in SEMILLAS:
            f = os.path.join(SAL, rec, "%s_s%d.pdbqt" % (lig, s))
            if not os.path.exists(f): continue
            for l in open(f):
                if l.startswith("REMARK VINA RESULT"):
                    filas.append("vina,%s,%s,%d,%s" % (rec, lig, s, l.split()[3]))
                    break
csv = os.path.join(AQUI, "puntajes_exh%s.csv" % EXH)
with open(csv, "w") as fh:
    fh.write("funcion,receptor,ligando,semilla,score\n")
    fh.write("\n".join(filas) + "\n")
print("\n%d filas -> %s" % (len(filas), csv))
print("Esperadas: %d" % len(tareas))
print("\nAhora:  python scripts\\analisis_primario.py produccion\\puntajes_exh%s.csv" % EXH)
print("Compara rho, p, IC95 y acierto de signo contra los congelados:")
print("  rho -0.031  p 0.903  IC [-0.433, +0.434]  signo 8/18")
