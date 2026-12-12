# -*- coding: utf-8 -*-
"""Control de exhaustividad: C3361 alfa a exh 128 en 7CRZ y 6M2L, 3 semillas.
El criterio de lectura esta congelado en controles/criterio_exhaustividad.md,
escrito ANTES de esta corrida. No leer los resultados sin leerlo primero.

Correr desde la raiz PfHT1_paper:   python controles\run_exhaustividad.py
Reanudable: salta las salidas que ya existan y no esten vacias.
"""
import os, subprocess, sys, time

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
VINA = os.path.join(RAIZ, "docking_local", "vina.exe")
if not os.path.exists(VINA):
    VINA = os.path.join(RAIZ, "docking_local", "vina")
REC  = os.path.join(RAIZ, "docking_local", "receptors")
SAL  = os.path.join(AQUI, "salidas_exh128")
EXH  = "128"

if not os.path.exists(VINA):
    sys.exit("no encuentro vina en docking_local/")
os.makedirs(SAL, exist_ok=True)

def caja(rec):
    p = os.path.join(REC, rec + "_box.txt")
    return dict(x.strip().split("=") for x in open(p) if "=" in x)

t0 = time.time()
for rec in ("7CRZ", "6M2L"):
    b = caja(rec)
    for s in (1, 2, 3):
        out = os.path.join(SAL, "C3361_alfa_%s_exh128_s%d.pdbqt" % (rec, s))
        if os.path.exists(out) and os.path.getsize(out) > 0:
            print("  %s s%d: ya estaba" % (rec, s)); continue
        cmd = [VINA,
               "--receptor", os.path.join(REC, rec + ".pdbqt"),
               "--ligand",   os.path.join(AQUI, "anomero", "C3361_alfa.pdbqt"),
               "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"], "--center_z", b["CENTER_Z"],
               "--size_x",   b["SIZE_X"],   "--size_y",   b["SIZE_Y"],   "--size_z",   b["SIZE_Z"],
               "--cpu", "4", "--exhaustiveness", EXH, "--num_modes", "9",
               "--seed", str(s), "--out", out]
        print("  %s exh128 semilla %d ..." % (rec, s), end=" ", flush=True)
        t = time.time()
        with open(out.replace(".pdbqt", ".log"), "w") as lg:
            subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT)
        print("%.1f min" % ((time.time() - t) / 60.0), flush=True)

print("\nListo en %.1f min. Salidas en controles\\salidas_exh128\\" % ((time.time() - t0) / 60.0))
print("Ahora: python controles\\rmsd_exh128.py")
