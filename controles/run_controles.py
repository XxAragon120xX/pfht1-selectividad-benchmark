#!/usr/bin/env python3
"""Controles de redocking de la pre-especificacion (seccion 6.11).
Correr desde PfHT1_paper\\controles  ->   python run_controles.py
Usa vina.exe y los receptores de ..\\docking_local\\
"""
import os, subprocess, sys

VINA = os.path.join("..", "docking_local", "vina.exe")
if not os.path.exists(VINA):
    VINA = os.path.join("..", "docking_local", "vina")
REC = os.path.join("..", "docking_local", "receptors")
LIG = os.path.join("..", "docking_local", "ligands_ext")

TRABAJOS = [
    # nombre, receptor, ligando
    ("C3361_6M2L",   "6M2L", os.path.join(LIG, "C3361.pdbqt")),
    ("glucosa_6M20", "6M20", "glucosa.pdbqt"),
    ("C3361_7CRZ",   "7CRZ", os.path.join(LIG, "C3361.pdbqt")),
]
SEMILLAS = [1, 2, 3]

def caja(rec):
    d = dict(x.strip().split("=") for x in open(os.path.join(REC, f"{rec}_box.txt")) if "=" in x)
    return d

os.makedirs("salidas", exist_ok=True)
total = len(TRABAJOS) * len(SEMILLAS); n = 0
for nombre, rec, lig in TRABAJOS:
    b = caja(rec)
    for s in SEMILLAS:
        n += 1
        out = os.path.join("salidas", f"redock_{nombre}_s{s}.pdbqt")
        log = os.path.join("salidas", f"redock_{nombre}_s{s}.log")
        if os.path.exists(out) and os.path.getsize(out) > 0:
            print(f"[{n}/{total}] {nombre} semilla {s}: ya estaba, se salta"); continue
        cmd = [VINA, "--receptor", os.path.join(REC, f"{rec}.pdbqt"), "--ligand", lig,
               "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"], "--center_z", b["CENTER_Z"],
               "--size_x", b["SIZE_X"], "--size_y", b["SIZE_Y"], "--size_z", b["SIZE_Z"],
               "--cpu", "4", "--exhaustiveness", "16", "--num_modes", "9",
               "--seed", str(s), "--out", out]
        print(f"[{n}/{total}] {nombre} semilla {s} ...", flush=True)
        with open(log, "w") as lg:
            r = subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT)
        if r.returncode != 0:
            print(f"    ERROR codigo {r.returncode}, mira {log}")
print("\nListo. Resultados en salidas\\")
print("Avisale a Claude para que calcule los RMSD contra las poses cristalograficas.")
