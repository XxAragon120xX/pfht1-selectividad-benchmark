#!/usr/bin/env python3
"""Rehace el control de redocking de C3361 con los DOS anomeros.
Motivo: el SMILES de th_series.csv es el anomero beta y el ligando
cristalografico F00 de 6M2L y 7CRZ es el alfa. El control original comparaba
diastereomeros distintos.
Correr desde PfHT1_paper\\controles:  python redock_anomeros.py
"""
import os, subprocess
VINA = os.path.join("..","docking_local","vina.exe")
if not os.path.exists(VINA): VINA = os.path.join("..","docking_local","vina")
REC  = os.path.join("..","docking_local","receptors")
os.makedirs("salidas_anomero", exist_ok=True)
for lig in ("C3361_alfa","C3361_beta"):
    for rec in ("6M2L","7CRZ"):
        b = dict(x.strip().split("=") for x in open(os.path.join(REC,f"{rec}_box.txt")) if "=" in x)
        for s in (1,2,3):
            out = os.path.join("salidas_anomero", f"{lig}_{rec}_s{s}.pdbqt")
            if os.path.exists(out) and os.path.getsize(out)>0:
                print(f"  {lig} {rec} s{s}: ya estaba"); continue
            cmd=[VINA,"--receptor",os.path.join(REC,f"{rec}.pdbqt"),
                 "--ligand",os.path.join("anomero",f"{lig}.pdbqt"),
                 "--center_x",b["CENTER_X"],"--center_y",b["CENTER_Y"],"--center_z",b["CENTER_Z"],
                 "--size_x",b["SIZE_X"],"--size_y",b["SIZE_Y"],"--size_z",b["SIZE_Z"],
                 "--cpu","4","--exhaustiveness","16","--num_modes","9",
                 "--seed",str(s),"--out",out]
            print(f"  {lig} {rec} semilla {s} ...", flush=True)
            with open(out.replace(".pdbqt",".log"),"w") as lg:
                subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT)
print("\nListo: salidas_anomero\\  -> avisale a Claude para los RMSD")
