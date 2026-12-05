#!/usr/bin/env python3
"""Reintenta solo el compuesto 3n en 6THA, que fallo por tiempo.
3n tiene 20 torsiones: es el mas flexible de la serie. Con 15 trabajos en
paralelo a 1 nucleo cada uno supero el limite de 1 hora del script principal.
Aqui va solo, con 6 nucleos y sin limite de tiempo. Son 6 corridas.
Correr desde PfHT1_paper\\produccion:   python reintento_3n.py
"""
import os, subprocess
VINA = os.path.join("..","docking_local","vina.exe")
if not os.path.exists(VINA): VINA = os.path.join("..","docking_local","vina")
REC  = os.path.join("..","docking_local","receptors")
LIG  = os.path.join("..","docking_local","ligands_ext","3n.pdbqt")
b = dict(x.strip().split("=") for x in open(os.path.join(REC,"6THA_box.txt")) if "=" in x)
n=0
for func in ("vina","vinardo"):
    d = os.path.join("salidas", func, "6THA"); os.makedirs(d, exist_ok=True)
    for s in (1,2,3):
        n+=1
        out = os.path.join(d, f"3n_s{s}.pdbqt")
        if os.path.exists(out) and os.path.getsize(out)>0:
            print(f"[{n}/6] {func} s{s}: ya estaba"); continue
        cmd=[VINA,"--receptor",os.path.join(REC,"6THA.pdbqt"),"--ligand",LIG,
             "--center_x",b["CENTER_X"],"--center_y",b["CENTER_Y"],"--center_z",b["CENTER_Z"],
             "--size_x",b["SIZE_X"],"--size_y",b["SIZE_Y"],"--size_z",b["SIZE_Z"],
             "--cpu","6","--exhaustiveness","16","--num_modes","9",
             "--seed",str(s),"--out",out]
        if func=="vinardo": cmd += ["--scoring","vinardo"]
        print(f"[{n}/6] {func} semilla {s} ... (puede tardar)", flush=True)
        with open(out.replace(".pdbqt",".log"),"w") as lg:
            r = subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT)
        if r.returncode != 0:
            if os.path.exists(out): os.remove(out)
            print(f"    sigue fallando, codigo {r.returncode}")
print("\nListo. Luego: python recolectar.py")
