# -*- coding: utf-8 -*-
"""Puntua DIRECTAMENTE la pose cristalografica de C3361 y la compara con la que
el docking encontro. Decide muestreo frente a puntuacion:

  cristalina puntua PEOR  -> la funcion prefiere la pose equivocada -> falla la PUNTUACION
  cristalina puntua MEJOR -> la busqueda no la encontro             -> falla el MUESTREO

Correr desde PfHT1_paper\\controles  ->  python score_pose_cristalina.py
Usa --cpu 1 para no estorbar a la fase 5.
"""
import os, re, subprocess

VINA = os.path.join("..", "docking_local", "vina.exe")
if not os.path.exists(VINA): VINA = os.path.join("..", "docking_local", "vina")
REC = os.path.join("..", "docking_local", "receptors")

def caja(rec):
    return dict(x.strip().split("=") for x in open(os.path.join(REC, f"{rec}_box.txt")) if "=" in x)

def afinidad(txt):
    m = re.search(r"Estimated Free Energy of Binding\s*:\s*(-?\d+\.\d+)", txt)
    if m: return float(m.group(1))
    m = re.search(r"^\s*1\s+(-?\d+\.\d+)", txt, re.M)
    return float(m.group(1)) if m else None

def modo1_dockeado(rec):
    f = os.path.join("salidas", f"redock_C3361_{rec}_s1.pdbqt")
    for l in open(f):
        if l.startswith("REMARK VINA RESULT"): return float(l.split()[3])

RESUMEN = {}
os.makedirs("salidas", exist_ok=True)
print("=" * 72)
print("PUNTAJE DE LA POSE CRISTALOGRAFICA FRENTE A LA ENCONTRADA")
print("=" * 72)

for rec in ("6M2L", "7CRZ"):
    ref_pdb  = os.path.join("ref", f"ref_C3361_{rec}.pdb")
    ref_pdbqt = os.path.join("salidas", f"cristal_C3361_{rec}.pdbqt")
    if not os.path.exists(ref_pdbqt):
        subprocess.run(["obabel", ref_pdb, "-O", ref_pdbqt, "-h",
                        "--partialcharge", "gasteiger"], capture_output=True)
    b = caja(rec)
    base = [VINA, "--receptor", os.path.join(REC, f"{rec}.pdbqt"), "--ligand", ref_pdbqt,
            "--center_x", b["CENTER_X"], "--center_y", b["CENTER_Y"], "--center_z", b["CENTER_Z"],
            "--size_x", b["SIZE_X"], "--size_y", b["SIZE_Y"], "--size_z", b["SIZE_Z"], "--cpu", "1"]

    r1 = subprocess.run(base + ["--score_only"], capture_output=True, text=True)
    s_tal_cual = afinidad(r1.stdout)
    out_loc = os.path.join("salidas", f"cristal_min_C3361_{rec}.pdbqt")
    r2 = subprocess.run(base + ["--local_only", "--out", out_loc], capture_output=True, text=True)
    s_min = afinidad(r2.stdout)
    s_dock = modo1_dockeado(rec)

    print(f"\n### {rec}")
    print(f"  pose cristalografica, tal cual     : {s_tal_cual}")
    print(f"  pose cristalografica, minimizada   : {s_min}")
    print(f"  pose que el docking encontro (m1)  : {s_dock}")
    RESUMEN[rec] = (s_min, s_dock)
    if s_min is not None and s_dock is not None:
        d = s_min - s_dock
        if d > 0.5:
            v = "la cristalina puntua PEOR -> la funcion prefiere la equivocada: falla la PUNTUACION"
        elif d < -0.5:
            v = "la cristalina puntua MEJOR -> la busqueda no la hallo: falla el MUESTREO"
        else:
            v = "empate tecnico (menos de 0.5 kcal/mol): la funcion no las distingue"
        print(f"  diferencia (minimizada - encontrada): {d:+.2f} kcal/mol")
        print(f"  --> {v}")

with open("puntajes_pose_cristalina.csv","w") as fh:
    fh.write("receptor,proteina,cristal_min,dock_modo1,diferencia,diagnostico\n")
    for rec, prot in (("6M2L","PfHT1"),("7CRZ","hGLUT3")):
        sm, sd = RESUMEN[rec]
        d = sm - sd
        fh.write("%s,%s,%.3f,%.3f,%.2f,%s\n" % (
            rec, prot, sm, sd, d, "puntuacion" if d > 0 else "muestreo"))
print("\nescrito puntajes_pose_cristalina.csv (lo lee scripts/figura_controles_redocking.py)")

print("\nNota: la referencia es el anomero alfa y lo dockeado fue el beta.")
print("Para la comparacion de puntajes eso es correcto: se puntua lo que esta en el cristal.")
