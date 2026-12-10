# -*- coding: utf-8 -*-
"""Prepara los archivos y escribe el .pml para la figura estructural de C3361.
Muestra, en cada receptor, la pose cristalografica frente a la que hallo el docking.

Uso (desde PfHT1_paper\\controles):
    python figura_estructural.py
    pymol -cq figura_estructural.pml
Salen fig_estructura_6M2L.png y fig_estructura_7CRZ.png en figuras/.
"""
import os, subprocess

B = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(B)
TMP = os.path.join(B, "tmp_estructura"); os.makedirs(TMP, exist_ok=True)
FIG = os.path.join(RAIZ, "figuras")

# el modo 1 del docking, de pdbqt a pdb (pymol lee pdbqt mal)
for rec in ("6M2L", "7CRZ"):
    src = os.path.join(B, "salidas_anomero", f"C3361_alfa_{rec}_s1.pdbqt")
    dst = os.path.join(TMP, f"dock_{rec}.pdb")
    if not os.path.exists(dst):
        subprocess.run(["obabel", src, "-O", dst, "-f", "1", "-l", "1"], capture_output=True)
        print("convertido:", dst)

pml = []
for rec in ("6M2L", "7CRZ"):
    prot = os.path.join(RAIZ, "ortiz_prep", f"{rec}.pdb").replace("\\", "/")
    cris = os.path.join(B, "ref", f"ref_C3361_{rec}.pdb").replace("\\", "/")
    dock = os.path.join(TMP, f"dock_{rec}.pdb").replace("\\", "/")
    out  = os.path.join(FIG, f"fig_estructura_{rec}.png").replace("\\", "/")
    pml.append(f"""
# ---------------- {rec} ----------------
delete all
load {prot}, prot
load {cris}, crystal
load {dock}, docked
remove prot and not polymer
hide everything

# proteina: cartoon fino y translucido, para que no tape los ligandos
show cartoon, prot
set cartoon_transparency, 0.75, prot
color grey80, prot

# residuos del bolsillo, como lineas finas
select pocket, byres (prot within 5 of crystal)
show lines, pocket
color grey60, pocket
set line_width, 0.8

# los dos ligandos
show sticks, crystal
color marine, crystal
show sticks, docked
color orange, docked
set stick_radius, 0.16

# etiqueta con la distancia entre centroides
pseudoatom cen_c, selection=crystal
pseudoatom cen_d, selection=docked
distance despl, cen_c, cen_d
color black, despl
set dash_width, 2.0
set label_size, 16

orient crystal or docked
zoom crystal or docked, 4
set ray_opaque_background, 0
set antialias, 2
set ray_shadows, 0
png {out}, width=1600, height=1300, dpi=300, ray=1
print "listo: {out}"
""")

ruta = os.path.join(B, "figura_estructural.pml")
open(ruta, "w").write("\n".join(pml))
print("escrito:", ruta)
print("ahora:  pymol -cq figura_estructural.pml")
