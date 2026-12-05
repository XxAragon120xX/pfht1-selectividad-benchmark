#!/usr/bin/env python3
"""Prepara hGLUT1 (6THA) EN EL MISMO MARCO que 6M2L y le transfiere la caja.

Por que hace falta un script aparte: prep_ext.py alinea receptores emparejando
numeros de residuo iguales (set(cA) & set(cB)). Eso funciona entre 6M2L y 6M20
(misma proteina) y entre 7CRZ y 4ZW9 (misma proteina), pero NO entre GLUT1 y
PfHT1, que son proteinas distintas con numeracion distinta y solo 29% de
identidad. Aqui se alinean por SECUENCIA primero y luego Kabsch sobre los CA
de los residuos alineados.

Uso:  python3 prep_glut1.py 6THA.pdb 6M2L.pdbqt
      (6M2L.pdbqt es el de docking_local/receptors/, que ya esta en el marco
       de referencia y define la caja)
"""
import sys, os, subprocess
import numpy as np
from Bio import Align
from Bio.Data.IUPACData import protein_letters_3to1

AA = {k.upper(): v for k, v in protein_letters_3to1.items()}

def read_chain(pdb, chain=None):
    out = []
    for l in open(pdb):
        if l.startswith("ATOM") and l[16] in " A" and (chain is None or l[21] == chain):
            out.append(l)
    return out

def ca_seq(atoms):
    """devuelve (secuencia, lista de (resnum, xyz)) en orden"""
    seq, dat = [], []
    for l in atoms:
        if l[12:16] == " CA ":
            r = l[17:20].strip().upper()
            if r not in AA: continue
            seq.append(AA[r])
            dat.append((int(l[22:26]),
                        np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])))
    return "".join(seq), dat

def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc

def transform(atoms, R, t):
    out = []
    for l in atoms:
        x = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) @ R.T + t
        out.append(f"{l[:30]}{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}{l[54:]}")
    return out

glut1_pdb, ref_pdbqt = sys.argv[1], sys.argv[2]

# cadena de 6THA con mas CA
best, bestn = None, -1
for ch in sorted({l[21] for l in open(glut1_pdb) if l.startswith("ATOM")}):
    n = len(read_chain(glut1_pdb, ch))
    if n > bestn: best, bestn = ch, n
print(f"6THA: se usa la cadena {best} ({bestn} atomos)")

a_g = read_chain(glut1_pdb, best)
a_r = read_chain(ref_pdbqt)
sg, dg = ca_seq(a_g)
sr, dr = ca_seq(a_r)
print(f"CA: GLUT1 {len(sg)}, referencia PfHT1 {len(sr)}")

aligner = Align.PairwiseAligner(scoring="blastp", mode="global",
                                open_gap_score=-11, extend_gap_score=-1)
aln = aligner.align(sg, sr)[0]
pairs = []
for (gs, ge), (rs, re) in zip(aln.aligned[0], aln.aligned[1]):
    for k in range(ge - gs):
        pairs.append((gs + k, rs + k))
ident = sum(1 for i, j in pairs if sg[i] == sr[j])
print(f"alineamiento: {len(pairs)} residuos emparejados, identidad {100*ident/len(pairs):.1f}%")

P = np.array([dg[i][1] for i, j in pairs])
Q = np.array([dr[j][1] for i, j in pairs])

# refinamiento iterativo: descarta los pares peores y recalcula
for it in range(5):
    R, t = kabsch(P, Q)
    d = np.linalg.norm(P @ R.T + t - Q, axis=1)
    keep = d < max(4.0, np.percentile(d, 70))
    print(f"  iter {it}: n={len(P)}  RMSD={np.sqrt((d**2).mean()):.2f} A  "
          f"(nucleo <4A: {int((d<4).sum())})")
    if keep.sum() < 50 or keep.all(): break
    P, Q = P[keep], Q[keep]
R, t = kabsch(P, Q)
rmsd = np.sqrt((np.linalg.norm(P @ R.T + t - Q, axis=1)**2).mean())
print(f"RMSD final del nucleo estructural: {rmsd:.2f} A sobre {len(P)} CA")

os.makedirs("receptors", exist_ok=True)
out = transform(a_g, R, t)
open("receptors/6THA.pdb", "w").writelines(out + ["END\n"])
subprocess.run(["obabel", "receptors/6THA.pdb", "-O", "receptors/6THA.pdbqt",
                "-xr", "-h", "--partialcharge", "gasteiger"], capture_output=True, text=True)

# la caja se copia tal cual de la referencia: ya estan en el mismo marco
box = open(os.path.join(os.path.dirname(ref_pdbqt),
           os.path.basename(ref_pdbqt).replace(".pdbqt", "_box.txt"))).read()
open("receptors/6THA_box.txt", "w").write(box)
print("\ncaja transferida:\n" + box)

# VERIFICACION obligatoria: residuos que forran la caja
b = dict(x.strip().split("=") for x in box.splitlines() if "=" in x)
c = np.array([float(b["CENTER_X"]), float(b["CENTER_Y"]), float(b["CENTER_Z"])])
near = {}
for l in out:
    p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    d = np.linalg.norm(p - c)
    if d < 7:
        k = l[17:20].strip() + l[22:26].strip()
        near[k] = min(near.get(k, 99), d)
print("residuos de GLUT1 a <7 A del centro de la caja:")
print("  " + ", ".join(f"{k}({v:.1f})" for k, v in sorted(near.items(), key=lambda x: x[1])))
print("\nDeben ser los equivalentes estructurales de ASN311, TRP436, GLN306 y PHE40 de PfHT1.")
