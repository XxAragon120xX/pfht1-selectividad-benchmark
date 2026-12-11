#!/usr/bin/env python3
"""Prepara (1) ligandos de la serie TH-PF + tus candidatos y (2) 4 receptores alineados con su caja de docking.
Uso (en ~/docking/mendieta_docking/ext_validation, con docking_env activo):  python3 prep_ext.py
Requiere: ../raw_pdb/{6M2L,6M20,7CRZ,4ZW9}.pdb, th_series.csv, rdkit, obabel."""
import csv, os, subprocess, sys
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

RAW = "../raw_pdb"
# Los compuestos propios que esta serie incluia se reservan para otro
# trabajo sin publicar y sus estructuras no se depositan. El diccionario
# queda vacio a proposito: el bucle que lo recorre simplemente no itera.
MINE = {}  # retirados: se reservan para otro trabajo
# ---------------- ligandos ----------------
def prep_lig(name, smi, outdir):
    mol = Chem.MolFromSmiles(smi)
    if mol is None: print("[ERROR] SMILES", name); return False
    mol = Chem.AddHs(mol)
    p = AllChem.ETKDGv3(); p.randomSeed = 42
    if AllChem.EmbedMolecule(mol, p) == -1:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, p) == -1: print("[ERROR] embed", name); return False
    try:
        if AllChem.MMFFOptimizeMolecule(mol, maxIters=5000) == -1: raise RuntimeError
    except Exception:
        AllChem.UFFOptimizeMolecule(mol, maxIters=5000)
    mol.SetProp("_Name", name)
    sdf = f"{outdir}/{name}.sdf"
    with Chem.SDWriter(sdf) as w: w.write(mol)
    # SIN -p 7.4 (evita el artefacto HD en N1 del quinolinio); sin grupos ionizables relevantes a pH 7.4 en la serie TH-PF
    r = subprocess.run(["obabel", sdf, "-O", f"{outdir}/{name}.pdbqt", "--partialcharge", "gasteiger"],
                       capture_output=True, text=True)
    ok = os.path.exists(f"{outdir}/{name}.pdbqt")
    if not ok: print("[ERROR] obabel", name, r.stderr[:200])
    return ok

os.makedirs("ligands_ext", exist_ok=True)
ids = []
for row in csv.DictReader(open("th_series.csv")):
    if prep_lig(row["id"], row["smiles"], "ligands_ext"): ids.append(row["id"])
for n, s in MINE.items():
    if prep_lig(n, s, "ligands_ext"): ids.append(n)
open("ligand_list.txt", "w").write("\n".join(ids) + "\n")
print(len(ids), "ligandos listos -> ligands_ext/, ligand_list.txt")

# ---------------- receptores ----------------
def read_chain(pdb, chain):
    atoms = []
    for l in open(pdb):
        if l.startswith("ATOM") and l[21] == chain and l[16] in " A":
            atoms.append(l)
    return atoms
def read_het(pdb, chain, resn):
    xyz = []
    for l in open(pdb):
        if l.startswith("HETATM") and l[21] == chain and l[17:20] == resn and l[16] in " A":
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(xyz)
def ca(atoms):
    return {int(l[22:26]): np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) for l in atoms if l[12:16] == " CA "}
def kabsch(P, Q):  # devuelve R,t tal que P@R.T + t ~ Q
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc
def transform(atoms, R, t):
    out = []
    for l in atoms:
        x = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) @ R.T + t
        out.append(f"{l[:30]}{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}{l[54:]}")
    return out
def box_from(xyz):
    c = (xyz.max(0) + xyz.min(0)) / 2; s = xyz.max(0) - xyz.min(0) + 10
    return c, s
def write_rec(name, atoms, c, s):
    os.makedirs("receptors", exist_ok=True)
    pdb = f"receptors/{name}.pdb"; open(pdb, "w").writelines(atoms + ["END\n"])
    subprocess.run(["obabel", pdb, "-O", f"receptors/{name}.pdbqt", "-xr", "-h", "--partialcharge", "gasteiger"],
                   capture_output=True, text=True)
    open(f"receptors/{name}_box.txt", "w").write(
        f"CENTER_X={c[0]:.3f}\nCENTER_Y={c[1]:.3f}\nCENTER_Z={c[2]:.3f}\nSIZE_X={s[0]:.1f}\nSIZE_Y={s[1]:.1f}\nSIZE_Z={s[2]:.1f}\n")
    print(f"{name}: {len(atoms)} atomos, centro {c.round(2)}, tamano {s.round(1)}")

# PfHT1: referencia 6M2L cadena A (caja = F00)
a_2L = read_chain(f"{RAW}/6M2L.pdb", "A"); f00 = read_het(f"{RAW}/6M2L.pdb", "A", "F00")
assert len(f00) >= 20, len(f00)
c1, s1 = box_from(f00); write_rec("6M2L", a_2L, c1, s1)
# 6M20 cadena B (tiene BGC) alineada sobre 6M2L por CA con mismo numero de residuo
a_20 = read_chain(f"{RAW}/6M20.pdb", "B"); cA, cB = ca(a_2L), ca(a_20)
common = sorted(set(cA) & set(cB)); print("6M20-B vs 6M2L-A: CA comunes =", len(common))
R, t = kabsch(np.array([cB[i] for i in common]), np.array([cA[i] for i in common]))
rmsd = np.sqrt(np.mean(np.sum((np.array([cB[i] for i in common]) @ R.T + t - np.array([cA[i] for i in common]))**2, 1)))
print(f"  RMSD CA alineamiento 6M20-B -> 6M2L-A = {rmsd:.2f} A")
write_rec("6M20", transform(a_20, R, t), c1, s1)
# GLUT3: 7CRZ cadena A (caja = F00 = C3361); 4ZW9 alineada sobre 7CRZ
a_7 = read_chain(f"{RAW}/7CRZ.pdb", "A"); f7 = read_het(f"{RAW}/7CRZ.pdb", "A", "F00")
assert len(f7) >= 20, len(f7)
c3, s3 = box_from(f7); write_rec("7CRZ", a_7, c3, s3)
a_4 = read_chain(f"{RAW}/4ZW9.pdb", "A"); c7, c4 = ca(a_7), ca(a_4)
common = sorted(set(c7) & set(c4)); print("4ZW9 vs 7CRZ: CA comunes =", len(common))
R, t = kabsch(np.array([c4[i] for i in common]), np.array([c7[i] for i in common]))
rmsd = np.sqrt(np.mean(np.sum((np.array([c4[i] for i in common]) @ R.T + t - np.array([c7[i] for i in common]))**2, 1)))
print(f"  RMSD CA alineamiento 4ZW9 -> 7CRZ = {rmsd:.2f} A")
write_rec("4ZW9", transform(a_4, R, t), c3, s3)
print("OK")
