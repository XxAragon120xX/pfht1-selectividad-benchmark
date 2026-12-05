#!/usr/bin/env python3
"""Convierte poses .pdbqt a .sdf CON ordenes de enlace correctos, usando el
SMILES del ligando como plantilla. Sin esto, PoseBusters da falsos negativos en
todas las comprobaciones de consistencia quimica."""
import sys, subprocess, tempfile, os
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger; RDLogger.DisableLog('rdApp.*')

def poses_from_pdbqt(path):
    """devuelve los bloques PDB de cada modo, sin hidrogenos"""
    tmp = tempfile.mktemp(suffix=".pdb")
    subprocess.run(["obabel", path, "-O", tmp], capture_output=True)
    bloques, cur = [], []
    for l in open(tmp):
        if l.startswith("MODEL"): cur = []
        elif l.startswith("ENDMDL"): bloques.append("".join(cur)); cur = []
        elif l.startswith(("ATOM", "HETATM")): cur.append(l)
    if cur and not bloques: bloques = ["".join(cur)]
    os.unlink(tmp)
    return bloques

def pose_to_mol(bloque, smiles):
    """asigna ordenes de enlace de la plantilla a la pose"""
    plantilla = Chem.RemoveHs(Chem.MolFromSmiles(smiles))
    pose = Chem.MolFromPDBBlock(bloque, removeHs=True, sanitize=False)
    if pose is None: return None, "no se pudo leer la pose"
    pose = Chem.RemoveHs(pose, sanitize=False)
    if pose.GetNumAtoms() != plantilla.GetNumAtoms():
        return None, f"atomos pesados {pose.GetNumAtoms()} vs plantilla {plantilla.GetNumAtoms()}"
    try:
        m = AllChem.AssignBondOrdersFromTemplate(plantilla, pose)
    except Exception as e:
        return None, f"plantilla no encaja: {type(e).__name__}"
    try:
        Chem.AssignStereochemistryFrom3D(m)
        Chem.SanitizeMol(m)
    except Exception as e:
        return None, f"sanitize: {type(e).__name__}"
    return m, "ok"

def convertir(pdbqt, smiles, salida, solo_modo1=True):
    bl = poses_from_pdbqt(pdbqt)
    if solo_modo1: bl = bl[:1]
    ok = 0
    w = Chem.SDWriter(salida)
    for i, b in enumerate(bl, 1):
        m, msg = pose_to_mol(b, smiles)
        if m is None:
            print(f"    modo {i}: {msg}"); continue
        m.SetProp("_Name", f"{os.path.basename(pdbqt)[:-6]}_modo{i}")
        w.write(m); ok += 1
    w.close()
    return ok, len(bl)

if __name__ == "__main__":
    pdbqt, smiles, salida = sys.argv[1], sys.argv[2], sys.argv[3]
    ok, tot = convertir(pdbqt, smiles, salida)
    print(f"{os.path.basename(pdbqt)}: {ok}/{tot} poses convertidas -> {salida}")
