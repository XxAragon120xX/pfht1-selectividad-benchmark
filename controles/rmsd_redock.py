#!/usr/bin/env python3
"""RMSD con correccion de simetria entre las poses de un redocking y la pose
cristalografica de referencia.

Uso:  python3 rmsd_redock.py pose_dockeada.pdbqt ref/ref_XXX.pdb "SMILES"

Imprime el RMSD de cada modo y marca el mejor. El criterio de la
pre-especificacion es 2.5 A sobre el modo 1.
"""
import sys, subprocess, tempfile, os
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

dock_f, ref_f, smiles = sys.argv[1], sys.argv[2], sys.argv[3]
templ = Chem.MolFromSmiles(smiles)
if templ is None: sys.exit("SMILES plantilla invalido")

def load(path, fmt):
    """convierte a PDB con obabel si hace falta y asigna ordenes de enlace"""
    if fmt != "pdb":
        tmp = tempfile.mktemp(suffix=".pdb")
        subprocess.run(["obabel", path, "-O", tmp], capture_output=True)
        path = tmp
    out = []
    for m in Chem.MultithreadedSDMolSupplier if False else [None]:
        pass
    supp = Chem.MolFromPDBFile(path, removeHs=True, sanitize=False)
    # un PDB multi-modelo hay que partirlo
    blocks, cur = [], []
    for l in open(path):
        if l.startswith("MODEL"): cur = []
        elif l.startswith("ENDMDL"): blocks.append("".join(cur)); cur = []
        elif l.startswith(("ATOM", "HETATM")): cur.append(l)
    if not blocks and cur: blocks = ["".join(cur)]
    for b in blocks:
        m = Chem.MolFromPDBBlock(b, removeHs=True, sanitize=False)
        if m is not None: out.append(m)
    return out

ref_list = load(ref_f, "pdb")
dock_list = load(dock_f, os.path.splitext(dock_f)[1][1:])
if not ref_list: sys.exit("no se pudo leer la referencia")
print(f"referencia: {ref_list[0].GetNumAtoms()} atomos pesados")
print(f"poses dockeadas: {len(dock_list)}")

def fix(m):
    try: return AllChem.AssignBondOrdersFromTemplate(templ, m)
    except Exception: return None

ref = fix(ref_list[0])
if ref is None: sys.exit("la plantilla SMILES no corresponde a la referencia")

best = (999, None)
for i, d in enumerate(dock_list, 1):
    dm = fix(d)
    if dm is None:
        print(f"  modo {i}: no se pudo asignar la plantilla"); continue
    r = rdMolAlign.CalcRMS(dm, ref)      # sin realinear: compara en el sitio
    print(f"  modo {i}: RMSD = {r:.2f} A")
    if r < best[0]: best = (r, i)
print(f"\nmejor modo: {best[1]}  RMSD = {best[0]:.2f} A")
m1 = [x for x in (fix(dock_list[0]),) if x]
if m1:
    print(f"RMSD del modo 1 (el que se reporta): {rdMolAlign.CalcRMS(m1[0], ref):.2f} A")
    print("criterio de la pre-especificacion: <= 2.5 A")
