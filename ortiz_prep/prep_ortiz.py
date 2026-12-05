#!/usr/bin/env python3
"""Prepara los 21 ligandos de Ortiz 2015 con EXACTAMENTE el mismo protocolo
que prep_ext.py: RDKit ETKDGv3 (seed 42) -> MMFF (UFF de respaldo) -> obabel
gasteiger, SIN -p 7.4."""
import csv, os, subprocess, sys
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

OUT = "ligands_ortiz"
os.makedirs(OUT, exist_ok=True)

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
        ff = "MMFF"
    except Exception:
        AllChem.UFFOptimizeMolecule(mol, maxIters=5000); ff = "UFF"
    mol.SetProp("_Name", name)
    sdf = f"{outdir}/{name}.sdf"
    with Chem.SDWriter(sdf) as w: w.write(mol)
    r = subprocess.run(["obabel", sdf, "-O", f"{outdir}/{name}.pdbqt",
                        "--partialcharge", "gasteiger"], capture_output=True, text=True)
    ok = os.path.exists(f"{outdir}/{name}.pdbqt") and os.path.getsize(f"{outdir}/{name}.pdbqt") > 0
    if not ok: print("[ERROR] obabel", name, r.stderr[:200])
    return ok, ff

rows = list(csv.DictReader(open(sys.argv[1])))
ids = []
print(f"{'id':5s} {'codigo':14s} {'FF':5s} {'HAC':>4s} {'logP':>6s}  basico?")
for row in rows:
    name = "ORT" + row["id"]
    ok, ff = prep_lig(name, row["smiles"], OUT)
    if not ok: continue
    ids.append(name)
    m = Chem.MolFromSmiles(row["smiles"])
    # centros basicos fuertes (aminas alifaticas terciarias/secundarias no amidicas, no sulfonamidas)
    patt = Chem.MolFromSmarts("[NX3;H0,H1,H2;!$(N[#6]=[O,S,N]);!$(N[S](=O)=O);!$(Na);!$(N#*);!$([N+])]")
    bas = [a for a in m.GetSubstructMatches(patt)]
    bas = [i for (i,) in bas if not m.GetAtomWithIdx(i).GetIsAromatic()]
    print(f"{row['id']:5s} {row['code']:14s} {ff:5s} {m.GetNumHeavyAtoms():4d} "
          f"{Descriptors.MolLogP(m):6.2f}  {'SI -> ' + ','.join(map(str,bas)) if bas else 'no'}")
open("ligand_list_ortiz.txt","w").write("\n".join(ids)+"\n")
print(f"\n{len(ids)}/{len(rows)} ligandos listos en {OUT}/")
