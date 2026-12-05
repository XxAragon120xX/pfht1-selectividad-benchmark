# -*- coding: utf-8 -*-
"""Para cada redocking de C3361: RMSD con correccion de simetria de LOS 9 MODOS
y el puntaje de cada uno. Separa fallo de muestreo de fallo de puntuacion.

Si la pose cristalina aparece entre los 9 pero no es la primera -> falla el scoring.
Si no aparece en ninguno                                        -> falla el muestreo.
"""
import os, glob, numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
from spyrmsd import rmsd as srmsd
from spyrmsd.molecule import Molecule

B = os.path.dirname(os.path.abspath(__file__))

def bloques(path):
    out, cur = [], []
    for l in open(path):
        if l.startswith("MODEL"): cur = []
        elif l.startswith("ENDMDL"):
            if cur: out.append("".join(cur))
            cur = []
        elif l.startswith(("ATOM", "HETATM")): cur.append(l)
    if not out and cur: out.append("".join(cur))
    return out

def puntajes(path):
    s = []
    for l in open(path):
        if l.startswith("REMARK VINA RESULT"):
            s.append(float(l.split()[3]))
    return s

def leer(b, quitar_h=True):
    m = Chem.MolFromPDBBlock(b, removeHs=quitar_h, sanitize=False)
    if m is None: return None
    m = Chem.RemoveHs(m, sanitize=False)
    try: Chem.SanitizeMol(m, Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES)
    except Exception: pass
    return m

def a_spy(m):
    conf = m.GetConformer()
    coords = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y,
                        conf.GetAtomPosition(i).z] for i in range(m.GetNumAtoms())])
    anum = np.array([a.GetAtomicNum() for a in m.GetAtoms()])
    A = Chem.GetAdjacencyMatrix(m)
    return coords, anum, A

def rmsd_sim(mdock, mref):
    c1, a1, A1 = a_spy(mdock); c2, a2, A2 = a_spy(mref)
    if len(a1) != len(a2): return None
    return srmsd.symmrmsd(c1, c2, a1, a2, A1, A2, minimize=False)

REF = {"6M2L": "ref/ref_C3361_6M2L.pdb", "7CRZ": "ref/ref_C3361_7CRZ.pdb"}
print("=" * 78)
print("RMSD DE LOS 9 MODOS CONTRA LA POSE CRISTALOGRAFICA")
print("=" * 78)
resumen = []
for rec in ("6M2L", "7CRZ"):
    mref = leer(open(os.path.join(B, REF[rec])).read())
    print(f"\n### {rec}   (referencia: {mref.GetNumAtoms()} atomos pesados)")
    for s in (1, 2, 3):
        f = os.path.join(B, "salidas", f"redock_C3361_{rec}_s{s}.pdbqt")
        if not os.path.exists(f): print(f"  falta {f}"); continue
        sc = puntajes(f); bl = bloques(f)
        fila = []
        for i, b in enumerate(bl, 1):
            md = leer(b)
            r = rmsd_sim(md, mref) if md is not None else None
            fila.append((i, r, sc[i-1] if i-1 < len(sc) else None))
        ok = [x for x in fila if x[1] is not None]
        mejor = min(ok, key=lambda x: x[1]) if ok else None
        print(f"  semilla {s}: " + "  ".join(
            f"m{i}:{r:.2f}/{v:.2f}" if r is not None else f"m{i}:--" for i, r, v in fila))
        if mejor:
            m1 = fila[0]
            print(f"     modo 1: RMSD {m1[1]:.2f} A, puntaje {m1[2]:.2f}  |  "
                  f"mejor RMSD: modo {mejor[0]} = {mejor[1]:.2f} A, puntaje {mejor[2]:.2f}")
            resumen.append((rec, s, m1[1], m1[2], mejor[0], mejor[1], mejor[2]))

print("\n" + "=" * 78)
print("VEREDICTO  (criterio de la pre-especificacion: 2.5 A)")
print("=" * 78)
print(f"{'rec':6s}{'sem':5s}{'RMSD m1':>9s}{'punt m1':>9s}{'mejor':>7s}{'RMSD':>8s}{'punt':>8s}  diagnostico")
for rec, s, r1, v1, bi, br, bv in resumen:
    if br <= 2.5 and bi != 1:
        d = "la pose correcta SI se muestreo -> falla la PUNTUACION"
    elif br <= 2.5:
        d = "modo 1 correcto"
    else:
        d = "la pose correcta NO aparece en 9 modos -> falla el MUESTREO"
    print(f"{rec:6s}{s:<5d}{r1:9.2f}{v1:9.2f}{bi:7d}{br:8.2f}{bv:8.2f}  {d}")
