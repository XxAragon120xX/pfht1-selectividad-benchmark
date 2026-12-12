# -*- coding: utf-8 -*-
"""Lee salidas_exh128/ y aplica el criterio de 4 ramas de
controles/criterio_exhaustividad.md, que se escribio ANTES de la corrida.

Correr desde la raiz PfHT1_paper:  python controles\rmsd_exh128.py
Necesita rdkit y spyrmsd (estan en el Python de Windows, no en el VM del puente).
"""
import os, numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
from spyrmsd import rmsd as srmsd

B = os.path.dirname(os.path.abspath(__file__))
UMBRAL = 2.5
# puntaje de la pose cristalina minimizada, de la Tabla 4
CRISTAL_MIN = {"7CRZ": -7.586, "6M2L": -5.561}
# diagnostico vigente de la Tabla 4, para leer las ramas 3 y 4 en el sentido
# correcto para cada receptor, como dice controles/criterio_exhaustividad.md:
# en 7CRZ falla el muestreo y en 6M2L la puntuacion, asi que la MISMA rama
# confirma en uno y tumba en el otro.
VIGENTE = {"7CRZ": "muestreo", "6M2L": "puntuacion"}
# RMSD y puntaje vigentes a exh 16, de las Tablas 3 y 4
EXH16 = {"7CRZ": {"m1": [10.05, 8.12, 9.59], "mejor9": 5.39, "dock_m1": -6.822},
         "6M2L": {"m1": [3.93, 3.94, 4.06],  "mejor9": 2.97, "dock_m1": -6.559}}
REF = {"6M2L": "ref/ref_C3361_6M2L.pdb", "7CRZ": "ref/ref_C3361_7CRZ.pdb"}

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
    return [float(l.split()[3]) for l in open(path) if l.startswith("REMARK VINA RESULT")]

def leer(b):
    m = Chem.MolFromPDBBlock(b, removeHs=True, sanitize=False)
    if m is None: return None
    m = Chem.RemoveHs(m, sanitize=False)
    try: Chem.SanitizeMol(m, Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES)
    except Exception: pass
    return m

def a_spy(m):
    c = m.GetConformer()
    co = np.array([[c.GetAtomPosition(i).x, c.GetAtomPosition(i).y, c.GetAtomPosition(i).z]
                   for i in range(m.GetNumAtoms())])
    return co, np.array([a.GetAtomicNum() for a in m.GetAtoms()]), Chem.GetAdjacencyMatrix(m)

def rmsd_sim(md, mr):
    c1, a1, A1 = a_spy(md); c2, a2, A2 = a_spy(mr)
    if len(a1) != len(a2): return None
    return srmsd.symmrmsd(c1, c2, a1, a2, A1, A2, minimize=False)

print("=" * 78)
print("CONTROL DE EXHAUSTIVIDAD 128  -  C3361 alfa, 3 semillas, Vina 1.2.5")
print("criterio congelado en controles/criterio_exhaustividad.md")
print("=" * 78)

for rec in ("7CRZ", "6M2L"):
    mref = leer(open(os.path.join(B, REF[rec])).read())
    print("\n### %s   (exh 16: modo 1 %s A, mejor de 9 %.2f A, dock m1 %.3f)" % (
        rec, "/".join("%.2f" % x for x in EXH16[rec]["m1"]),
        EXH16[rec]["mejor9"], EXH16[rec]["dock_m1"]))
    print("    pose cristalina minimizada: %.3f kcal/mol" % CRISTAL_MIN[rec])
    r_m1, r_todos, s_m1, s_todos = [], [], [], []
    for s in (1, 2, 3):
        f = os.path.join(B, "salidas_exh128", "C3361_alfa_%s_exh128_s%d.pdbqt" % (rec, s))
        if not os.path.exists(f):
            print("    semilla %d: FALTA %s" % (s, f)); continue
        bs, ps = bloques(f), puntajes(f)
        rs = []
        for b in bs:
            md = leer(b)
            rs.append(rmsd_sim(md, mref) if md is not None else None)
        ok = [x for x in rs if x is not None]
        print("    semilla %d: modo1 RMSD %.2f A  puntaje %.3f   |  mejor de %d modos %.2f A" % (
            s, rs[0], ps[0], len(ok), min(ok)))
        print("               RMSD por modo: %s" % " ".join("%.2f" % x for x in ok))
        print("               puntajes     : %s" % " ".join("%.3f" % x for x in ps))
        r_m1.append(rs[0]); r_todos += ok; s_m1.append(ps[0]); s_todos += ps

    if not r_m1: continue
    mejor_rmsd_m1 = min(r_m1); mejor_rmsd_any = min(r_todos)
    mejor_puntaje = min(s_m1)
    print("\n    --- lectura segun el criterio congelado ---")
    if mejor_rmsd_m1 <= UMBRAL:
        rama = ("RAMA 1: recupera la pose en el modo 1 -> el fallo a exh 16 era de "
                "MUESTREO. Diagnostico confirmado y convertido en demostracion.")
    elif mejor_rmsd_any <= UMBRAL:
        rama = ("RAMA 2: la pose aparece en un modo 2-9 pero no en el 1 -> el fallo es de "
                "ORDENAMIENTO, no de muestreo. Reescribir la seccion 3.2 y la Tabla 4.")
    elif mejor_puntaje <= CRISTAL_MIN[rec]:
        # la busqueda halla algo que la funcion prefiere a la pose cristalina
        confirma = (VIGENTE[rec] == "puntuacion")
        rama = ("RAMA 3: no la recupera y el mejor puntaje (%.3f) es igual o mejor que la "
                "cristalina minimizada (%.3f) -> el fallo es de PUNTUACION. %s" % (
                    mejor_puntaje, CRISTAL_MIN[rec],
                    "Es lo que predecia el diagnostico vigente de %s: CONFIRMADO." % rec
                    if confirma else
                    "El diagnostico de MUESTREO de la Tabla 4 CAE para %s." % rec))
    else:
        # la funcion aun preferiria la pose cristalina; la busqueda no llega
        confirma = (VIGENTE[rec] == "muestreo")
        rama = ("RAMA 4: no la recupera y el mejor puntaje (%.3f) es peor que la cristalina "
                "minimizada (%.3f) -> el fallo es de MUESTREO. %s" % (
                    mejor_puntaje, CRISTAL_MIN[rec],
                    "Es lo que predecia el diagnostico vigente de %s: CONFIRMADO, y ademas "
                    "128 no basta, asi que el fallo no se arregla subiendo el esfuerzo 8 "
                    "veces." % rec if confirma else
                    "El diagnostico de PUNTUACION de la Tabla 4 CAE para %s." % rec))
    print("    " + rama)
    print("    (modo 1 mejor RMSD %.2f A | mejor RMSD en cualquier modo %.2f A | "
          "mejor puntaje modo 1 %.3f)" % (mejor_rmsd_m1, mejor_rmsd_any, mejor_puntaje))

print("\n" + "=" * 78)
print("Pegale esta salida a Claude para que escriba la seccion y actualice el RESUMEN.")
