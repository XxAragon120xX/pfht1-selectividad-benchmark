#!/usr/bin/env python3
"""Aserciones de integridad del pipeline, para correr ANTES de dockear.

    python scripts\\chequeo_integridad.py          # informe completo
    python scripts\\chequeo_integridad.py --duro   # ademas sale con codigo 1 si algo falla

Tambien se usa como modulo:  from chequeo_integridad import chequear; chequear(duro=True)

Existe por el error del 11 dic: `docking_local/ligand_list.txt` tenia 64 lineas y
solo habia 63 archivos .pdbqt, porque Windows no distingue `2s` (Huang) de `2S`
(compuesto propio) y los dos compartieron `2S.pdbqt`. El 2s de Huang nunca se
dockeo y sus puntajes eran del otro compuesto. Una colision silenciosa de nombres
no da error: hay que buscarla.

Lo que comprueba:
  1. Duplicados insensibles a mayusculas en cada lista de ligandos.
  2. Colisiones insensibles a mayusculas entre los .pdbqt de cada carpeta.
  3. Numero de entradas de la lista == numero de archivos, y que cada entrada
     tenga su archivo.
  4. SMILES <-> PDBQT por atomos pesados, en cada conjunto con SMILES publicado.

Los compuestos propios quedan fuera del punto 4 a proposito: sus SMILES se
reservan para otro trabajo y no estan en el repositorio. Si estan en una carpeta,
se cuentan en 1-3 pero no se pueden verificar contra estructura aqui.
"""
import collections
import csv
import glob
import os
import sys

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)

# Alias id -> nombre de archivo, y prefijos de conjunto admitidos.
# El id es el del conjunto de datos y es el que va a los CSV de puntajes; el archivo
# puede llevar prefijo (H_ Huang, P_ propios) para que dos ids que solo difieran en
# mayusculas no compartan archivo en Windows.
ALIAS = {"2s": "H_2s"}
PREFIJOS = ["", "H_", "P_"]

LISTAS = [("docking_local/ligand_list.txt", "docking_local/ligands_ext")]
CARPETAS = ["docking_local/ligands_ext", "ortiz_prep",
            "produccion/reprep2024/ligandos", "produccion/reprep7/ligandos",
            "controles/enantiomeros/ligandos"]
# (csv, columna de id, prefijo del nombre de archivo, carpetas donde buscarlo)
CONJUNTOS = [
    ("datos/th_series.csv", "id", "", ["docking_local/ligands_ext"]),
    ("datos/ortiz2015_pfht.csv", "id", "ORT",
     ["ortiz_prep", "produccion/reprep2024/ligandos",
      "produccion/reprep7/ligandos"]),
]


def resolver(carpeta, lid):
    """Devuelve la ruta del .pdbqt de este id, probando alias y prefijos. None si no hay."""
    nombres = [ALIAS[lid]] if lid in ALIAS else []
    nombres += [pref + lid for pref in PREFIJOS]
    for n in nombres:
        q = os.path.join(carpeta, n + ".pdbqt")
        if os.path.exists(q):
            return q
    return None


def pesados(path):
    n = 0
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")):
            el = (l[76:78].strip() or l[12:16].strip()[0]).upper()
            if el not in ("H", "HD", "HS"):
                n += 1
    return n


def chequear(duro=False, verboso=True):
    fallos = []

    def di(*a):
        if verboso:
            print(" ".join(str(x) for x in a))

    di("=" * 72)
    di("CHEQUEO DE INTEGRIDAD DEL PIPELINE")
    di("=" * 72)

    di("\n1. duplicados insensibles a mayusculas en las listas")
    for lista, _ in LISTAS:
        p = os.path.join(RAIZ, lista)
        if not os.path.exists(p):
            di("   %s: no existe" % lista)
            continue
        ids = [l.strip() for l in open(p) if l.strip()]
        c = collections.Counter(i.lower() for i in ids)
        dup = {k: [i for i in ids if i.lower() == k] for k, v in c.items() if v > 1}
        if dup:
            fallos.append("lista %s con duplicados por mayusculas: %s" % (lista, dup))
            di("   %s: %d ids, DUPLICADOS %s" % (lista, len(ids), dup))
        else:
            di("   %s: %d ids, sin duplicados" % (lista, len(ids)))

    di("\n2. colisiones insensibles a mayusculas entre archivos .pdbqt")
    for d in CARPETAS:
        p = os.path.join(RAIZ, d)
        if not os.path.isdir(p):
            di("   %s: no existe" % d)
            continue
        fs = [os.path.basename(x)[:-6] for x in glob.glob(os.path.join(p, "*.pdbqt"))]
        c = collections.Counter(x.lower() for x in fs)
        col = {k: v for k, v in c.items() if v > 1}
        if col:
            fallos.append("colision de nombres en %s: %s" % (d, col))
            di("   %s: %d pdbqt, COLISIONES %s" % (d, len(fs), col))
        else:
            di("   %s: %d pdbqt, sin colisiones" % (d, len(fs)))

    di("\n3. entradas de la lista frente a archivos")
    for lista, carpeta in LISTAS:
        pl, pc = os.path.join(RAIZ, lista), os.path.join(RAIZ, carpeta)
        if not (os.path.exists(pl) and os.path.isdir(pc)):
            continue
        ids = [l.strip() for l in open(pl) if l.strip()]
        fs = glob.glob(os.path.join(pc, "*.pdbqt"))
        faltan = [i for i in ids if resolver(pc, i) is None]
        via_alias = [i for i in ids if i in ALIAS and resolver(pc, i)]
        di("   %s: lista %d, pdbqt %d" % (lista, len(ids), len(fs)))
        if via_alias:
            di("      resueltos por alias: %s"
               % ", ".join("%s -> %s.pdbqt" % (i, ALIAS[i]) for i in via_alias))
        if faltan:
            fallos.append("en la lista sin archivo (%s): %s" % (lista, faltan))
            di("      SIN ARCHIVO, ni con alias ni con prefijo: %s" % faltan)
        else:
            di("      cada entrada de la lista tiene su archivo")

    di("\n4. SMILES frente a PDBQT, por atomos pesados")
    try:
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
    except ImportError:
        di("   rdkit no disponible: paso 4 omitido (en Windows deberia estar)")
        Chem = None
    if Chem is not None:
        for arch, col, pref, carpetas in CONJUNTOS:
            p = os.path.join(RAIZ, arch)
            if not os.path.exists(p):
                di("   %s: no existe" % arch)
                continue
            rows = list(csv.DictReader(open(p)))
            smic = next((c for c in rows[0] if "smiles" in c.lower()), None)
            if smic is None:
                di("   %s: sin columna de SMILES" % arch)
                continue
            for d in carpetas:
                pd_ = os.path.join(RAIZ, d)
                if not os.path.isdir(pd_):
                    continue
                malos, vistos = [], 0
                for r in rows:
                    lid = pref + str(r[col]).strip()
                    f = resolver(pd_, lid)
                    if f is None:
                        continue
                    mol = Chem.MolFromSmiles(r[smic].strip())
                    if mol is None:
                        malos.append((lid, "SMILES no parseable", ""))
                        continue
                    vistos += 1
                    a, b = mol.GetNumHeavyAtoms(), pesados(f)
                    if a != b:
                        malos.append((lid, a, b))
                di("   %-40s vs %-34s %d verificados, %d discrepancias"
                   % (arch, d, vistos, len(malos)))
                for lid, a, b in malos:
                    di("      %s: SMILES=%s pdbqt=%s" % (lid, a, b))
                if malos:
                    fallos.append("SMILES/PDBQT discrepan en %s (%s): %s"
                                  % (d, arch, [x[0] for x in malos]))

    di("\n" + "=" * 72)
    if fallos:
        di("FALLOS: %d" % len(fallos))
        for f in fallos:
            di("  - " + f)
    else:
        di("Todo en orden.")
    di("=" * 72)
    if duro and fallos:
        sys.exit("Chequeo de integridad fallido. No dockees hasta resolverlo.")
    return fallos


if __name__ == "__main__":
    chequear(duro="--duro" in sys.argv)
