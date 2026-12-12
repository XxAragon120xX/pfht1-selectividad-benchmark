#!/usr/bin/env python3
"""Pone prefijo de conjunto a los compuestos propios para que la colision de
mayusculas no pueda repetirse. Reversible.

    python scripts\\renombrar_prefijos.py --ensayo     # dice que haria, no toca nada
    python scripts\\renombrar_prefijos.py              # lo hace
    python scripts\\renombrar_prefijos.py --revertir   # lo deshace

Por que solo los propios. La colision fue entre `2s` (Huang) y `2S` (propio), que
en Windows son el mismo nombre de archivo. Basta prefijar UN lado para que no pueda
volver a pasar, y prefijar los propios es el lado barato:

  - Los 57 ids de Huang y los 21 ORT se quedan como estan. Renombrarlos obligaria a
    redockear: `run_produccion.py` nombra sus salidas `{ligando}_s{semilla}.pdbqt`,
    asi que al cambiar el nombre del ligando no encontraria las 2340 salidas que ya
    existen y las volveria a calcular.
  - Los seis propios (A1, A2, A10, 2S, D01, Z5) ya no entran en este paper: sus
    puntajes salieron del deposito el 11 dic. Sus `.pdbqt` se conservan en local,
    renombrados, porque el modo --conjunto-publicado de
    figura_sesgo_y_resolucion.py cuenta sus atomos pesados desde el archivo.

Que hace:
  1. `ligands_ext/X.pdbqt` y `.sdf` -> `P_X.*` para los seis propios.
  2. Quita los seis ids de `ligand_list.txt`, porque no son de este trabajo. La lista
     pasa de 64 a 58 entradas y queda sin duplicados por mayusculas.
  3. Deja el id `2s` de Huang en la lista apuntando a `H_2s.pdbqt` mediante el mapa
     de alias de `run_produccion.py`, si ese archivo ya existe
     (lo crea `produccion/run_2s_huang.py`).
  4. Corre `chequeo_integridad.py` al final y dice si quedo limpio.

No toca ningun CSV de puntajes ni ninguna salida de docking.
"""
import os
import shutil
import sys

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
LIGDIR = os.path.join(RAIZ, "docking_local", "ligands_ext")
LISTA = os.path.join(RAIZ, "docking_local", "ligand_list.txt")
BAK_LISTA = LISTA + ".bak_antes_prefijos"

PROPIOS = ["A1", "A2", "A10", "2S", "D01", "Z5"]
EXTS = [".pdbqt", ".sdf"]

ensayo = "--ensayo" in sys.argv
revertir = "--revertir" in sys.argv


def di(*a):
    print(" ".join(str(x) for x in a))


def mover(orig, dest):
    if ensayo:
        di("   [ensayo] %s -> %s" % (os.path.basename(orig), os.path.basename(dest)))
        return 0
    if os.path.exists(dest):
        di("   ya existe, no se sobrescribe: %s" % os.path.basename(dest))
        return 0
    os.rename(orig, dest)
    di("   %s -> %s" % (os.path.basename(orig), os.path.basename(dest)))
    return 1


di("=" * 72)
di("PREFIJO DE CONJUNTO EN LOS COMPUESTOS PROPIOS" + ("  [REVERTIR]" if revertir else ""))
di("=" * 72)

# ---------------------------------------------------------------- 1. archivos
di("\n1. archivos en ligands_ext")
n = 0
for lid in PROPIOS:
    for e in EXTS:
        viejo = os.path.join(LIGDIR, lid + e)
        nuevo = os.path.join(LIGDIR, "P_" + lid + e)
        if revertir:
            if os.path.exists(nuevo):
                n += mover(nuevo, viejo)
        else:
            if os.path.exists(viejo):
                n += mover(viejo, nuevo)
if n == 0 and not ensayo:
    di("   nada que mover")

# ---------------------------------------------------------------- 2. lista
di("\n2. ligand_list.txt")
if revertir:
    if os.path.exists(BAK_LISTA):
        if not ensayo:
            shutil.copyfile(BAK_LISTA, LISTA)
        di("   restaurada desde %s" % os.path.basename(BAK_LISTA))
    else:
        di("   no hay respaldo que restaurar: dejala como esta")
else:
    ids = [l.strip() for l in open(LISTA) if l.strip()]
    quedan = [i for i in ids if i not in PROPIOS]
    fuera = [i for i in ids if i in PROPIOS]
    di("   entradas: %d -> %d   (fuera: %s)" % (len(ids), len(quedan), fuera or "ninguna"))
    if not ensayo and fuera:
        if not os.path.exists(BAK_LISTA):
            shutil.copyfile(LISTA, BAK_LISTA)
            di("   respaldo: %s" % os.path.basename(BAK_LISTA))
        open(LISTA, "w", newline="\n").write("\n".join(quedan) + "\n")
        di("   reescrita")
    elif not fuera:
        di("   ya estaba sin los propios")

# ---------------------------------------------------------------- 3. el 2s
di("\n3. el id 2s de Huang")
h2s = os.path.join(LIGDIR, "H_2s.pdbqt")
plano = os.path.join(LIGDIR, "2s.pdbqt")
if os.path.exists(h2s):
    di("   H_2s.pdbqt existe: run_produccion.py lo resuelve por el mapa de alias")
elif os.path.exists(plano):
    di("   2s.pdbqt existe sin prefijo: no hace falta alias")
else:
    di("   AUN NO EXISTE. Corre primero:  python produccion\\run_2s_huang.py")
    di("   Hasta entonces el id 2s de la lista no tiene archivo y el chequeo lo dira.")

# ---------------------------------------------------------------- 4. chequeo
di("\n4. chequeo de integridad")
sys.path.insert(0, AQUI)
if ensayo:
    di("   [ensayo] no se corre")
else:
    from chequeo_integridad import chequear
    fallos = chequear(duro=False, verboso=True)
    di("")
    if not fallos:
        di("LIMPIO. run_produccion.py ya puede arrancar sin --sin-chequeo.")
    else:
        di("Quedan %d fallos. Si el unico es el id 2s sin archivo, corre "
           "run_2s_huang.py y vuelve a pasar este chequeo." % len(fallos))
di("=" * 72)
