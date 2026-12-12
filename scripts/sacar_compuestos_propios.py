#!/usr/bin/env python3
"""Saca los compuestos propios de todo lo que va al repositorio publico.

Los seis: A1, A2, A10, 2S, D01, Z5. Se reservan para otro trabajo y no son
parte de este paper: nunca entraron en ninguno de los dos conjuntos de
analisis (el conjunto limpio de Huang, n = 56, ya los excluia).

NO TOCA GIT. Solo reescribe archivos, con respaldo .bak_antes_sacar_propios.
Los comandos de git van aparte, en PowerShell.

    python scripts\\sacar_compuestos_propios.py --simular   <- no escribe, informa
    python scripts\\sacar_compuestos_propios.py             <- aplica

Hace cuatro cosas:

1. REDACTA scripts/prep_ext.py: borra el diccionario con los seis SMILES y deja
   una nota. No borra el archivo, porque es el script que preparo la serie de
   Huang y la seccion de disponibilidad del manuscrito promete los scripts de
   preparacion. Con el diccionario vacio el bucle que lo recorre no hace nada.
2. REDACTA scripts/analyze_ext.py: deja la lista MINE vacia. Las dos lineas que
   la usan siguen funcionando.
3. Quita sus filas de las cuatro tablas de resultados/ (estudio anterior) y de
   rescore_vinardo.csv.
4. Quita sus filas de produccion/puntajes_largo.csv y puntajes_largo_antes_swap.csv.
   Incluye las filas etiquetadas `2s`: por la colision de mayusculas de Windows
   esas filas son del compuesto propio 2S, no del 2s de Huang
   (CORRECCION_HUANG.md 1.1). Quitarlas no cambia ninguna cifra publicada,
   porque el conjunto limpio ya las excluia.
"""
import csv, io, os, shutil, sys

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
simular = "--simular" in sys.argv
SUF = ".bak_antes_sacar_propios"

PROPIOS_PUNTAJES = {"A1", "A2", "A10", "D01", "Z5", "2s"}
PROPIOS_RESULTADOS = {"A1", "A2", "A10", "D01", "Z5", "2S"}
NOTA = ('# Los compuestos propios que esta serie incluia se reservan para otro\n'
        '# trabajo sin publicar y sus estructuras no se depositan. El diccionario\n'
        '# queda vacio a proposito: el bucle que lo recorre simplemente no itera.\n'
        'MINE = {}\n')

def respaldo(f):
    if not simular:
        shutil.copy2(f, f + SUF)

print("=" * 76)
print("SACAR COMPUESTOS PROPIOS%s" % ("   (SIMULACION, no escribe)" if simular else ""))
print("=" * 76)

# --- 1. prep_ext.py
f = os.path.join(RAIZ, "scripts", "prep_ext.py")
t = io.open(f, encoding="utf-8").read()
i, j = t.find("MINE = {"), t.find("}\n", t.find("MINE = {"))
if i < 0 or j < 0:
    print("  prep_ext.py: no encuentro el diccionario MINE (ya redactado?)")
else:
    quitados = t[i:j].count('":') + t[i:j].count('":  ')
    print("  scripts/prep_ext.py        -> diccionario MINE borrado (%d SMILES)"
          % len([l for l in t[i:j].splitlines()[1:] if '"' in l]))
    respaldo(f)
    if not simular:
        io.open(f, "w", encoding="utf-8").write(t[:i] + NOTA + t[j + 2:])

# --- 2. analyze_ext.py
f = os.path.join(RAIZ, "scripts", "analyze_ext.py")
t = io.open(f, encoding="utf-8").read()
viejo = 'MINE = ["A1", "A2", "A10", "2S", "D01", "Z5"]'
if viejo not in t:
    print("  analyze_ext.py: lista MINE no encontrada (ya redactada?)")
else:
    print("  scripts/analyze_ext.py     -> lista MINE vaciada")
    respaldo(f)
    if not simular:
        io.open(f, "w", encoding="utf-8").write(t.replace(
            viejo,
            "# Compuestos propios retirados: se reservan para otro trabajo.\nMINE = []"))

# --- 3 y 4. tablas
TABLAS = [("resultados/scores_all.csv", PROPIOS_RESULTADOS),
          ("resultados/selectivity_table.csv", PROPIOS_RESULTADOS),
          ("resultados/rescore_vinardo.csv", PROPIOS_RESULTADOS),
          ("resultados/vinardo_scores_all.csv", PROPIOS_RESULTADOS),
          ("resultados/vinardo_selectivity_table.csv", PROPIOS_RESULTADOS),
          ("produccion/puntajes_largo.csv", PROPIOS_PUNTAJES),
          ("produccion/puntajes_largo_antes_swap.csv", PROPIOS_PUNTAJES)]

for rel, fuera in TABLAS:
    f = os.path.join(RAIZ, rel)
    if not os.path.exists(f):
        print("  %-44s FALTA, se salta" % rel); continue
    with io.open(f, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh); campos = rd.fieldnames; filas = list(rd)
    col = "ligando" if "ligando" in campos else "id"
    quedan = [x for x in filas if x[col] not in fuera]
    n = len(filas) - len(quedan)
    print("  %-44s %5d -> %5d filas (-%d)" % (rel, len(filas), len(quedan), n))
    if n == 0:
        print("      (ninguna fila propia; nada que hacer)"); continue
    respaldo(f)
    if not simular:
        with io.open(f, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=campos); w.writeheader(); w.writerows(quedan)

print("\nQueda fuera de este script, a decidir aparte:")
print("   - scripts/armar_manuscrito_selectividad.py: rastreado y publico, lleva")
print("     dentro el texto del manuscrito v1. No lleva compuestos. git rm --cached.")
print("   - chequeos_docking.md y preespecificacion_v1.1.md mencionan D01 por")
print("     nombre, sin estructura. Probablemente se pueden dejar.")
print("\nY recordar: quitar de HEAD no lo quita de la historia ya empujada.")
