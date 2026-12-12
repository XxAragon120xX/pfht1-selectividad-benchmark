# -*- coding: utf-8 -*-
"""Genera la tabla canonica de puntajes: una sola fila por corrida, 2370 filas.

Decision del 12 dic 2026: el deposito publico lleva UNA tabla, no dos. El
manuscrito dice "the deposited score table (2,370 runs)" y quien la descargue
debe contar 2370.

NO sobrescribe nada. Lee dos fuentes inmutables y escribe una tercera:

  produccion/puntajes_largo.csv      2340 filas, 78 ligandos   lote 'production'
  produccion/puntajes_2s_huang.csv     30 filas, el 2s          lote 'recovered_2s'
                                   -> produccion/puntajes_canonica.csv

El SHA-256 de las dos fuentes y de la salida se imprime y se escribe en
produccion/puntajes_canonica.sha256, para que el CHANGELOG pueda citarlo.

Las 30 filas que antes estaban mal etiquetadas como `2s` son del compuesto propio
2S, que se reserva para otro trabajo: NO entran aqui. Si existe el respaldo
local, se copian a un archivo de auditoria que queda fuera del repositorio.

Correr desde la raiz del proyecto:
    python scripts\\tabla_canonica.py
"""
import csv, hashlib, io, os, subprocess, sys
from collections import Counter

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = lambda *a: os.path.join(RAIZ, *a)

FUENTE_PROD = P("produccion", "puntajes_largo.csv")
FUENTE_2S = P("produccion", "puntajes_2s_huang.csv")
SALIDA = P("produccion", "puntajes_canonica.csv")
SUMAS = P("produccion", "puntajes_canonica.sha256")
RESPALDO = P("produccion", "puntajes_largo.csv.bak_antes_sacar_propios")
AUDITORIA = P("produccion", "auditoria_filas_2S_propio.csv")

# Parametros congelados en la pre-especificacion 1.1
EXHAUSTIVIDAD = "16"
PREP_ID = "prep0"          # preparacion de produccion; reprep7/reprep2024 van aparte
ORTIZ = {"ORT%d" % i for i in range(1, 22)}
REFERENCIA = {"C3361"}
RECEPTORES = {"6M2L", "6M20", "6THA", "7CRZ", "4ZW9"}
FUNCIONES = {"vina", "vinardo"}
SEMILLAS = {"1", "2", "3"}
# El lote del 2s si tiene fecha documentada (produccion/log_2s_huang.txt).
# El de produccion NO: nunca se registro la fecha por corrida, y la fecha de
# modificacion del csv es del 11 dic, cuando se le quitaron los propios, no de
# cuando se corrio. Se deja vacia antes que inventarla; la ventana de las fases
# esta en la Tabla 1 del manuscrito.
FECHA = {"production": "", "recovered_2s": "2026-12-11"}

CAMPOS = ["ligand_id", "set", "receptor", "function", "seed", "exhaustiveness",
          "prep_id", "batch", "score_mode1", "batch_date", "commit"]


def muere(m):
    print("ABORTA:", m)
    sys.exit(1)


def sha256(ruta):
    h = hashlib.sha256()
    with open(ruta, "rb") as f:
        for b in iter(lambda: f.read(65536), b""):
            h.update(b)
    return h.hexdigest()


def conjunto(lid):
    if lid in ORTIZ:
        return "primary"
    if lid in REFERENCIA:
        return "reference"
    return "secondary"


def lee(ruta, lote, commit):
    if not os.path.exists(ruta):
        muere("no existe %s" % os.path.relpath(ruta, RAIZ))
    filas = []
    with io.open(ruta, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            lid = r["ligando"].strip()
            filas.append({
                "ligand_id": lid,
                "set": conjunto(lid),
                "receptor": r["receptor"].strip(),
                "function": r["funcion"].strip(),
                "seed": r["semilla"].strip(),
                "exhaustiveness": EXHAUSTIVIDAD,
                "prep_id": PREP_ID,
                "batch": lote,
                "score_mode1": r["score"].strip(),
                "batch_date": FECHA[lote],
                "commit": commit,
            })
    return filas


try:
    COMMIT = subprocess.check_output(
        ["git", "rev-parse", "--short", "HEAD"], cwd=RAIZ).decode().strip()
except Exception:
    COMMIT = ""

print("TABLA CANONICA DE PUNTAJES")
print("=" * 70)
for ruta in (FUENTE_PROD, FUENTE_2S):
    print("  fuente  %-34s %s" % (os.path.relpath(ruta, RAIZ), sha256(ruta)))

filas = lee(FUENTE_PROD, "production", COMMIT) + lee(FUENTE_2S, "recovered_2s", COMMIT)

# --- guardias: si alguna falla, no se escribe nada
if len(filas) != 2370:
    muere("%d filas, se esperaban 2370" % len(filas))

ids = sorted({f["ligand_id"] for f in filas})
if len(ids) != 79:
    muere("%d ligandos, se esperaban 79" % len(ids))

propios = {"A1", "A2", "A10", "2S", "D01", "Z5"} & set(ids)
if propios:
    muere("los compuestos reservados estan en la tabla: %s" % sorted(propios))

por_conjunto = Counter(conjunto(i) for i in ids)
if por_conjunto != Counter(primary=21, secondary=57, reference=1):
    muere("composicion de conjuntos inesperada: %r" % dict(por_conjunto))

claves = Counter((f["ligand_id"], f["receptor"], f["function"], f["seed"]) for f in filas)
dup = [k for k, n in claves.items() if n > 1]
if dup:
    muere("%d combinaciones duplicadas, p.ej. %r" % (len(dup), dup[0]))

for lid in ids:
    sub = [f for f in filas if f["ligand_id"] == lid]
    if len(sub) != 30:
        muere("%s tiene %d corridas, se esperaban 30" % (lid, len(sub)))
    if {f["receptor"] for f in sub} != RECEPTORES:
        muere("%s no cubre los cinco receptores" % lid)
    if {f["function"] for f in sub} != FUNCIONES:
        muere("%s no cubre las dos funciones" % lid)
    if {f["seed"] for f in sub} != SEMILLAS:
        muere("%s no cubre las tres semillas" % lid)

for f in filas:
    try:
        float(f["score_mode1"])
    except ValueError:
        muere("puntaje no numerico en %r" % f)

print("  guardias OK: 2370 corridas, 79 ligandos (21 primary / 57 secondary / "
      "1 reference), 5 x 2 x 3 completo por ligando, sin duplicados")

filas.sort(key=lambda f: (f["set"] != "primary", f["ligand_id"], f["receptor"],
                          f["function"], f["seed"]))
with io.open(SALIDA, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=CAMPOS)
    w.writeheader()
    w.writerows(filas)

suma_salida = sha256(SALIDA)
print("  escrito  %-34s %s" % (os.path.relpath(SALIDA, RAIZ), suma_salida))

with io.open(SUMAS, "w", encoding="utf-8") as f:
    for ruta in (FUENTE_PROD, FUENTE_2S, SALIDA):
        f.write("%s  %s\n" % (sha256(ruta), os.path.relpath(ruta, RAIZ).replace("\\", "/")))
print("  sumas en %s" % os.path.relpath(SUMAS, RAIZ))

# --- auditoria: las filas del compuesto propio 2S, fuera del repositorio
if os.path.exists(RESPALDO):
    with io.open(RESPALDO, encoding="utf-8", newline="") as f:
        viejas = [r for r in csv.DictReader(f) if r["ligando"].strip() == "2s"]
    if viejas:
        with io.open(AUDITORIA, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(viejas[0].keys()))
            w.writeheader()
            w.writerows(viejas)
        print("  auditoria: %d filas del compuesto propio 2S -> %s (fuera del repo)"
              % (len(viejas), os.path.relpath(AUDITORIA, RAIZ)))
else:
    print("  auditoria: no hay respaldo local, nada que separar")

print("=" * 70)
print("Hecho. La tabla canonica NO reemplaza a las fuentes: las dos siguen intactas.")
