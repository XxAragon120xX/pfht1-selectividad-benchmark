#!/usr/bin/env python3
"""Re-deriva desde los CSV cada cifra de las tablas del manuscrito y la compara con
el .docx. Falla si alguna no cuadra.

    python scripts\\verificar_manuscrito.py                  # rapido
    python scripts\\verificar_manuscrito.py --con-bootstrap  # ademas los IC de la Tabla 10
    python scripts\\verificar_manuscrito.py --duro           # codigo 1 si hay discrepancias

Existe porque el 11 dic aparecieron tres cifras del manuscrito desalineadas con los
datos, y dos de ellas se encontraron por casualidad al restar dos celdas de una tabla:

  - La Tabla 10 llevaba estimaciones puntuales previas al intercambio de las filas 5 y
    6 (-0.822 y +0.165 cuando la resta de la Tabla 8 da -0.830 y +0.177). La diferencia
    de dos rho es determinista, asi que era comprobable a mano.
  - El parrafo de sensibilidad citaba maximos de un log que solo imprimia una columna
    de la Tabla 9 (<= 0.031 cuando el maximo de las seis celdas es 0.041).

Es el equivalente de chequeo_integridad.py, pero sobre el texto en vez de sobre los
ligandos: alli se comprueba que cada .pdbqt es la molecula que dice ser, aqui que cada
numero del manuscrito es el que sale de los datos.

Lo que NO cubre, y por que:
  - Tabla 1 (cronologia) y Tabla 3 (RMSD de redocking). La 3 la reproduce
    scripts/figura_controles_redocking.py desde los .pdbqt, que es su fuente.
  - Las dos filas de series congenericas de la Tabla 6 SI se cubren desde el 11 dic:
    la serie es la columna 'figura' de datos/ortiz2015_pfht.csv (Fig. 4 = quinolina-
    sulfonamidas F052, Fig. 6 = bencimidazoles), con el SI definido. Verificado:
    reproduce +0.200 1/4 y +0.400 2/5.
  - Los IC de la Tabla 10 solo con --con-bootstrap, porque son 40.000 remuestreos.
"""
import csv
import itertools
import os
import sys
import math

import numpy as np
import pandas as pd
from docx import Document
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen
from scipy.stats import binomtest, rankdata, spearmanr, f as fdist, t as tdist

RDLogger.DisableLog("rdApp.*")

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
DOCX = os.path.join(RAIZ, "manuscrito", "Manuscrito_selectividad_v2.docx")

RECS = ["6M2L", "6M20", "6THA", "7CRZ", "4ZW9"]
RESOL = {"6M2L": 3.70, "6M20": 2.60, "6THA": 2.40, "7CRZ": 2.30, "4ZW9": 1.50}
HUMANOS = ["6THA", "7CRZ", "4ZW9"]
PFHT = ["6M2L", "6M20"]
TOL = 0.0006          # las tablas dan tres decimales
TOL_P = 0.0015
N_BOOT, SEMILLA = 10000, 1
ID_PIPERAZINA = "9"   # la piperazina basica, fila de sensibilidad de la Tabla 6
FILAS_TRANSPUESTAS = {"5", "6"}

con_bootstrap = "--con-bootstrap" in sys.argv
duro = "--duro" in sys.argv
fallos, avisos = [], []


def ok(nombre, docx, calc, tol=TOL, fmt="%+.4f"):
    bien = docx is not None and abs(docx - calc) <= tol
    if not bien:
        fallos.append("%s: docx %s, calculado %s"
                      % (nombre, docx if docx is None else fmt % docx, fmt % calc))
    print("   %-42s docx %-9s calc %-9s %s"
          % (nombre,
             "-" if docx is None else fmt % docx,
             fmt % calc,
             "OK" if bien else "MAL"))
    return bien


# Las cabeceras se normalizan antes de compararlas: la revision del 16 dic 2026
# cambio la notacion del documento (Delta -> Delta_score, rho -> rho griega,
# A -> angstrom, "Set" -> "Compound set") y eso dejo seis de las doce tablas sin
# reconocer, con lo que el script moria en KeyError al llegar a la Tabla 8.
# Se comparan formas normalizadas y se aceptan las dos redacciones.
CAB_SET = ("Set", "Compound set")


def ncab_texto(s):
    return (s.replace("\u2212", "-").replace("\u03c1", "rho")
             .replace("\u0394score", "Delta").replace("\u00c5", "A"))


def ncab(s):
    s = s.replace("\n", " ").replace("\u2212", "-")
    s = s.replace("\u0394score", "Delta").replace("\u0394", "Delta")
    s = s.replace("\u03c1", "rho").replace("\u00c5", "A")
    return " ".join(s.split()).strip()


def num(s):
    s = s.strip().replace("+", "").replace("−", "-")
    if s.startswith("<"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


# ---------------------------------------------------------------- datos
doc = Document(DOCX)
tablas = {}
tablas_nuevas = {}
for tb in doc.tables:
    cab = [ncab(c.text) for c in tb.rows[0].cells]
    filas = [[c.text.strip() for c in r.cells] for r in tb.rows[1:]]
    clave = None
    if cab[0] == "Control" and any(c.startswith("RMSD") for c in cab):
        clave = 3
    elif cab[0] == "Receptor" and "Crystal pose, minimised" in cab:
        clave = 4
    elif cab[0] == "Function":
        clave = 5
    elif cab[0] == "Subset":
        clave = 6
    elif cab[0] == "Predictor":
        clave = 7
    elif any("Difference in rho" in c for c in cab):
        clave = 10
    elif cab[0] in CAB_SET and any("6M2L" in c and "3.70" in c for c in cab):
        clave = 8
    elif cab[0] in CAB_SET and cab[1] in ("PfHT1", "PfHT1 model"):
        clave = 9
    elif cab[0] == "Receptor" and any("Partial rho" in c for c in cab):
        clave = 11
    elif cab[0] == "Receptor" and any("Vina" in c and "mean / max" in c for c in cab):
        clave = 12
    elif cab[0] == "Component":
        clave = 13
    # Tablas anadidas en la revision del 16 dic. Van en un dict aparte: la
    # numeracion interna de arriba es heredada y su 5 es otra tabla.
    if cab[0] == "Entry" and "SI" in cab:
        tablas_nuevas["datos"] = filas
    elif cab[0] == "Entry" and any("Minimum" in c for c in cab):
        tablas_nuevas["poses"] = filas
    elif cab[0] == "Pair":
        tablas_nuevas["pares"] = filas
    elif cab[0] == "PDB":
        clave = 2
    if clave:
        tablas[clave] = filas
texto = "\n".join(p.text for p in doc.paragraphs)
# el cuerpo tambien cambio de notacion el 16 dic: se normaliza para que las
# busquedas de cifras encuentren el menos tipografico y la rho griega
texto = ncab_texto(texto)

ort = list(csv.DictReader(open(os.path.join(RAIZ, "datos", "ortiz2015_pfht.csv"))))
th = list(csv.DictReader(open(os.path.join(RAIZ, "datos", "th_series.csv"))))
info_th = {r["id"]: r for r in th}

cs = [os.path.join(RAIZ, "produccion", "puntajes_largo.csv")]
extra = os.path.join(RAIZ, "produccion", "puntajes_2s_huang.csv")
if os.path.exists(extra):
    cs.append(extra)
else:
    avisos.append("falta produccion/puntajes_2s_huang.csv: el conjunto de Huang "
                  "quedara en 56 y las Tablas 8, 9, 10 y 11 no coincidiran")
largo = pd.concat([pd.read_csv(c) for c in cs], ignore_index=True)
n_corridas = len(largo)
med = {f: largo[largo.funcion == f].groupby(["ligando", "receptor"])["score"]
       .mean().unstack() for f in ("vina", "vinardo")}
m = med["vina"]

# conjuntos
ligs_o = ["ORT" + r["id"] for r in ort]
hac_o = {"ORT" + r["id"]: int(r["hac"]) for r in ort}
# La serie congenerica de la Tabla 6 es la figura de procedencia en Ortiz 2015:
# Fig. 4 = quinolina-sulfonamidas (F052), Fig. 6 = bencimidazoles. Fig. 2 es el
# cribado TCMDC, que no es una serie.
figura_o = {"ORT" + r["id"]: r["figura"].strip() for r in ort}
SERIES = {"Quinoline series only": "4", "Benzimidazole series only": "6"}
mw_o = {"ORT" + r["id"]: float(r["mw"]) for r in ort}
si_o = {}
for r in ort:
    v = r["SI_GLUT1_over_PfHT"].strip()
    if v and v.upper() not in ("NA", "ND", ""):
        si_o["ORT" + r["id"]] = float(v)
analisis = [l for l in ligs_o if l in si_o]

huang = [r["id"] for r in th if r["id"] != "C3361"]
huang = [l for l in huang if l in m.index]
hac_h, clogp_h = {}, {}
for l in huang:
    mol = Chem.MolFromSmiles(info_th[l]["smiles"].strip())
    hac_h[l] = mol.GetNumHeavyAtoms()
    clogp_h[l] = Crippen.MolLogP(mol)

print("=" * 78)
print("VERIFICACION DEL MANUSCRITO CONTRA LOS DATOS")
print("=" * 78)
print("docx   : %s" % os.path.relpath(DOCX, RAIZ))
print("tablas : %s" % ", ".join("T%d" % k for k in sorted(tablas)))
if tablas_nuevas:
    print("nuevas : %s" % ", ".join(sorted(tablas_nuevas)))
print("Ortiz  : %d compuestos, %d con SI definido" % (len(ligs_o), len(analisis)))
print("Huang  : %d compuestos" % len(huang))
print("corridas en los CSV: %d" % n_corridas)


def delta(ligs, pf, hum, func="vina"):
    mm = med[func]
    return (mm.loc[ligs, pf] - mm.loc[ligs, hum]).to_numpy()


def primario(ligs, pf="6M2L", hum="6THA", func="vina"):
    d = delta(ligs, pf, hum, func)
    y = np.log10([si_o[l] for l in ligs])
    r = spearmanr(d, y)
    signo = int(sum((d < 0) == (np.array([si_o[l] for l in ligs]) > 1)))
    return r.statistic, r.pvalue, signo


# ---------------------------------------------------------------- Tabla 2
if 2 in tablas:
    print("\nTabla 2  resoluciones, contra el REMARK 2 de cada PDB")
    for f in tablas[2]:
        pdb = f[0]
        ruta = os.path.join(RAIZ, "ortiz_prep", pdb + ".pdb")
        if not os.path.exists(ruta):
            avisos.append("Tabla 2: no encuentro %s.pdb" % pdb)
            continue
        val = None
        for l in open(ruta):
            if l.startswith("REMARK   2 RESOLUTION"):
                # la linea es "REMARK   2 RESOLUTION.    3.70 ANGSTROMS."; el numero
                # va DESPUES de RESOLUTION., nunca el 2 de la cabecera del REMARK
                cola = l.split("RESOLUTION.", 1)[-1]
                for t in cola.split():
                    try:
                        val = float(t)
                        break
                    except ValueError:
                        pass
                break
        if val is None:
            avisos.append("Tabla 2: %s sin REMARK 2 legible" % pdb)
            continue
        ok("%s resolucion" % pdb, num(f[2]), val, 0.001, "%.2f")

# ---------------------------------------------------------------- Tabla 4
if 4 in tablas:
    print("\nTabla 4  puntajes de la pose cristalina, contra controles/")
    ruta = os.path.join(RAIZ, "controles", "puntajes_pose_cristalina.csv")
    if os.path.exists(ruta):
        pc = {r["receptor"]: r for r in csv.DictReader(open(ruta))}
        for f in tablas[4]:
            rec = f[0].split()[0]
            if rec not in pc:
                avisos.append("Tabla 4: %s no esta en el CSV de controles" % rec)
                continue
            ok("%s cristal minimizada" % rec, num(f[1]), float(pc[rec]["cristal_min"]), 0.0015, "%.3f")
            ok("%s docking modo 1" % rec, num(f[2]), float(pc[rec]["dock_modo1"]), 0.0015, "%.3f")
            ok("%s diferencia" % rec, num(f[3]),
               float(pc[rec]["cristal_min"]) - float(pc[rec]["dock_modo1"]), 0.006, "%+.2f")
    else:
        avisos.append("Tabla 4: falta controles/puntajes_pose_cristalina.csv")

# ---------------------------------------------------------------- Tabla 5
if 5 in tablas:
    print("\nTabla 5  las doce combinaciones")
    for f in tablas[5]:
        func = f[0].lower()
        pf, hum = f[1], f[2].split()[-1]
        r, p, sg = primario(analisis, pf, hum, func)
        et = "%s %s-%s" % (func, pf, hum)
        ok(et + " rho", num(f[3]), r)
        ok(et + " p", num(f[4]), p, TOL_P, "%.3f")
        d_sg = num(f[5].split("/")[0])
        ok(et + " signo", d_sg, sg, 0.5, "%.0f")

# ---------------------------------------------------------------- Tabla 6
if 6 in tablas:
    print("\nTabla 6  subconjuntos de sensibilidad")
    sub = {
        "All (primary)": analisis,
        "Excluding the two transposed codes":
            [l for l in analisis if l[3:] not in FILAS_TRANSPUESTAS],
        "Excluding the basic piperazine":
            [l for l in analisis if l[3:] != ID_PIPERAZINA],
        "Excluding all three":
            [l for l in analisis
             if l[3:] not in FILAS_TRANSPUESTAS | {ID_PIPERAZINA}],
    }
    for nom_s, fig_s in SERIES.items():
        sub[nom_s] = [l for l in analisis if figura_o[l] == fig_s]
        if not sub[nom_s]:
            fallos.append("Tabla 6, fila %r: la figura %s no deja ningun compuesto; "
                          "revisar la columna 'figura'" % (nom_s, fig_s))
    for f in tablas[6]:
        nombre = f[0]
        if nombre not in sub:
            avisos.append("Tabla 6, fila %r: nombre de subconjunto no reconocido, "
                          "no se reconstruye desde los CSV" % nombre)
            print("   %-42s NO VERIFICABLE" % nombre)
            continue
        ligs = sub[nombre]
        r, p, sg = primario(ligs)
        ok(nombre + " n", num(f[1]), len(ligs), 0.5, "%.0f")
        ok(nombre + " rho", num(f[2]), r)
        ok(nombre + " signo", num(f[3].split("/")[0]), sg, 0.5, "%.0f")

# ---------------------------------------------------------------- Tabla 7
if 7 in tablas:
    print("\nTabla 7  control de descriptores triviales")
    y = np.log10([si_o[l] for l in analisis])
    pred = {"Heavy-atom count": np.array([hac_o[l] for l in analisis], float),
            "Molecular weight": np.array([mw_o[l] for l in analisis], float),
            "Delta-score (primary)": delta(analisis, "6M2L", "6THA")}
    pred["Delta (primary)"] = pred["Delta-score (primary)"]
    for f in tablas[7]:
        nombre = ncab(f[0])
        if nombre not in pred:
            avisos.append("Tabla 7, fila %r no reconocida" % nombre)
            continue
        r = spearmanr(pred[nombre], y)
        ok(nombre + " rho", num(f[1]), r.statistic)
        ok(nombre + " p", num(f[2]), r.pvalue, TOL_P, "%.3f")

# ---------------------------------------------------------------- Tabla 8
print("\nTabla 8  rho(puntaje absoluto, atomos pesados)")
h_h = np.array([hac_h[l] for l in huang], float)
h_o = np.array([hac_o[l] for l in ligs_o], float)
t8 = {}
for f in tablas[8]:
    conj = "Huang" if f[0].startswith("Huang") else "Ortiz"
    ligs, hh = (huang, h_h) if conj == "Huang" else (ligs_o, h_o)
    for i, rec in enumerate(RECS, 1):
        v = spearmanr(m.loc[ligs, rec].to_numpy(), hh)[0]
        t8[(conj, rec)] = v
        ok("%s %s" % (conj, rec), num(f[i]), v)
    import re as _re
    mm = _re.search(r"n = (\d+), (\d+)-(\d+)", f[0])
    if mm:
        ok("%s n en la etiqueta" % conj, float(mm.group(1)), len(ligs), 0.5, "%.0f")
        ok("%s HAC minimo" % conj, float(mm.group(2)), hh.min(), 0.5, "%.0f")
        ok("%s HAC maximo" % conj, float(mm.group(3)), hh.max(), 0.5, "%.0f")

# ---------------------------------------------------------------- Tabla 9
print("\nTabla 9  rho(Delta, atomos pesados)")
for f in tablas[9]:
    conj, pf = ("Huang" if f[0] == "Huang" else "Ortiz"), f[1]
    ligs, hh = (huang, h_h) if conj == "Huang" else (ligs_o, h_o)
    for j, hum in enumerate(HUMANOS, 2):
        v = spearmanr(delta(ligs, pf, hum), hh)[0]
        ok("%s %s vs %s" % (conj, pf, hum), num(f[j]), v)

# ---------------------------------------------------------------- Tabla 10
print("\nTabla 10  diferencia de respuestas al tamano")
print("   (cada diferencia tiene que ser la resta de dos entradas de la Tabla 8)")
pares = []
for f in tablas[10]:
    conj, par = f[0], f[1]
    pf, hum = par.split(" vs ")
    esp = t8[(conj, pf)] - t8[(conj, hum)]
    ok("%s %s, resta de la Tabla 8" % (conj, par), num(f[2]), esp, TOL_P)
    pares.append((conj, pf, hum, f))
if con_bootstrap:
    print("   IC y p por bootstrap pareado, mismo orden y semilla que la figura")
    rng = np.random.default_rng(SEMILLA)
    for conj, ligs_, hh in (("Ortiz", ligs_o, h_o), ("Huang", huang, h_h)):
        for pf in PFHT:
            fila = next((x[3] for x in pares
                         if x[0] == conj and x[1] == pf and x[2] == "6THA"), None)
            a = m.loc[ligs_, pf].to_numpy()
            b = m.loc[ligs_, "6THA"].to_numpy()
            n = len(ligs_)
            reps = np.empty(N_BOOT)
            for i in range(N_BOOT):
                idx = rng.integers(0, n, n)
                reps[i] = (spearmanr(a[idx], hh[idx])[0]
                           - spearmanr(b[idx], hh[idx])[0])
            lo, hi = np.percentile(reps, [2.5, 97.5])
            p = 2 * min((reps <= 0).mean(), (reps >= 0).mean())
            if fila is None:
                continue
            ic = fila[3].replace("to", " ").split()
            ok("%s %s vs 6THA IC inferior" % (conj, pf), num(ic[0]), lo, 0.004)
            ok("%s %s vs 6THA IC superior" % (conj, pf), num(ic[1]), hi, 0.004)
            if num(fila[4]) is not None:
                ok("%s %s vs 6THA p" % (conj, pf), num(fila[4]), p, 0.004, "%.3f")

# ---------------------------------------------------------------- Tabla 11
print("\nTabla 11  parcial(-puntaje, pEC50 | HAC, clogP)")


def parcial(x, y, ctrl):
    M = np.column_stack([rankdata(x), rankdata(y)] + [rankdata(c) for c in ctrl])
    P = np.linalg.inv(np.corrcoef(M, rowvar=False))
    r = -P[0, 1] / np.sqrt(P[0, 0] * P[1, 1])
    gl = len(x) - 2 - len(ctrl)
    return r, 2 * tdist.sf(abs(r * np.sqrt(gl / max(1e-12, 1 - r * r))), gl)


sinc = [l for l in huang if info_th[l]["cens_3D7"] == "0"
        and info_th[l]["EC50_3D7_uM"].strip()]
pec = np.array([-np.log10(float(info_th[l]["EC50_3D7_uM"]) * 1e-6) for l in sinc])
hc = np.array([hac_h[l] for l in sinc], float)
cl = np.array([clogp_h[l] for l in sinc], float)
t11 = {}
for f in tablas[11]:
    rec = f[0]
    v, p = parcial(-m.loc[sinc, rec].to_numpy(), pec, [hc, cl])
    t11[rec] = v
    ok("%s parcial" % rec, num(f[3]), v)
    ok("%s p" % rec, num(f[4]), p, TOL_P, "%.3f")
    ok("%s resolucion" % rec, num(f[2]), RESOL[rec], 0.001, "%.2f")
print("   n sin censurar: %d" % len(sinc))
orden_docx = [f[0] for f in tablas[11]]
orden_calc = sorted(RECS, key=lambda k: t11[k], reverse=True)
bien = orden_docx == orden_calc
if not bien:
    fallos.append("Tabla 11 no esta ordenada por desempeno: docx %s, calculado %s"
                  % (" > ".join(orden_docx), " > ".join(orden_calc)))
print("   %-42s %s" % ("orden por desempeno", "OK" if bien else "MAL"))

# ---------------------------------------------------------------- Tabla 12
if 12 in tablas:
    print("\nTabla 12  dispersion entre semillas, conjunto de Ortiz")
    for f in tablas[12]:
        rec = f[0]
        for j, func in ((1, "vina"), (2, "vinardo")):
            sub = largo[(largo.funcion == func) & (largo.receptor == rec)
                        & (largo.ligando.isin(ligs_o))]
            sd = sub.groupby("ligando")["score"].std(ddof=1)
            d_med, d_max = [num(x) for x in f[j].split("/")]
            ok("%s %s media de sd" % (rec, func), d_med, sd.mean(), 0.0015, "%.3f")
            ok("%s %s maxima sd" % (rec, func), d_max, sd.max(), 0.0015, "%.3f")

# ---------------------------------------------------------------- Tabla 13
# Componentes de varianza de Delta sobre las TRES preparaciones. Se re-derivan
# aqui con el mismo ANOVA anidado de scripts/analisis_fiabilidad.py; si las dos
# implementaciones discrepan, una de las dos esta mal y hay que mirarla.
PREPS_FIAB = {"42": os.path.join(RAIZ, "produccion", "puntajes_largo.csv"),
              "2024": os.path.join(RAIZ, "produccion", "puntajes_reprep2024.csv"),
              "7": os.path.join(RAIZ, "produccion", "puntajes_reprep7.csv")}
if 13 in tablas:
    print("\nTabla 13  componentes de varianza de Delta (3 preparaciones x 3 semillas)")
    faltan = [p for p, c in PREPS_FIAB.items() if not os.path.exists(c)]
    if faltan:
        avisos.append("Tabla 13: faltan los CSV de las preparaciones %s"
                      % ", ".join(faltan))
    else:
        fil = []
        for prep, ruta in PREPS_FIAB.items():
            dd = pd.read_csv(ruta)
            dd = dd[dd.funcion == "vina"]
            piv = dd.pivot_table(index=["ligando", "semilla"], columns="receptor",
                                 values="score")
            for lg in analisis:
                for s in (1, 2, 3):
                    fil.append((lg, prep, piv.loc[(lg, s), "6M2L"]
                                - piv.loc[(lg, s), "6THA"]))
        Dv = pd.DataFrame(fil, columns=["lig", "prep", "delta"])
        A_, B_, NN_ = len(analisis), len(PREPS_FIAB), 3
        if len(Dv) != A_ * B_ * NN_:
            fallos.append("Tabla 13: diseno no balanceado, %d filas y se esperaban %d"
                          % (len(Dv), A_ * B_ * NN_))
        else:
            gm = Dv.delta.mean()
            mc = Dv.groupby("lig").delta.mean()
            mcp = Dv.groupby(["lig", "prep"]).delta.mean()
            dfA_, dfB_, dfE_ = A_ - 1, A_ * (B_ - 1), A_ * B_ * (NN_ - 1)
            ssA = B_ * NN_ * ((mc - gm) ** 2).sum()
            ssB = NN_ * sum((mcp.loc[l, p] - mc.loc[l]) ** 2
                            for l in analisis for p in PREPS_FIAB)
            ssE = sum((r.delta - mcp.loc[r.lig, r.prep]) ** 2
                      for r in Dv.itertuples())
            msA, msB, msE = ssA / dfA_, ssB / dfB_, ssE / dfE_
            v_e = msE
            v_p = max((msB - msE) / NN_, 0.0)
            v_c = max((msA - msB) / (B_ * NN_), 0.0)
            tot = v_c + v_p + v_e
            calc = {"Between compounds": v_c,
                    "Between preparations, within compound": v_p,
                    "Between seeds (residual)": v_e}
            for f_ in tablas[13]:
                et = f_[0].strip()
                if et not in calc:
                    fallos.append("Tabla 13: fila desconocida %r" % et)
                    continue
                v = calc[et]
                ok("%s varianza" % et, num(f_[1]), v, 0.0015, "%.3f")
                ok("%s SD" % et, num(f_[2]), v ** 0.5, 0.0015, "%.3f")
                ok("%s %% de varianza" % et,
                   num(f_[3].replace("%", "")), 100 * v / tot, 0.05, "%.1f")
            icc = v_c / tot
            r_paper = v_c / (v_c + v_p + v_e / NN_)
            F_p = msB / msE
            print("   ICC %.3f   R(paper) %.3f   F(prep) %.2f   p %.1e"
                  % (icc, r_paper, F_p, fdist.sf(F_p, dfB_, dfE_)))
            for et, s in (("ICC", "%.3f" % icc),
                          ("fiabilidad del Delta", "%.3f" % r_paper),
                          ("F de preparacion", "%.2f" % F_p)):
                enc = s in texto
                if not enc:
                    fallos.append("texto: no encuentro %s (%s) de la Tabla 13"
                                  % (et, s))
                print("   %-42s %-9s %s" % (et, s, "OK" if enc else "MAL"))

# ---------------------------------------------------------------- texto
print("\nTexto  cifras del cuerpo")
r, p, sg = primario(analisis)
for et, val, fmt in (("rho primario", r, "%+.3f"),
                     ("p primario", p, "%.3f")):
    s = fmt % val
    enc = s.lstrip("+") in texto or s in texto
    if not enc:
        fallos.append("texto: no encuentro %s (%s)" % (et, s))
    print("   %-42s %-9s %s" % (et, s, "OK" if enc else "MAL"))
print("   signo primario calculado: %d/%d" % (sg, len(analisis)))

rr = spearmanr([RESOL[k] for k in RECS], [t11[k] for k in RECS])
r0 = abs(rr.statistic)
cnt = sum(1 for perm in itertools.permutations([t11[k] for k in RECS])
          if abs(spearmanr([RESOL[k] for k in RECS], perm).statistic) >= r0 - 1e-12)
p_ex = cnt / 120
print("   tendencia de resolucion: rho %+.2f  p exacto %.4f  (asintotico %.4f)"
      % (rr.statistic, p_ex, rr.pvalue))
for s in ("%.3f" % p_ex, "%.2f" % rr.statistic):
    if s.lstrip("-") not in texto and s not in texto:
        avisos.append("texto: no encuentro %r de la tendencia de resolucion" % s)
if ("%.4f" % rr.pvalue).rstrip("0") in texto:
    avisos.append("texto: aparece el p ASINTOTICO de la tendencia de resolucion; "
                  "el manuscrito debe reportar el exacto")

# maximos del parrafo de sensibilidad
huang56 = [l for l in huang if l != "2s"]
if len(huang56) == len(huang) - 1:
    h56 = np.array([hac_h[l] for l in huang56], float)
    d8 = max(abs(spearmanr(m.loc[huang, r_].to_numpy(), h_h)[0]
                 - spearmanr(m.loc[huang56, r_].to_numpy(), h56)[0]) for r_ in RECS)
    d9 = max(abs(spearmanr(delta(huang, pf, hum), h_h)[0]
                 - spearmanr(delta(huang56, pf, hum), h56)[0])
             for pf in PFHT for hum in HUMANOS)
    s56 = [l for l in huang56 if info_th[l]["cens_3D7"] == "0"
           and info_th[l]["EC50_3D7_uM"].strip()]
    p56 = np.array([-np.log10(float(info_th[l]["EC50_3D7_uM"]) * 1e-6) for l in s56])
    hc56 = np.array([hac_h[l] for l in s56], float)
    cl56 = np.array([clogp_h[l] for l in s56], float)
    d11 = max(abs(t11[r_] - parcial(-m.loc[s56, r_].to_numpy(), p56, [hc56, cl56])[0])
              for r_ in RECS)
    # "at most X" es una COTA SUPERIOR: vale si X >= maximo real y no es laxa.
    # Comparar la cadena exacta seria un falso fallo, porque 0.0205 se declara 0.021.
    import re as _re2
    parrafo = next((p_.text for p_ in doc.paragraphs
                    if "Sensitivity to the recovered compound" in p_.text), "")
    cotas = [float(x) for x in _re2.findall(r"at most ([0-9.]+)", parrafo)]
    print("   maximos del parrafo de sensibilidad (57 frente a 56):")
    etiquetas = ["Tabla 8", "Tabla 9, las 6 celdas", "Tabla 11"]
    reales = [d8, d9, d11]
    if len(cotas) != len(reales):
        fallos.append("texto: el parrafo de sensibilidad declara %d cotas 'at most' y "
                      "se esperaban %d" % (len(cotas), len(reales)))
        print("      declaradas %d cotas, esperadas %d" % (len(cotas), len(reales)))
    for et, v, decl in zip(etiquetas, reales, cotas + [None] * 3):
        if decl is None:
            continue
        valida = decl >= v - 1e-9
        tensa = decl - v < 0.005
        bien = valida and tensa
        if not bien:
            fallos.append("texto: '%s' declara at most %.3f y el maximo real de %s es "
                          "%.4f (%s)" % (parrafo[:40], decl, et, v,
                                         "la cota es FALSA" if not valida
                                         else "la cota es innecesariamente laxa"))
        print("      %-32s real %.4f  declarado %.3f  %s"
              % (et, v, decl, "OK" if bien else "MAL"))

# ------------------------------------------- tabla de datos por compuesto
if "datos" in tablas_nuevas:
    print("\n-- tabla de datos por compuesto (18 filas)")
    ic = {("ORT" + r["id"]): r for r in ort}
    cols = [("IC50 PfHT", 2, lambda r, l: float(r["IC50_PfHT_uM"]), 0.006),
            ("IC50 hGLUT1", 3, lambda r, l: float(r["IC50_GLUT1_uM"]), 0.006),
            ("SI", 4, lambda r, l: float(r["SI_GLUT1_over_PfHT"]), 0.01),
            ("log10 SI", 5, lambda r, l: math.log10(float(r["SI_GLUT1_over_PfHT"])), 0.006),
            ("score 6M2L", 6, lambda r, l: med["vina"].loc[l, "6M2L"], 0.0006),
            ("score 6THA", 7, lambda r, l: med["vina"].loc[l, "6THA"], 0.0006),
            ("Delta-score", 8, lambda r, l: med["vina"].loc[l, "6M2L"] - med["vina"].loc[l, "6THA"], 0.0006)]
    vistas = 0
    for nom, j, f_, tol in cols:
        peor = 0.0
        for fila in tablas_nuevas["datos"]:
            l = "ORT" + fila[0].strip()
            if l not in ic:
                continue
            d_ = num(fila[j])
            if d_ is None:
                continue
            peor = max(peor, abs(d_ - f_(ic[l], l)))
            vistas += 1
        ok("columna %s, desviacion maxima" % nom, peor, 0.0, tol, "%.4f")
    if vistas != 7 * 18:
        avisos.append("tabla de datos: %d celdas leidas, esperaba %d" % (vistas, 7 * 18))

# ------------------------------------------- correlaciones dentro de cada transportador
if "pares" in tablas_nuevas:
    print("\n-- correlaciones dentro de cada transportador")
    pic = lambda col: np.array([-math.log10(float(d[col]) * 1e-6) for d in
                                [{k: v for k, v in r.items()} for r in ort
                                 if ("ORT" + r["id"]) in analisis]])
    hac = np.array([Chem.MolFromSmiles(r["smiles"].strip()).GetNumHeavyAtoms()
                    for r in ort if ("ORT" + r["id"]) in analisis])
    casos = {"6M2L": (-med["vina"].loc[analisis, "6M2L"].to_numpy(), "IC50_PfHT_uM"),
             "6M20": (-med["vina"].loc[analisis, "6M20"].to_numpy(), "IC50_PfHT_uM"),
             "6THA": (-med["vina"].loc[analisis, "6THA"].to_numpy(), "IC50_GLUT1_uM"),
             "Heavy-atom": (hac.astype(float), "IC50_PfHT_uM")}
    for fila in tablas_nuevas["pares"]:
        et = [k for k in casos if k in fila[0]]
        if not et:
            avisos.append("tabla de pares: fila no reconocida: %s" % fila[0][:40])
            continue
        x, col = casos[et[0]]
        r_ = spearmanr(x, pic(col))
        ok("par %s, rho" % et[0], num(fila[1]), r_.statistic, 0.002)
        ok("par %s, p" % et[0], num(fila[2]), r_.pvalue, 0.004, "%.4f")

# ------------------------------------------- tabla de PoseBusters
if "poses" in tablas_nuevas:
    avisos.append("tabla de PoseBusters: no se re-deriva, porque las poses no estan en "
                  "el deposito. Depositar las 36 del par primario la haria verificable.")

# conteo de corridas
for s in ("%d" % n_corridas, "{:,}".format(n_corridas)):
    if s in texto:
        print("   %-42s %s" % ("conteo de corridas", "OK (%s)" % s))
        break
else:
    fallos.append("texto: el conteo de corridas de los CSV es %d y no aparece" % n_corridas)
    print("   %-42s MAL (%d en los CSV)" % ("conteo de corridas", n_corridas))

# ---------------------------------------------------------------- cierre
print("\n" + "=" * 78)
if avisos:
    print("AVISOS (%d), no son fallos:" % len(avisos))
    for a in avisos:
        print("  - " + a)
if fallos:
    print("DISCREPANCIAS: %d" % len(fallos))
    for f_ in fallos:
        print("  - " + f_)
else:
    print("Todas las cifras verificables del manuscrito salen de los datos.")
print("=" * 78)
if duro and fallos:
    sys.exit(1)
