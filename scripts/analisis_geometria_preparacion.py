#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Test de geometria inicial: la tension del conformero de partida frente al
movimiento del Delta entre preparaciones, sobre los 21 compuestos de Ortiz.

Aplica `controles/criterio_geometria.md`, CONGELADO antes de calcular nada.
No dockea: los tres conformeros de partida ya estan en disco.

Correr desde la raiz del proyecto, en el Python de WINDOWS (hace falta rdkit):

    python scripts\\analisis_geometria_preparacion.py

Escribe:
  resultados/geometria_preparacion.csv   una fila por compuesto
  resultados/geometria_preparacion.txt   el log completo con el veredicto

Lo que mide, por compuesto y para las tres preparaciones (semillas ETKDGv3
42 / 2024 / 7):

  x  dispersion de TENSION   max-min de la energia MMFF94s relativa del
                             conformero, atomos pesados FIJOS y solo H
                             relajados, kcal/mol
  y  dispersion de DELTA     max-min de Delta = score(6M2L) - score(6THA),
                             Vina, exh 16, media de 3 semillas de docking

Primario: Spearman(x, y), n=21, exito si rho >= 0.50 y p < 0.05 y rho > 0.
Secundarios S1 (theta de Cremer-Pople), S2 (clase de pucker), S3 (RMSD interno).
Controles C1 (parcial controlando HAC y rotables) y C2 (sin anillos saturados).

Reconstruccion homogenea obligatoria: el conformero de produccion solo existe
como .pdbqt (ordenes de enlace perdidos, trampa 2; H solo polares) y los otros
dos como .sdf con todos los H. Para los tres se leen SOLO las coordenadas de
atomos pesados, se asignan ordenes de enlace desde el SMILES del CSV y se
reponen los H con addCoords, relajando unicamente los H. Asi la comparacion es
sobre la geometria de atomos pesados, que es lo que entra al docking.
"""
import os
import sys
import math
import subprocess
import tempfile

import numpy as np
import pandas as pd
from scipy import stats

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign, rdMolDescriptors
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CSV_DATOS = os.path.join(RAIZ, "datos", "ortiz2015_pfht.csv")
SALIDA_CSV = os.path.join(RAIZ, "resultados", "geometria_preparacion.csv")
SALIDA_LOG = os.path.join(RAIZ, "resultados", "geometria_preparacion.txt")

# preparacion -> (etiqueta, como se obtiene el conformero)
PREPS = ["42", "2024", "7"]
RUTA_CONF = {
    "42":   os.path.join(RAIZ, "ortiz_prep", "%s.pdbqt"),
    "2024": os.path.join(RAIZ, "produccion", "reprep2024", "ligandos", "%s.sdf"),
    "7":    os.path.join(RAIZ, "produccion", "reprep7", "ligandos", "%s.sdf"),
}
RUTA_PUNTAJES = {
    "42":   os.path.join(RAIZ, "produccion", "puntajes_largo.csv"),
    "2024": os.path.join(RAIZ, "produccion", "puntajes_reprep2024.csv"),
    "7":    os.path.join(RAIZ, "produccion", "puntajes_reprep7.csv"),
}

N_ESPERADO = 21          # trampa 12: se asierta antes de calcular nada
UMBRAL_RHO = 0.50
UMBRAL_P = 0.05

_log_lineas = []


def log(txt=""):
    print(txt)
    _log_lineas.append(txt)


# ---------------------------------------------------------------- conformeros

def heavy_block_from_pdbqt(path):
    """Bloque PDB de atomos pesados del .pdbqt, sin hidrogenos.

    Se pasa por obabel igual que controles/pdbqt2sdf.py, porque el .pdbqt lleva
    los tipos de AutoDock en la columna de elemento ('A', 'OA') y RDKit no los
    entiende.
    """
    tmp = tempfile.mktemp(suffix=".pdb")
    subprocess.run(["obabel", path, "-O", tmp], capture_output=True)
    lineas = []
    for l in open(tmp):
        if l.startswith(("ATOM", "HETATM")):
            # la columna 17 (altLoc) se blanquea: trampa 1, ha mordido dos veces
            l = l[:16] + " " + l[17:]
            lineas.append(l)
    os.unlink(tmp)
    return "".join(lineas)


def conformero(lig, prep, smiles):
    """Molecula con los H repuestos y relajados, atomos pesados tal como estan.

    Devuelve (mol, motivo). mol es None si no se pudo reconstruir.
    """
    ruta = RUTA_CONF[prep] % lig
    if not os.path.exists(ruta):
        return None, "falta el archivo %s" % ruta

    plantilla = Chem.RemoveHs(Chem.MolFromSmiles(smiles))
    if plantilla is None:
        return None, "SMILES ilegible"

    if ruta.endswith(".pdbqt"):
        bloque = heavy_block_from_pdbqt(ruta)
        pose = Chem.MolFromPDBBlock(bloque, removeHs=True, sanitize=False)
    else:
        pose = Chem.MolFromMolFile(ruta, removeHs=True, sanitize=False)
    if pose is None:
        return None, "no se pudo leer el conformero"
    pose = Chem.RemoveHs(pose, sanitize=False)

    if pose.GetNumAtoms() != plantilla.GetNumAtoms():
        return None, "atomos pesados %d vs plantilla %d" % (
            pose.GetNumAtoms(), plantilla.GetNumAtoms())
    try:
        m = AllChem.AssignBondOrdersFromTemplate(plantilla, pose)
        Chem.SanitizeMol(m)
    except Exception as e:
        return None, "plantilla no encaja: %s" % type(e).__name__

    # H repuestos con coordenadas y relajados con los pesados FIJOS
    mh = Chem.AddHs(m, addCoords=True)
    props = AllChem.MMFFGetMoleculeProperties(mh, mmffVariant="MMFF94s")
    if props is None:
        return None, "MMFF no parametriza la molecula"
    ff = AllChem.MMFFGetMoleculeForceField(mh, props)
    for a in mh.GetAtoms():
        if a.GetAtomicNum() > 1:
            ff.AddFixedPoint(a.GetIdx())
    ff.Minimize(maxIts=2000)
    return mh, "ok"


def energia(mh):
    """Energia MMFF94s de la molecula tal como esta, kcal/mol."""
    props = AllChem.MMFFGetMoleculeProperties(mh, mmffVariant="MMFF94s")
    ff = AllChem.MMFFGetMoleculeForceField(mh, props)
    return ff.CalcEnergy()


# --------------------------------------------------------------- Cremer-Pople

def cremer_pople(coords):
    """Parametros de Cremer-Pople de un anillo dado por sus coordenadas.

    coords: array (N, 3) en el orden ciclico del anillo.
    Devuelve dict con Q y, para N=6, theta y phi; para N=5, q2 y phi2.
    Implementacion de Cremer & Pople, J. Am. Chem. Soc. 1975, 97, 1354.
    """
    r = np.asarray(coords, dtype=float)
    N = len(r)
    r = r - r.mean(axis=0)

    # plano medio: eje z por los vectores R1, R2 de la definicion original
    j = np.arange(N)
    R1 = (r * np.sin(2 * np.pi * j / N)[:, None]).sum(axis=0)
    R2 = (r * np.cos(2 * np.pi * j / N)[:, None]).sum(axis=0)
    n = np.cross(R1, R2)
    n = n / np.linalg.norm(n)
    z = r.dot(n)

    Q = math.sqrt(float((z ** 2).sum()))
    out = {"N": N, "Q": Q}

    if N == 6:
        # q2, phi2 y q3
        c = math.sqrt(2.0 / N) * float((z * np.cos(4 * np.pi * j / N)).sum())
        s = -math.sqrt(2.0 / N) * float((z * np.sin(4 * np.pi * j / N)).sum())
        q2 = math.hypot(c, s)
        phi2 = math.degrees(math.atan2(s, c)) % 360.0
        q3 = math.sqrt(1.0 / N) * float((z * ((-1.0) ** j)).sum())
        # q2 >= 0 siempre, asi que atan2 ya cae en [0, 180]. NO se toma modulo
        # 180: theta = 0 y theta = 180 son las dos sillas, una invertida
        # respecto de la otra, y la inversion de anillo es justo la barrera que
        # el mecanismo invoca. Colapsarlas borraria el dato.
        theta = math.degrees(math.atan2(q2, q3))
        # plegado, invariante a la inversion: mide FORMA y no cual de las dos
        # sillas. Diagnostico, NO parte del criterio congelado.
        out.update({"q2": q2, "phi2": phi2, "q3": q3, "theta": theta,
                    "theta_plegado": min(theta, 180.0 - theta)})
    elif N == 5:
        c = math.sqrt(2.0 / N) * float((z * np.cos(4 * np.pi * j / N)).sum())
        s = -math.sqrt(2.0 / N) * float((z * np.sin(4 * np.pi * j / N)).sum())
        out.update({"q2": math.hypot(c, s),
                    "phi2": math.degrees(math.atan2(s, c)) % 360.0})
    return out


def clase_pucker(theta, Q=None):
    """Clase de un anillo de 6 por theta, segun el criterio congelado.

    Con Q muy pequeno el anillo esta practicamente plano y theta no significa
    nada: un anillo plano sale theta = 0 y se clasificaria como silla, que es
    falso. Un anillo saturado de 6 real tiene Q ~ 0.5-0.6 A.
    """
    if Q is not None and Q < 0.15:
        return "plano/indefinido"
    if theta <= 30.0 or theta >= 150.0:
        return "silla"
    if 60.0 < theta < 120.0:
        return "bote/torcido"
    return "media silla/sobre"


def anillos_saturados(m):
    """Anillos de 5 o 6 miembros sin ningun atomo aromatico, en orden ciclico."""
    out = []
    for anillo in m.GetRingInfo().AtomRings():
        if len(anillo) not in (5, 6):
            continue
        if any(m.GetAtomWithIdx(i).GetIsAromatic() for i in anillo):
            continue
        out.append(ordenar_ciclo(m, anillo))
    return out


def ordenar_ciclo(m, anillo):
    """Reordena los indices del anillo recorriendolo por enlaces."""
    resto = set(anillo)
    inicio = anillo[0]
    orden = [inicio]
    resto.discard(inicio)
    while resto:
        ult = orden[-1]
        sig = None
        for v in m.GetAtomWithIdx(ult).GetNeighbors():
            if v.GetIdx() in resto:
                sig = v.GetIdx()
                break
        if sig is None:
            return tuple(anillo)   # no deberia pasar; se devuelve tal cual
        orden.append(sig)
        resto.discard(sig)
    return tuple(orden)


def emparejar(ref, probe):
    """Mapa indice_ref -> indice_probe entre dos preparaciones del mismo
    compuesto, por el emparejamiento de subestructura de MENOR RMSD.

    Hace falta porque las preparaciones NO comparten el orden de atomos: la de
    produccion sale de un .pdbqt y las otras dos de un .sdf. Y el
    emparejamiento se elige por RMSD minimo y no al azar, porque en un anillo
    simetrico dos emparejamientos validos difieren en 180 grados y fabricarian
    una diferencia que no existe.
    """
    q = Chem.Mol(probe)
    coinc = ref.GetSubstructMatches(q, uniquify=False, useChirality=False,
                                    maxMatches=5000)
    if not coinc:
        return None
    cr = ref.GetConformer()
    cp = probe.GetConformer()
    P = np.array([list(cp.GetAtomPosition(i)) for i in range(probe.GetNumAtoms())])
    mejor, mejor_r = None, None
    for c in coinc:
        R = np.array([list(cr.GetAtomPosition(i)) for i in c])
        d = float(np.sqrt(((R - P) ** 2).sum(axis=1).mean()))
        if mejor_r is None or d < mejor_r:
            mejor_r, mejor = d, c
    return {mejor[i]: i for i in range(len(mejor))}


# ------------------------------------------------------------------- parciales

def spearman_parcial(x, y, covs):
    """Spearman parcial: Pearson de los residuos de los rangos."""
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    C = np.column_stack([stats.rankdata(c) for c in covs])
    C = np.column_stack([np.ones(len(rx)), C])
    bx = np.linalg.lstsq(C, rx, rcond=None)[0]
    by = np.linalg.lstsq(C, ry, rcond=None)[0]
    ex = rx - C.dot(bx)
    ey = ry - C.dot(by)
    r, p = stats.pearsonr(ex, ey)
    return r, p


# ------------------------------------------------------------------------ main

def deltas():
    """Delta por compuesto y preparacion: media de las 3 semillas."""
    out = {}
    for prep, ruta in RUTA_PUNTAJES.items():
        d = pd.read_csv(ruta)
        d = d[(d.funcion == "vina") & d.receptor.isin(["6M2L", "6THA"])]
        d = d[d.ligando.str.match(r"^ORT\d+$")]
        m = d.groupby(["ligando", "receptor"]).score.mean().unstack()
        if m.shape[0] != N_ESPERADO:
            sys.exit("ABORTA: %s tiene %d ligandos ORT, se esperaban %d"
                     % (os.path.basename(ruta), m.shape[0], N_ESPERADO))
        out[prep] = (m["6M2L"] - m["6THA"])
    return pd.DataFrame(out)


def main():
    datos = pd.read_csv(CSV_DATOS)
    datos["lig"] = "ORT" + datos["id"].astype(str)
    smi = dict(zip(datos.lig, datos.smiles))
    hac = dict(zip(datos.lig, datos.hac))

    dl = deltas()
    ligandos = sorted(dl.index, key=lambda s: int(s[3:]))
    if len(ligandos) != N_ESPERADO:
        sys.exit("ABORTA: %d ligandos, se esperaban %d" % (len(ligandos), N_ESPERADO))

    log("TEST DE GEOMETRIA INICIAL -- aplica controles/criterio_geometria.md")
    log("Criterio congelado antes de calcular. Una sola lectura.")
    log("")
    log("Reconstruccion: coordenadas de atomos pesados + ordenes de enlace del")
    log("SMILES + H repuestos y relajados con los pesados fijos (MMFF94s).")
    log("")

    filas = []
    excluidos = []
    for lig in ligandos:
        s = smi[lig]
        mols, motivos = {}, {}
        for prep in PREPS:
            m, por = conformero(lig, prep, s)
            mols[prep] = m
            motivos[prep] = por
        if any(mols[p] is None for p in PREPS):
            faltan = ", ".join("%s: %s" % (p, motivos[p])
                               for p in PREPS if mols[p] is None)
            log("EXCLUIDO %-6s  %s" % (lig, faltan))
            excluidos.append((lig, faltan))
            continue

        # --- x: dispersion de tension
        E = {p: energia(mols[p]) for p in PREPS}
        e0 = min(E.values())
        Erel = {p: E[p] - e0 for p in PREPS}
        disp_E = max(Erel.values()) - min(Erel.values())

        ref = mols["42"]
        # --- S3: RMSD interno frente a la preparacion de produccion
        rmsd = {}
        for p in ("2024", "7"):
            rmsd[p] = rdMolAlign.GetBestRMS(Chem.Mol(mols[p]), Chem.Mol(ref))
        disp_rmsd = max(rmsd.values())

        # --- S1 y S2: Cremer-Pople de los anillos saturados
        anillos = anillos_saturados(Chem.RemoveHs(ref))
        ref_h = Chem.RemoveHs(ref)
        recorrido_theta = 0.0
        recorrido_plegado = 0.0
        cambia_clase = False
        n_anillos = len(anillos)
        detalle = []
        for anillo in anillos:
            thetas, clases, qs, plegados = {}, {}, {}, {}
            ok = True
            for p in PREPS:
                mp = Chem.RemoveHs(mols[p])
                if p == "42":
                    idx = anillo
                else:
                    mapa = emparejar(ref_h, mp)
                    if mapa is None:
                        ok = False
                        break
                    idx = tuple(mapa[i] for i in anillo)
                c = mp.GetConformer()
                coords = [list(c.GetAtomPosition(i)) for i in idx]
                cp = cremer_pople(coords)
                qs[p] = cp["Q"]
                if cp["N"] == 6:
                    thetas[p] = cp["theta"]
                    plegados[p] = cp["theta_plegado"]
                    clases[p] = clase_pucker(cp["theta"], cp["Q"])
                else:
                    thetas[p] = cp["phi2"]
                    plegados[p] = cp["phi2"]
                    clases[p] = "5-anillo"
            if not ok:
                log("AVISO %-6s  no se pudo emparejar un anillo; se omite" % lig)
                continue
            if len(anillo) == 6:
                rec = max(thetas.values()) - min(thetas.values())
                recorrido_theta = max(recorrido_theta, rec)
                recp = max(plegados.values()) - min(plegados.values())
                recorrido_plegado = max(recorrido_plegado, recp)
                if len(set(clases.values())) > 1:
                    cambia_clase = True
                detalle.append("anillo6 theta %s (%s)" % (
                    "/".join("%.0f" % thetas[p] for p in PREPS),
                    "=".join(sorted(set(clases.values())))))

        # --- y: dispersion de Delta
        d = dl.loc[lig]
        disp_delta = float(d.max() - d.min())

        filas.append({
            "ligando": lig,
            "hac": hac[lig],
            "rotables": rdMolDescriptors.CalcNumRotatableBonds(ref_h),
            "n_anillos_sat": n_anillos,
            "E_42": Erel["42"], "E_2024": Erel["2024"], "E_7": Erel["7"],
            "disp_tension": disp_E,
            "delta_42": float(d["42"]), "delta_2024": float(d["2024"]),
            "delta_7": float(d["7"]),
            "disp_delta": disp_delta,
            "rmsd_2024": rmsd["2024"], "rmsd_7": rmsd["7"],
            "disp_rmsd": disp_rmsd,
            "recorrido_theta": recorrido_theta if n_anillos else np.nan,
            "recorrido_theta_plegado": recorrido_plegado if n_anillos else np.nan,
            "cambia_clase_pucker": cambia_clase if n_anillos else None,
        })
        log("%-6s  tension 42/2024/7 = %5.1f /%5.1f /%5.1f  disp %5.2f   "
            "Delta %+6.3f /%+6.3f /%+6.3f  disp %5.3f   RMSD %4.2f/%4.2f  %s"
            % (lig, Erel["42"], Erel["2024"], Erel["7"], disp_E,
               d["42"], d["2024"], d["7"], disp_delta,
               rmsd["2024"], rmsd["7"], "; ".join(detalle)))

    df = pd.DataFrame(filas)
    os.makedirs(os.path.dirname(SALIDA_CSV), exist_ok=True)
    df.to_csv(SALIDA_CSV, index=False)
    log("")
    log("CSV: %s  (%d compuestos)" % (SALIDA_CSV, len(df)))
    if excluidos:
        log("EXCLUIDOS, nombrados: %s" % ", ".join(l for l, _ in excluidos))
    if len(df) != N_ESPERADO:
        log("")
        log("AVISO: el analisis corre sobre %d y no sobre %d. El criterio pide"
            % (len(df), N_ESPERADO))
        log("declarar los excluidos por nombre; estan arriba.")

    x = df.disp_tension.values
    y = df.disp_delta.values

    log("")
    log("=" * 72)
    log("PRIMARIO: Spearman(dispersion de tension, dispersion de Delta)")
    log("=" * 72)
    rho, p = stats.spearmanr(x, y)
    n = len(df)
    # p exacto por permutaciones si el n es chico (trampa 13)
    if n <= 10:
        res = stats.permutation_test((x, y),
                                     lambda a, b: stats.spearmanr(a, b).statistic,
                                     permutation_type="pairings",
                                     n_resamples=0, alternative="two-sided")
        p_rep = res.pvalue
        tipo_p = "exacto por permutaciones"
    else:
        p_rep = p
        tipo_p = "asintotico"
    mde = math.tanh(2.802 / math.sqrt(n - 3))
    log("n = %d   rho = %+.3f   p = %.4f (%s)" % (n, rho, p_rep, tipo_p))
    log("efecto minimo detectable con n = %d, alfa 0.05, potencia 0.80: |rho| ~ %.2f"
        % (n, mde))
    log("umbral congelado: rho >= %.2f Y p < %.2f Y rho positivo"
        % (UMBRAL_RHO, UMBRAL_P))

    log("")
    log("Sensibilidad, n = 18 (los que tienen SI definido):")
    con_si = set(datos.loc[datos.SI_GLUT1_over_PfHT.notna(), "lig"])
    d18 = df[df.ligando.isin(con_si)]
    if len(d18) >= 4:
        r18, p18 = stats.spearmanr(d18.disp_tension, d18.disp_delta)
        log("  n = %d   rho = %+.3f   p = %.4f" % (len(d18), r18, p18))

    log("")
    log("=" * 72)
    log("SECUNDARIOS (ninguno se reporta solo)")
    log("=" * 72)
    s1 = df[df.recorrido_theta.notna()]
    if len(s1) >= 4:
        r1, pp1 = stats.spearmanr(s1.recorrido_theta, s1.disp_delta)
        log("S1  recorrido de theta (Cremer-Pople) vs disp. de Delta:")
        log("    n = %d   rho = %+.3f   p = %.4f" % (len(s1), r1, pp1))
        r1b, pp1b = stats.spearmanr(s1.recorrido_theta_plegado, s1.disp_delta)
        log("    DIAGNOSTICO, fuera del criterio congelado: con theta plegado a")
        log("    [0, 90], que mide forma e ignora si la silla se invirtio,")
        log("    rho = %+.3f   p = %.4f." % (r1b, pp1b))
        log("    Si las dos cifras difieren mucho, parte del recorrido de S1 son")
        log("    inversiones de silla, que son la MISMA forma. Se reportan juntas.")
    else:
        log("S1  no hay suficientes compuestos con anillo saturado de 6")

    s2 = df[df.cambia_clase_pucker.notna()]
    if len(s2) >= 4 and s2.cambia_clase_pucker.nunique() == 2:
        a = s2.loc[s2.cambia_clase_pucker == True, "disp_delta"].values
        b = s2.loc[s2.cambia_clase_pucker == False, "disp_delta"].values
        u, pu = stats.mannwhitneyu(a, b, alternative="two-sided", method="exact")
        log("S2  cambian de clase de pucker: %d (mediana disp. Delta %.3f)"
            % (len(a), np.median(a)))
        log("    no cambian:                 %d (mediana %.3f)"
            % (len(b), np.median(b)))
        log("    Mann-Whitney U = %.1f, p exacto = %.4f" % (u, pu))
    else:
        log("S2  no hay los dos grupos; no se puede comparar")

    r3, p3 = stats.spearmanr(df.disp_rmsd, df.disp_delta)
    log("S3  dispersion del RMSD interno vs disp. de Delta  (CONTROL DE")
    log("    ESPECIFICIDAD):  n = %d   rho = %+.3f   p = %.4f"
        % (len(df), r3, p3))

    log("")
    log("=" * 72)
    log("CONTROLES DE CONFUSION")
    log("=" * 72)
    rc, pc = spearman_parcial(x, y, [df.hac.values, df.rotables.values])
    log("C1  parcial controlando atomos pesados y enlaces rotables:")
    log("    rho_parcial = %+.3f   p = %.4f" % (rc, pc))
    log("    (crudo %+.3f)" % rho)
    sin_anillo = df[df.n_anillos_sat == 0]
    log("C2  sin anillo saturado de 5 o 6: %d compuestos%s"
        % (len(sin_anillo),
           (" (" + ", ".join(sin_anillo.ligando) + ")") if len(sin_anillo) else ""))
    log("    siguen DENTRO del primario, como manda el criterio")

    log("")
    log("=" * 72)
    log("VEREDICTO, aplicando el criterio congelado")
    log("=" * 72)
    if rho >= UMBRAL_RHO and p_rep < UMBRAL_P:
        rama = "A"
        txt = ("RAMA A. El mecanismo se sostiene en el conjunto completo. Entra "
               "en 3.8 como resultado medido sobre los 21 y la tabla de los "
               "cuatro compuestos se retira. 2.7 recibe una desviacion nueva: "
               "criterio propio congelado, pero post hoc frente a la "
               "pre-especificacion original.")
    elif (0.30 <= rho < UMBRAL_RHO) or (rho >= UMBRAL_RHO and p_rep >= UMBRAL_P):
        rama = "B"
        txt = ("RAMA B. Solo sugerente. Una frase en la Discusion con la cifra y "
               "diciendo que NO alcanza el umbral fijado de antemano. Nada en el "
               "Abstract ni en las Conclusiones. La tabla de los cuatro no se "
               "promueve.")
    else:
        rama = "C"
        txt = ("RAMA C. El mecanismo NO generaliza. La observacion de los cuatro "
               "compuestos se declara un subconjunto seleccionado que no se "
               "sostiene en el conjunto completo y se retira de todas partes. El "
               "paper se queda con la magnitud de la varianza de preparacion, que "
               "ya esta establecida y no depende de este test.")
    log(txt)

    log("")
    log("RAMA D (transversal): el control de especificidad S3 da rho = %+.3f "
        "frente al %+.3f de la tension." % (r3, rho))
    if abs(r3) >= abs(rho):
        log("    S3 correlaciona IGUAL O MAS que la tension: lo que se afirme se")
        log("    formula como 'la geometria de partida', NO como 'la tension del")
        log("    anillo'. Los datos no distinguen una de la otra.")
    else:
        log("    La tension correlaciona mas que el RMSD crudo, asi que se puede")
        log("    hablar de tension y no solo de geometria. Reportar las dos.")

    log("")
    log("Recordatorio del criterio, va al texto salga lo que salga: con n = %d el"
        % n)
    log("efecto minimo detectable es |rho| ~ %.2f, asi que un nulo dice que no hay"
        % mde)
    log("un efecto FUERTE, no que no haya efecto.")

    with open(SALIDA_LOG, "w", encoding="utf-8") as f:
        f.write("\n".join(_log_lineas) + "\n")
    print("\nLog: %s" % SALIDA_LOG)
    return 0


if __name__ == "__main__":
    sys.exit(main())
