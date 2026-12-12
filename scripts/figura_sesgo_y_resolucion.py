#!/usr/bin/env python3
"""Figura: cuando la resta cancela el sesgo por tamano, y cuando no.

Correr desde la raiz PfHT1_paper:

    python scripts/figura_sesgo_y_resolucion.py
    python scripts/figura_sesgo_y_resolucion.py --conjunto-publicado

Entradas : produccion/puntajes_largo.csv, datos/ortiz2015_pfht.csv,
           datos/th_series.csv
Salida   : figuras/mecanismo_sesgo_y_resolucion.png
Estilo   : scripts/estilo_figuras.py (Times New Roman)

CONJUNTO DE HUANG. Por omision usa el conjunto PRIMARIO, n = 57: los
glucoconjugados de th_series.csv con estructura verificada contra su SMILES, sin
C3361 (la nota de th_series.csv dice no usarlo en correlaciones). Incluye el 2s,
que se redockeo el 11 dic con el protocolo de produccion despues de la colision
de nombres (ver CORRECCION_HUANG.md); sus puntajes salen de
produccion/puntajes_2s_huang.csv. Con --sin-recuperado da el conjunto de 56 que
es la sensibilidad declarada en 3.7, o sea como estaba antes de cerrar la
omision. Con --conjunto-publicado intenta reproducir el n = 63 de la version anterior, que
incluia cinco compuestos propios y C3361. ATENCION: esas filas se retiraron de
puntajes_largo.csv el 11 dic (los compuestos propios se reservan para otro
trabajo), asi que ese modo YA NO se puede reproducir desde el repositorio. Ahora
busca el respaldo local puntajes_largo.csv.bak_antes_sacar_propios, que no esta
publicado, y si no lo encuentra se detiene en vez de devolver un n intermedio.
Sirve para comparar en local, nunca para publicar.

Paneles:
  a  rho(puntaje absoluto, atomos pesados) por receptor, los dos conjuntos.
  b  rho(Delta, atomos pesados) por par, con el bootstrap pareado de la
     diferencia entre las dos respuestas al tamano (10.000, semilla 1).
  c  Spearman parcial(-puntaje, pEC50 | atomos pesados, clogP) frente a
     resolucion cristalografica. EXPLORATORIO, n = 5 receptores.

Variables de entorno opcionales: PFHT1_RAIZ, PFHT1_FIGURAS.
"""
import argparse
import csv
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen
from itertools import permutations

from scipy.stats import rankdata, spearmanr, t as tdist

RDLogger.DisableLog("rdApp.*")

RAIZ = Path(os.environ.get("PFHT1_RAIZ", Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from estilo_figuras import escribir_leyenda, GRIS, META, NEGRO, TRAMA, aplicar  # noqa: E402

FIGDIR = Path(os.environ.get("PFHT1_FIGURAS", RAIZ / "figuras"))
SALIDA = FIGDIR / "mecanismo_sesgo_y_resolucion.png"

RECEPTORES = ["6M2L", "6M20", "6THA", "7CRZ", "4ZW9"]
PROTEINA = {"6M2L": "PfHT1", "6M20": "PfHT1", "6THA": "hGLUT1",
            "7CRZ": "hGLUT3", "4ZW9": "hGLUT3"}
# Par cuya significancia depende de la preparacion: 2 de 3 (adenda de
# controles/criterio_repreparacion.md, cerrada el 11 dic).
PAR_CONDICIONADO = ("Ortiz", "6M2L")

RESOLUCION = {"6M2L": 3.70, "6M20": 2.60, "6THA": 2.40, "7CRZ": 2.30, "4ZW9": 1.50}
EXCLUIR_PRIMARIO = {"C3361"}
EXCLUIR_SIN_RECUPERADO = {"C3361", "2s"}
PROPIOS = ["A1", "A2", "A10", "D01", "Z5"]
N_BOOT, SEMILLA = 10000, 1


def pdbqt_propio(lid):
    """Los compuestos propios llevan prefijo de conjunto P_ desde el 11 dic, para que
    no puedan volver a colisionar con un id de Huang que solo difiera en mayusculas.
    Se acepta el nombre nuevo y el viejo, en ese orden."""
    base = RAIZ / "docking_local" / "ligands_ext"
    for nombre in ("P_%s.pdbqt" % lid, "%s.pdbqt" % lid):
        q = base / nombre
        if q.exists():
            return q
    sys.exit("No encuentro el .pdbqt del compuesto propio %r (ni P_%s.pdbqt ni "
             "%s.pdbqt). Sin el no se puede contar sus atomos pesados."
             % (lid, lid, lid))


def cargar(publicado, sin_recuperado=False):
    csv_puntajes = RAIZ / "produccion" / "puntajes_largo.csv"
    if publicado:
        bak = RAIZ / "produccion" / "puntajes_largo.csv.bak_antes_sacar_propios"
        if not bak.exists():
            sys.exit(
                "--conjunto-publicado reproduce las cifras de las versiones internas "
                "anteriores, y para eso necesita la fila del 2s tal como estaba "
                "entonces, con los puntajes del compuesto propio 2S. Esa fila se "
                "retiro de puntajes_largo.csv el 11 dic 2026.\n"
                "El respaldo local que la tiene es\n"
                "  produccion/puntajes_largo.csv.bak_antes_sacar_propios\n"
                "y no esta en el repositorio. Sin el no se puede reproducir, y este "
                "modo se detiene en vez de dar una cifra enganosa.\n"
                "Nota: el conjunto de entonces era n = 57, el mismo de ahora. El 63 "
                "del pie era el numero de ligandos preparados, no el del analisis.")
        print("AVISO: --conjunto-publicado esta leyendo el respaldo NO PUBLICADO\n"
              "       produccion/puntajes_largo.csv.bak_antes_sacar_propios\n"
              "       Es para comparar en local. No publicar nada que salga de aqui.")
        csv_puntajes = bak
    d = pd.read_csv(csv_puntajes)
    extra = RAIZ / "produccion" / "puntajes_2s_huang.csv"
    if not publicado:
        if not extra.exists():
            sys.exit("Falta produccion/puntajes_2s_huang.csv, que lleva los puntajes "
                     "del compuesto recuperado. Corre antes:\n"
                     "    python produccion\\run_2s_huang.py")
        d = pd.concat([d, pd.read_csv(extra)], ignore_index=True)
    m = (d[d.funcion == "vina"].groupby(["ligando", "receptor"])["score"]
         .mean().unstack())

    o = pd.read_csv(RAIZ / "datos" / "ortiz2015_pfht.csv")
    o["lig"] = "ORT" + o["id"].astype(str)
    ortiz = {r.lig: int(r.hac) for r in o.itertuples()}

    filas = list(csv.DictReader(open(RAIZ / "datos" / "th_series.csv")))
    info = {r["id"]: r for r in filas}
    if publicado:
        huang = [r["id"] for r in filas if r["id"] not in EXCLUIR_PRIMARIO]
    else:
        excl = EXCLUIR_SIN_RECUPERADO if sin_recuperado else EXCLUIR_PRIMARIO
        huang = [r["id"] for r in filas if r["id"] not in excl]
    hac, clogp = {}, {}
    for lid in huang:
        sm = info.get(lid, {}).get("smiles", "").strip()
        if sm:
            mol = Chem.MolFromSmiles(sm)
            hac[lid] = mol.GetNumHeavyAtoms()
            clogp[lid] = Crippen.MolLogP(mol)
        else:                      # compuestos propios: no hay SMILES publicado
            hac[lid] = contar_pesados(pdbqt_propio(lid))
    pedidos = len(huang)
    huang = [l for l in huang if l in m.index]
    esperado = 57 if (publicado or not sin_recuperado) else 56
    if len(huang) != esperado:
        sys.exit("El conjunto de Huang quedo en n = %d y se esperaba %d (de %d ids "
                 "pedidos). Alguna fila falta en el CSV de puntajes. No sigo: una "
                 "cifra con el n equivocado es peor que ninguna."
                 % (len(huang), esperado, pedidos))
    return m, ortiz, huang, hac, clogp, info


def contar_pesados(path):
    n = 0
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")) and not l[12:16].strip().upper().startswith("H"):
            n += 1
    return n


def p_permutacion(x, y):
    """p de dos colas exacto, enumerando las n! ordenaciones. Con n = 5 son 120.

    Con cinco puntos el p asintotico que devuelve spearmanr no es fiable: para
    rho = -0.90 da 0.037 cuando el exacto es 0.083, y el p exacto mas pequeno que
    cinco puntos pueden dar es 0.017. El manuscrito reporta el exacto.
    """
    r0 = abs(spearmanr(x, y).statistic)
    tot = cnt = 0
    for perm in permutations(y):
        tot += 1
        if abs(spearmanr(x, perm).statistic) >= r0 - 1e-12:
            cnt += 1
    return cnt / tot, cnt, tot


def parcial(x, y, controles):
    M = np.column_stack([rankdata(x), rankdata(y)] + [rankdata(c) for c in controles])
    Pm = np.linalg.inv(np.corrcoef(M, rowvar=False))
    r = -Pm[0, 1] / np.sqrt(Pm[0, 0] * Pm[1, 1])
    gl = len(x) - 2 - len(controles)
    tv = r * np.sqrt(gl / max(1e-12, 1 - r * r))
    return r, 2 * tdist.sf(abs(tv), gl)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--conjunto-publicado", action="store_true",
                    help="intenta reproducir el conjunto anterior desde el respaldo local")
    ap.add_argument("--sin-recuperado", action="store_true",
                    help="conjunto de 56, sin el 2s: la sensibilidad declarada en 3.7")
    args = ap.parse_args()
    m, ortiz, huang, hac_h, clogp, info = cargar(args.conjunto_publicado,
                                                 args.sin_recuperado)

    ligs_o = [l for l in ortiz if l in m.index]
    h_o = np.array([ortiz[l] for l in ligs_o], float)
    h_h = np.array([hac_h[l] for l in huang], float)
    etiqueta_h = "Huang (n = %d)" % len(huang)
    etiqueta_o = "Ortiz (n = %d)" % len(ligs_o)
    etiq = (" ANTERIOR, desde el respaldo local" if args.conjunto_publicado
            else " sin el compuesto recuperado (sensibilidad)" if args.sin_recuperado
            else " primario")
    print("conjunto de Huang: %d%s, atomos pesados %d-%d"
          % (len(huang), etiq, h_h.min(), h_h.max()))

    # ---- panel a: rho(puntaje, HAC)
    t8 = {}
    for rec in RECEPTORES:
        t8[("Ortiz", rec)] = spearmanr(m.loc[ligs_o, rec].to_numpy(), h_o)[0]
        t8[("Huang", rec)] = spearmanr(m.loc[huang, rec].to_numpy(), h_h)[0]
    print("\npanel a  rho(puntaje, HAC)")
    for rec in RECEPTORES:
        print("  %-5s Huang %+.3f   Ortiz %+.3f" % (rec, t8[("Huang", rec)],
                                                    t8[("Ortiz", rec)]))

    # ---- panel b: rho(Delta, HAC) y bootstrap pareado de la diferencia
    rng = np.random.default_rng(SEMILLA)
    pares, t9, boot = [], {}, {}
    for conj, ligs, hh in (("Ortiz", ligs_o, h_o), ("Huang", huang, h_h)):
        for pf in ("6M2L", "6M20"):
            delta = (m.loc[ligs, pf] - m.loc[ligs, "6THA"]).to_numpy()
            t9[(conj, pf)] = spearmanr(delta, hh)[0]
            a = m.loc[ligs, pf].to_numpy()
            b = m.loc[ligs, "6THA"].to_numpy()
            obs = spearmanr(a, hh)[0] - spearmanr(b, hh)[0]
            n = len(ligs)
            reps = np.empty(N_BOOT)
            for i in range(N_BOOT):
                idx = rng.integers(0, n, n)
                reps[i] = (spearmanr(a[idx], hh[idx])[0]
                           - spearmanr(b[idx], hh[idx])[0])
            lo, hi = np.percentile(reps, [2.5, 97.5])
            p = 2 * min((reps <= 0).mean(), (reps >= 0).mean())
            boot[(conj, pf)] = (obs, lo, hi, p)
            pares.append((conj, pf))
    print("\npanel b  rho(Delta, HAC) y bootstrap pareado vs 6THA")
    for k in pares:
        o_, lo, hi, p = boot[k]
        print("  %-5s %-5s  rho(Delta,HAC) %+.3f | dif %+.3f IC [%+.3f, %+.3f] p %.3f"
              % (k[0], k[1], t9[k], o_, lo, hi, p))

    # ---- panel c: potencia frente a resolucion (exploratorio)
    sinc = [l for l in huang if info.get(l, {}).get("cens_3D7") == "0"
            and info.get(l, {}).get("EC50_3D7_uM", "").strip()]
    pec = np.array([-np.log10(float(info[l]["EC50_3D7_uM"]) * 1e-6) for l in sinc])
    hc = np.array([hac_h[l] for l in sinc], float)
    cl = np.array([clogp[l] for l in sinc], float)
    t11 = {}
    for rec in RECEPTORES:
        t11[rec] = parcial(-m.loc[sinc, rec].to_numpy(), pec, [hc, cl])
    rho_res = spearmanr([RESOLUCION[r] for r in RECEPTORES],
                        [t11[r][0] for r in RECEPTORES])
    print("\npanel c  parcial(-puntaje, pEC50 | HAC, clogP), n = %d" % len(sinc))
    for rec in RECEPTORES:
        print("  %-5s %+.3f (p %.4f)" % (rec, *t11[rec]))
    x_res = [RESOLUCION[r] for r in RECEPTORES]
    y_des = [t11[r][0] for r in RECEPTORES]
    p_ex, cnt, tot = p_permutacion(x_res, y_des)
    print("  rho(resolucion, desempeno) = %+.2f   p asintotico %.3f   "
          "p EXACTO 2 colas %.4f (%d/%d)   n = 5"
          % (rho_res[0], rho_res[1], p_ex, cnt, tot))
    print("  p exacto mas pequeno posible con n = 5: %.4f" % (2.0 / tot))
    print("  orden por desempeno: %s"
          % " > ".join(sorted(RECEPTORES, key=lambda k: t11[k][0], reverse=True)))
    print("  NOTA: con n = 5 el asintotico no es fiable. El manuscrito reporta el exacto.")

    # ================================================================ dibujo
    aplicar()
    fig, (axa, axb, axc) = plt.subplots(1, 3, figsize=(7.2, 2.9))

    # a
    ys = np.arange(len(RECEPTORES))[::-1]
    axa.axvline(0, color=GRIS, lw=0.7)
    for y, rec in zip(ys, RECEPTORES):
        axa.plot([t8[("Huang", rec)], t8[("Ortiz", rec)]], [y, y],
                 color=TRAMA, lw=2.5, zorder=1, solid_capstyle="round")
        axa.scatter([t8[("Huang", rec)]], [y], s=26, color=NEGRO, zorder=3)
        axa.scatter([t8[("Ortiz", rec)]], [y], s=26, facecolors="none",
                    edgecolors=NEGRO, linewidths=0.9, zorder=3)
    axa.set_yticks(ys)
    axa.set_yticklabels(["%s\n%s" % (r, PROTEINA[r]) for r in RECEPTORES])
    axa.set_xlabel("ρ(score, heavy atoms)")
    axa.set_title("a", loc="left", fontweight="bold")
    axa.scatter([], [], s=26, color=NEGRO, label=etiqueta_h)
    axa.scatter([], [], s=26, facecolors="none", edgecolors=NEGRO, linewidths=0.9,
                label=etiqueta_o)
    axa.legend(loc="upper right", handletextpad=0.4, borderaxespad=0.2)

    # b
    yb = np.arange(len(pares))[::-1]
    axb.axvline(0, color=GRIS, lw=0.7)
    for y, k in zip(yb, pares):
        o_, lo, hi, p = boot[k]
        sig = p < 0.05
        axb.plot([lo, hi], [y, y], color=NEGRO if sig else GRIS,
                 lw=1.4 if sig else 0.9, zorder=2, solid_capstyle="butt")
        axb.scatter([o_], [y], s=30 if sig else 22,
                    color=NEGRO if sig else "none",
                    edgecolors=NEGRO if sig else GRIS, linewidths=0.9, zorder=3)
        etq = "ρ(Δ, size) %+.2f" % t9[k]
        # El unico par significativo lo es en 2 de 3 preparaciones (seccion
        # 3.6). Sin esta marca la figura afirma mas que el texto.
        if sig and k == PAR_CONDICIONADO:
            etq += "\npreparation-dependent: 2 of 3"
        axb.annotate(etq, xy=(hi, y), xytext=(5, 0),
                     textcoords="offset points", color=META, fontsize=8,
                     ha="left", va="center")
    axb.set_yticks(yb)
    axb.set_yticklabels(["%s\n%s − 6THA" % (c, pf) for c, pf in pares])
    axb.set_xlabel("difference in ρ(score, heavy atoms)")
    axb.set_title("b", loc="left", fontweight="bold")
    axb.set_xlim(axb.get_xlim()[0], axb.get_xlim()[1] + 0.95)

    # c
    xr = np.array([RESOLUCION[r] for r in RECEPTORES])
    yr = np.array([t11[r][0] for r in RECEPTORES])
    axc.axhline(0, color=GRIS, lw=0.7)
    # desplazamientos elegidos a mano: 6THA y 6M20 casi se tocan
    DESP = {"4ZW9": (0, 8, "center"), "7CRZ": (0, 8, "center"),
            "6THA": (-4, 7, "right"), "6M20": (5, -12, "left"),
            "6M2L": (0, 8, "center")}
    for rec, x, y in zip(RECEPTORES, xr, yr):
        sig = t11[rec][1] < 0.05
        axc.scatter([x], [y], s=30, color=NEGRO if sig else "none",
                    edgecolors=NEGRO, linewidths=0.9, zorder=3)
        dx, dy, ha = DESP[rec]
        axc.annotate(rec, xy=(x, y), xytext=(dx, dy), textcoords="offset points",
                     color=META, fontsize=8, ha=ha)
    axc.set_xlabel("crystallographic resolution (Å)")
    axc.set_ylabel("partial ρ(−score, pEC50)")
    axc.set_xticks([1.5, 2.0, 2.5, 3.0, 3.5])
    axc.set_title("c", loc="left", fontweight="bold")
    axc.annotate("↑ better ranking\nfilled: p < 0.05\nn = %d compounds\n"
                 "ρ = %+.2f, exact p = %.2f" % (len(sinc), rho_res[0], p_ex),
                 xy=(0.02, 0.03), xycoords="axes fraction", color=META,
                 fontsize=8, ha="left", va="bottom")

    for ax in (axa, axb, axc):
        ax.margins(0.09)
    axc.margins(x=0.12, y=0.18)
    fig.tight_layout()
    escribir_leyenda(
        "Figure D. Subtraction cancels size dependence only when both sites "
        "respond to size alike.",
        ["**a**, Spearman ρ between docking score and heavy-atom count, by "
         "receptor, in each compound set. One chemotype gives one response "
         "across all five receptors; the other gives five different ones, so "
         "the size dependence of a score is a property of the "
         "receptor–chemotype pairing and not of the scoring function alone.",
         "**b**, the paired bootstrap difference in that correlation between "
         "each PfHT1 model and hGLUT1 6THA, with 95% percentile intervals. Of "
         "four pairs, one differs significantly, and it is the one pair in "
         "which Δ tracks molecular size (ρ(Δ, size) annotated at the right).",
         "**c**, exploratory: the partial correlation between −score and "
         "measured pEC50, controlling for size and clogP, against the "
         "crystallographic resolution of each receptor."],
        "The significant pair in **b** reaches p < 0.05 in two of the three "
        "independent ligand preparations, as marked; the third does not, and "
        "the estimate ranges from ρ(Δ, size) = −0.80 to −0.17 across them "
        "(Section 3.6). With n = 21 the intervals overlap, so the three "
        "estimates cannot be said to differ; what can be said is that this "
        "diagnosis is not stable to how the ligands were prepared, and it "
        "should be run on several preparations. Panel **c** is exploratory and "
        "nothing is concluded from it: with five points the smallest attainable "
        "exact p is 0.0167, the observed trend is not significant, and the "
        "ranking of two receptors reverses on the inclusion of a single "
        "compound.")
    FIGDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(SALIDA)
    plt.close(fig)
    print("\nescrito %s" % SALIDA)


if __name__ == "__main__":
    main()
