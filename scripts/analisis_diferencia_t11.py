#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Punto (a) de la revision externa: prueba de DIFERENCIA para 6M2L en la
Tabla 11, en vez de comparar un resultado significativo con uno que no lo es.

El problema que arregla. Hoy la Discusion dice que 6M2L es el unico receptor
que no ordena la potencia, apoyandose en que su parcial no alcanza
significancia mientras las otras cuatro si. Eso es la MISMA falacia que ya se
corrigio en la Tabla 10: "significativo aqui y no alli" no es una prueba de que
las dos cantidades difieran. Lo que hay que probar es la DIFERENCIA.

Correr desde la raiz, en el Python de WINDOWS (hace falta rdkit para el clogP):

    python scripts\\analisis_diferencia_t11.py

Opciones: --sin-recuperado usa el conjunto de 56/51 de la sensibilidad.
Escribe resultados/diferencia_tabla11.csv y .txt

DECISIONES DE METODO, que son lo que la revision dejaba abierto. Se declaran
aqui y hay que declararlas en Metodos:

1. PAREADO POR COMPUESTO. Cada replica remuestrea los indices de compuesto una
   vez y recalcula LAS DOS parciales sobre ese mismo remuestreo. Pareado es lo
   correcto porque las dos parciales salen de los mismos compuestos; sin parear
   se infla la varianza de la diferencia.

2. LOS CONTROLES SE RECALCULAN DENTRO DE CADA REPLICA. Si se fijaran los rangos
   de HAC y clogP del conjunto completo, el estadistico remuestreado no seria la
   misma parcial, y el IC no cubriria lo que dice cubrir.

3. PERCENTIL, 10.000 REMUESTREOS, SEMILLA 1. Identico al bootstrap pareado de la
   Tabla 10, para que las dos tablas sean comparables.
   OJO AL ESCRIBIRLO: los IC del desenlace primario son BCa; este, como el de la
   Tabla 10, es por percentiles. Metodos tiene que decir cual usa cada tabla.

4. CUATRO COMPARACIONES: se reporta el p NOMINAL y ademas el de Holm. El nominal
   por comparabilidad con la Tabla 10, que tampoco corrige; el de Holm para que
   el lector vea si la conclusion depende de corregir. Si los dos coinciden en
   el veredicto, se dice; si no, manda el de Holm y asi se escribe.

Cada diferencia es, por construccion, la RESTA DE DOS ENTRADAS DE LA TABLA 11,
asi que el lector puede comprobar la estimacion puntual a mano. El script lo
verifica y lo imprime, igual que se hizo con el pie de la Tabla 10.
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np

RAIZ = Path(os.environ.get("PFHT1_RAIZ", Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

# se importan de la figura para que las definiciones NO puedan divergir
from figura_sesgo_y_resolucion import (  # noqa: E402
    cargar, parcial, RECEPTORES, RESOLUCION, N_BOOT, SEMILLA)

REFERENCIA = "6M2L"


def holm(ps):
    """p ajustados de Holm, mismo orden que la entrada."""
    n = len(ps)
    orden = sorted(range(n), key=lambda i: ps[i])
    aj = [0.0] * n
    corriente = 0.0
    for k, i in enumerate(orden):
        v = (n - k) * ps[i]
        corriente = max(corriente, v)
        aj[i] = min(1.0, corriente)
    return aj


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sin-recuperado", action="store_true",
                    help="conjunto de 56/51 de la sensibilidad, sin el 2s")
    args = ap.parse_args()

    m, ortiz, huang, hac_h, clogp, info = cargar(False, args.sin_recuperado)

    # mismo subconjunto sin censurar que la Tabla 11
    sinc = [l for l in huang if info.get(l, {}).get("cens_3D7") == "0"
            and info.get(l, {}).get("EC50_3D7_uM", "").strip()]
    pec = np.array([-np.log10(float(info[l]["EC50_3D7_uM"]) * 1e-6) for l in sinc])
    hc = np.array([hac_h[l] for l in sinc], float)
    cl = np.array([clogp[l] for l in sinc], float)
    n = len(sinc)

    lineas = []

    def log(t=""):
        print(t)
        lineas.append(t)

    log("PRUEBA DE DIFERENCIA PARA %s EN LA TABLA 11" % REFERENCIA)
    log("punto (a) de la revision externa del 11 dic")
    log("")
    log("n = %d compuestos sin censurar   %d remuestreos   semilla %d"
        % (n, N_BOOT, SEMILLA))
    log("estadistico: parcial(-puntaje, pEC50 | HAC, clogP)")
    log("pareado por compuesto; controles recalculados en cada replica;")
    log("IC por percentiles, igual que la Tabla 10")
    log("")

    # parciales observadas = Tabla 11
    punt = {r: -m.loc[sinc, r].to_numpy() for r in RECEPTORES}
    t11 = {r: parcial(punt[r], pec, [hc, cl]) for r in RECEPTORES}
    log("Tabla 11 recalculada aqui (tiene que coincidir con el manuscrito):")
    for r in RECEPTORES:
        log("  %-5s  %+.3f  (p %.4f)   resolucion %.2f A"
            % (r, t11[r][0], t11[r][1], RESOLUCION[r]))
    log("")

    otros = [r for r in RECEPTORES if r != REFERENCIA]
    rng = np.random.default_rng(SEMILLA)

    # un solo juego de indices por replica, compartido por las cuatro
    # comparaciones: asi las cuatro son el MISMO remuestreo y son comparables
    idxs = [rng.integers(0, n, n) for _ in range(N_BOOT)]

    res = {}
    for r in otros:
        obs = t11[REFERENCIA][0] - t11[r][0]
        resta = t11[REFERENCIA][0] - t11[r][0]
        reps = np.empty(N_BOOT)
        reps[:] = np.nan
        degen = 0
        for i, idx in enumerate(idxs):
            try:
                a = parcial(punt[REFERENCIA][idx], pec[idx], [hc[idx], cl[idx]])[0]
                b = parcial(punt[r][idx], pec[idx], [hc[idx], cl[idx]])[0]
            except (np.linalg.LinAlgError, ValueError, ZeroDivisionError):
                degen += 1
                continue
            if not (np.isfinite(a) and np.isfinite(b)):
                degen += 1
                continue
            reps[i] = a - b
        buenas = reps[np.isfinite(reps)]
        if len(buenas) < N_BOOT * 0.9:
            log("ABORTA: %s dio solo %d replicas utiles de %d. Con tantas "
                "degeneradas el IC no es fiable." % (r, len(buenas), N_BOOT))
            return 1
        lo, hi = np.percentile(buenas, [2.5, 97.5])
        p = 2 * min((buenas <= 0).mean(), (buenas >= 0).mean())
        p = min(1.0, p)
        res[r] = dict(obs=obs, resta=resta, lo=lo, hi=hi, p=p,
                      degen=degen, n_rep=len(buenas))

    ps = [res[r]["p"] for r in otros]
    ajust = holm(ps)
    for r, pa in zip(otros, ajust):
        res[r]["p_holm"] = pa

    log("DIFERENCIAS: parcial(%s) - parcial(otro)" % REFERENCIA)
    log("")
    log("%-6s %8s %8s %18s %9s %9s" % ("otro", "dif", "resta", "IC95",
                                        "p nominal", "p Holm"))
    for r in otros:
        d = res[r]
        log("%-6s %+8.3f %+8.3f  [%+.3f, %+.3f] %9.4f %9.4f"
            % (r, d["obs"], d["resta"], d["lo"], d["hi"], d["p"], d["p_holm"]))
    log("")
    coinciden = all((res[r]["p"] < 0.05) == (res[r]["p_holm"] < 0.05)
                    for r in otros)
    log("La columna 'resta' es la diferencia de dos entradas de la Tabla 11, o")
    log("sea comprobable a mano; coincide con 'dif' por construccion.")
    log("")
    n_sig = sum(1 for r in otros if res[r]["p"] < 0.05)
    n_sig_h = sum(1 for r in otros if res[r]["p_holm"] < 0.05)
    log("significativas al 0.05: %d de 4 nominal, %d de 4 con Holm"
        % (n_sig, n_sig_h))
    log("nominal y Holm %s en el veredicto"
        % ("COINCIDEN" if coinciden else "NO COINCIDEN, manda Holm"))
    log("")
    log("COMO ESCRIBIRLO")
    if n_sig_h == 0:
        log("  Ninguna diferencia alcanza significancia. Entonces la afirmacion")
        log("  de que %s se comporta distinto de los demas NO esta sostenida por")
        log("  una prueba de diferencia, y hay que decir exactamente eso: su")
        log("  parcial es la unica negativa y la unica que no alcanza")
        log("  significancia por si sola, pero los datos no permiten afirmar que")
        log("  difiera de las otras. Es la misma correccion que se aplico a la")
        log("  Tabla 10, y toca aplicarla aqui aunque reste fuerza al parrafo.")
    elif n_sig_h == len(otros):
        log("  Las cuatro diferencias son significativas. La afirmacion queda")
        log("  sostenida por una prueba de diferencia y no por la falacia.")
    else:
        log("  Resultado mixto: solo algunas diferencias son significativas.")
        log("  Hay que nombrar CUALES y no generalizar a 'se comporta distinto'.")
    log("")
    log("  En los tres casos: declarar en Metodos el pareado, el recalculo de")
    log("  controles, el percentil frente al BCa del primario, y que hay cuatro")
    log("  comparaciones con el p nominal y el de Holm a la vista.")

    sal = RAIZ / "resultados"
    sal.mkdir(exist_ok=True)
    with open(sal / "diferencia_tabla11.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lineas) + "\n")
    import csv as _csv
    with open(sal / "diferencia_tabla11.csv", "w", newline="",
              encoding="utf-8") as f:
        w = _csv.writer(f)
        w.writerow(["referencia", "otro", "parcial_ref", "parcial_otro",
                    "diferencia", "ic_lo", "ic_hi", "p_nominal", "p_holm",
                    "n", "n_remuestreos", "replicas_degeneradas"])
        for r in otros:
            d = res[r]
            w.writerow([REFERENCIA, r, "%.4f" % t11[REFERENCIA][0],
                        "%.4f" % t11[r][0], "%.4f" % d["obs"],
                        "%.4f" % d["lo"], "%.4f" % d["hi"],
                        "%.4f" % d["p"], "%.4f" % d["p_holm"],
                        n, d["n_rep"], d["degen"]])
    print("\n%s" % (sal / "diferencia_tabla11.txt"))
    print("%s" % (sal / "diferencia_tabla11.csv"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
