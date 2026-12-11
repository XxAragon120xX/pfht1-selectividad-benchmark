#!/usr/bin/env python3
"""Lanza la tercera preparacion y encadena todo el analisis en el mismo trabajo,
para no desperdiciar la corrida. La salida va en vivo a la consola y a la vez a
produccion/log_tercera_preparacion.txt, asi que se puede cerrar el chat y
revisar el log despues.

    python produccion\\run_tercera_preparacion.py

Pasos: 126 corridas (semilla de confomero 7) -> desenlace primario -> varianza
de preparacion compuesto por compuesto -> cambios de signo contra la nula de
ruido de semilla -> comparacion de las tres preparaciones, aplicando la adenda
de controles/criterio_repreparacion.md.
"""
import os, subprocess, sys, time

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOG = os.path.join(RAIZ, "produccion", "log_tercera_preparacion.txt")
PY = sys.executable
PASOS = [
    ("tercera preparacion, 126 corridas",
     [PY, os.path.join("produccion", "run_repreparacion.py"), "7"]),
    ("desenlace primario sobre la tercera preparacion",
     [PY, os.path.join("scripts", "analisis_primario.py"),
      os.path.join("produccion", "puntajes_reprep7.csv")]),
    ("varianza de preparacion, compuesto por compuesto",
     [PY, os.path.join("scripts", "analisis_reprep.py"), "7"]),
    ("cambios de signo contra la nula de ruido de semilla",
     [PY, os.path.join("scripts", "reprep_nulo.py"), "7"]),
    ("comparacion de las tres preparaciones y adenda del criterio",
     [PY, os.path.join("scripts", "comparar_preparaciones.py")]),
]

with open(LOG, "w", encoding="utf-8", buffering=1) as lg:
    def di(s=""):
        print(s, flush=True)
        lg.write(s + "\n")

    di("=" * 78)
    di("TERCERA PREPARACION Y ANALISIS ENCADENADO")
    di("inicio: " + time.strftime("%Y-%m-%d %H:%M:%S"))
    di("criterio de lectura: controles/criterio_repreparacion.md, adenda")
    di("=" * 78)
    t0 = time.time()
    fallo = None
    for nombre, cmd in PASOS:
        di("\n" + "#" * 78)
        di("# " + nombre)
        di("#" * 78)
        t1 = time.time()
        # salida en vivo: se lee linea por linea y se escribe en los dos sitios
        pr = subprocess.Popen(cmd, cwd=RAIZ, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True,
                              encoding="utf-8", errors="replace", bufsize=1)
        for linea in pr.stdout:
            di(linea.rstrip())
        pr.wait()
        di("[%s: %.1f min]" % (nombre, (time.time() - t1) / 60))
        if pr.returncode != 0:
            fallo = (nombre, pr.returncode)
            di("\nFALLO en '%s' (codigo %d). Se detiene aqui." % fallo)
            break

    di("\n" + "=" * 78)
    di("fin: %s   duracion total %.1f min"
       % (time.strftime("%Y-%m-%d %H:%M:%S"), (time.time() - t0) / 60))
    if fallo:
        di("TERMINO CON FALLO en: %s" % fallo[0])
    else:
        di("Los cinco pasos terminaron. El veredicto de la adenda esta al final.")
    di("log: " + LOG)
