#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Parche de una sola vez: hace ejecutar_pymol() de scripts/estilo_pymol.py
robusto en Windows y le anade un diagnostico que dice QUE se probo y por que
fallo cada intento.

Motivo: el 11 dic los tres scripts de figuras estructurales escribieron sus
.pml y sus entradas pero no salio ningun panel, con PyMOL instalado. Las dos
causas tipicas en Windows son que el lanzador sea un .bat o .cmd (y
subprocess.run con una lista NO los resuelve sin shell) y que PyMOL viva en
otro entorno de conda que el Python que corre el script.

Correr una vez desde la raiz:   python parche_pymol.py
Deja respaldo scripts/estilo_pymol.py.bak_antes_parche_pymol
"""
import os
import re
import shutil
import sys

RAIZ = os.path.dirname(os.path.abspath(__file__))
DESTINO = os.path.join(RAIZ, "scripts", "estilo_pymol.py")
RESPALDO = DESTINO + ".bak_antes_parche_pymol"

NUEVO = '''def _candidatos_pymol():
    """Rutas plausibles de PyMOL, de la mas explicita a la mas adivinada."""
    import glob
    cand = []
    if os.environ.get("PFHT1_PYMOL"):
        cand.append(os.environ["PFHT1_PYMOL"])
    # shutil.which respeta PATHEXT, asi que encuentra pymol.exe, .bat y .cmd
    for nombre in ("pymol", "pymol.exe", "pymol.bat", "pymol.cmd", "PyMOL"):
        r = shutil.which(nombre)
        if r:
            cand.append(r)
    # entornos de conda y la instalacion de escritorio
    patrones = [
        os.path.expanduser("~/anaconda3/envs/*/Scripts/pymol.*"),
        os.path.expanduser("~/miniconda3/envs/*/Scripts/pymol.*"),
        os.path.expanduser("~/anaconda3/Scripts/pymol.*"),
        os.path.expanduser("~/miniconda3/Scripts/pymol.*"),
        os.path.expanduser("~/AppData/Local/Programs/PyMOL/PyMOLWin.exe"),
        "C:/ProgramData/pymol/PyMOLWin.exe",
        "C:/Program Files/PyMOL/PyMOLWin.exe",
        "C:/Program Files/Schrodinger/PyMOL2/PyMOLWin.exe",
    ]
    for pat in patrones:
        cand.extend(sorted(glob.glob(pat)))
    vistos, out = set(), []
    for c in cand:
        c = os.path.normpath(c)
        if c not in vistos:
            vistos.add(c)
            out.append(c)
    return out


def ejecutar_pymol(pml):
    """Corre PyMOL sobre un .pml. PFHT1_PYMOL fuerza el ejecutable.

    Prueba, en orden: PFHT1_PYMOL, lo que shutil.which encuentre (respeta
    PATHEXT, asi que resuelve .exe, .bat y .cmd), las rutas tipicas de conda y
    de la instalacion de escritorio, y por ultimo `python -m pymol` con el
    MISMO interprete, que es el que funciona cuando PyMOL esta importable pero
    no hay lanzador en el PATH.

    Si todo falla, dice que se probo y el error de cada intento, en vez de
    dejar los .pml escritos y ningun panel, que es lo que paso el 11 dic.
    """
    pml = str(pml)
    intentos = [[c, "-cq", pml] for c in _candidatos_pymol()]
    intentos.append([sys.executable, "-m", "pymol", "-cq", pml])

    fallos = []
    for cmd in intentos:
        es_script = os.path.splitext(cmd[0])[1].lower() in (".bat", ".cmd")
        try:
            if es_script and os.name == "nt":
                # un .bat no lo lanza CreateProcess directamente
                r = subprocess.run(" ".join('"%s"' % a for a in cmd),
                                   shell=True, capture_output=True, text=True)
            else:
                r = subprocess.run(cmd, capture_output=True, text=True)
        except (FileNotFoundError, OSError) as e:
            fallos.append((cmd[0], "no se pudo lanzar: %s" % e))
            continue
        if r.returncode == 0:
            print("    PyMOL: %s" % cmd[0])
            return r.stdout
        salida = ((r.stdout or "") + (r.stderr or "")).strip()
        fallos.append((cmd[0], "codigo %d\\n%s" % (r.returncode, salida[-900:])))

    det = "\\n\\n".join("  %s\\n    %s" % (c, m.replace("\\n", "\\n    "))
                      for c, m in fallos)
    sys.exit(
        "no pude ejecutar PyMOL. Los .pml y sus entradas quedan escritos en\\n"
        "figuras/_tmp_*/ , asi que se puede abrir uno a mano para comprobarlo.\\n\\n"
        "Intentos:\\n%s\\n\\n"
        "Si PyMOL esta instalado pero en otro entorno o fuera del PATH, dar la\\n"
        "ruta del ejecutable en la variable PFHT1_PYMOL. En PowerShell:\\n"
        "  $env:PFHT1_PYMOL = 'C:\\\\ruta\\\\a\\\\pymol.exe'\\n"
        "Para encontrarla:  where.exe pymol   o   conda run -n <entorno> where pymol\\n"
        "Si no esta instalado:  conda install -c conda-forge pymol-open-source\\n"
        % det)
'''


def main():
    if not os.path.exists(DESTINO):
        sys.exit("no encuentro %s. Correr este parche desde la raiz del proyecto."
                 % DESTINO)
    src = open(DESTINO, encoding="utf-8").read()

    if "_candidatos_pymol" in src:
        print("ya parcheado, no hago nada")
        return 0
    if "import shutil" not in src:
        src = src.replace("import subprocess", "import shutil\nimport subprocess", 1)

    ini = src.index("def ejecutar_pymol(")
    # hasta el siguiente bloque de primer nivel
    m = re.search(r"\n(?=# ---|def |[A-Z_]+ =)", src[ini + 10:])
    if not m:
        sys.exit("no pude delimitar ejecutar_pymol(); parchear a mano")
    fin = ini + 10 + m.start() + 1

    shutil.copy(DESTINO, RESPALDO)
    nuevo = src[:ini] + NUEVO + "\n" + src[fin:]
    open(DESTINO, "w", encoding="utf-8").write(nuevo)

    import py_compile
    py_compile.compile(DESTINO, doraise=True)
    print("parcheado %s" % DESTINO)
    print("respaldo  %s" % RESPALDO)
    print("\nAhora, para ver que PyMOL encuentra:")
    print("  python -c \"import sys; sys.path.insert(0,'scripts'); "
          "import estilo_pymol as e; print(e._candidatos_pymol())\"")
    return 0


if __name__ == "__main__":
    sys.exit(main())
