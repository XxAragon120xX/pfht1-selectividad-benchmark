#!/usr/bin/env python3
"""Estilo comun de las figuras ESTRUCTURALES (PyMOL) del paper de selectividad.

Hermano de estilo_figuras.py: ahi esta el estilo de las figuras de datos
(matplotlib, Times New Roman), aqui el de los paneles 3D. Division de trabajo:

    PyMOL  -> renderiza paneles SIN NINGUN TEXTO, fondo transparente.
    matplotlib -> los monta y pone TODO el texto, en Times New Roman.

Asi se cumple la regla de tipografia del paper (Times New Roman en toda figura)
sin depender de las fuentes que PyMOL tenga a mano, que no son las del sistema.

Color: la figura es gris salvo UN acento, igual que las de datos. El gris oscuro
es siempre la referencia (pose cristalografica o preparacion de produccion) y el
acento es siempre lo que se compara con ella. ACENTO y ACENTO_2 son de la paleta
Okabe-Ito, distinguibles en deuteranopia y tambien al imprimir en gris.
"""
import os
import shutil
import subprocess
import sys

# gris oscuro = referencia; acentos = lo comparado
GRIS_OSCURO = (0.18, 0.18, 0.18)
ACENTO = (0.851, 0.373, 0.008)      # #d95f02 naranja
ACENTO_2 = (0.000, 0.447, 0.698)    # #0072b2 azul
PROTEINA = "grey80"
BOLSILLO = "grey60"

ANCHO_PX, ALTO_PX = 1400, 1250      # por panel; se monta a 7.2 in de ancho

PREAMBULO = """
# --- estilo comun (scripts/estilo_pymol.py) ---
set ray_opaque_background, 0
set antialias, 2
set ray_shadows, 0
set orthoscopic, on
set specular, 0.15
set depth_cue, 0
set ray_trace_fog, 0
set cartoon_transparency, 0.78
set stick_radius, 0.13
set line_width, 1.0
set sphere_scale, 0.22
set dash_width, 1.6
set dash_gap, 0.35
set label_size, -1
set_color ref_gris, [%.3f, %.3f, %.3f]
set_color acento, [%.3f, %.3f, %.3f]
set_color acento2, [%.3f, %.3f, %.3f]
""" % (GRIS_OSCURO + ACENTO + ACENTO_2)


def estilo_proteina(objeto="prot"):
    """Cartoon fino y translucido: contexto, nunca protagonista."""
    return """
hide everything, {o}
show cartoon, {o} and polymer
color {c}, {o}
""".format(o=objeto, c=PROTEINA)


def estilo_ligando(objeto, color):
    """Ball and stick. El sphere_scale del preambulo (0.22) da la bola; el
    stick_radius (0.13), el palo. Peticion suya del 11 dic: en las figuras
    estructurales los ligandos van en bolas y palos, no en palos solos."""
    return """
show sticks, {o}
show spheres, {o}
color {c}, {o}
""".format(o=objeto, c=color)


def estilo_bolsillo(selec, cerca_de, radio=5.0):
    """Cadenas laterales del bolsillo, como lineas finas."""
    return """
select {s}, byres (prot and polymer within {r} of ({d}))
show lines, {s} and sidechain
color {c}, {s}
""".format(s=selec, d=cerca_de, r=radio, c=BOLSILLO)


def guardar_png(salida, ancho=ANCHO_PX, alto=ALTO_PX):
    return 'png %s, width=%d, height=%d, dpi=400, ray=1\n' % (
        str(salida).replace("\\", "/"), ancho, alto)


def _candidatos_pymol():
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
        fallos.append((cmd[0], "codigo %d\n%s" % (r.returncode, salida[-900:])))

    det = "\n\n".join("  %s\n    %s" % (c, m.replace("\n", "\n    "))
                      for c, m in fallos)
    sys.exit(
        "no pude ejecutar PyMOL. Los .pml y sus entradas quedan escritos en\n"
        "figuras/_tmp_*/ , asi que se puede abrir uno a mano para comprobarlo.\n\n"
        "Intentos:\n%s\n\n"
        "Si PyMOL esta instalado pero en otro entorno o fuera del PATH, dar la\n"
        "ruta del ejecutable en la variable PFHT1_PYMOL. En PowerShell:\n"
        "  $env:PFHT1_PYMOL = 'C:\\ruta\\a\\pymol.exe'\n"
        "Para encontrarla:  where.exe pymol   o   conda run -n <entorno> where pymol\n"
        "Si no esta instalado:  conda install -c conda-forge pymol-open-source\n"
        % det)

# --- conversion pdbqt -> pdb -------------------------------------------------
# PyMOL lee .pdbqt como PDB y se cree los tipos de AutoDock de la columna 78
# ('A', 'OA', 'NA'...) como elementos, asi que los atomos salen mal coloreados.
# Hay que reescribir el elemento. No se usa obabel aqui a proposito: para la
# figura solo hacen falta coordenadas y elemento, y obabel pierde los ordenes de
# enlace (trampa 2 del proyecto).
ELEMENTO = {"A": "C", "C": "C", "N": "N", "NA": "N", "NS": "N", "O": "O",
            "OA": "O", "OS": "O", "S": "S", "SA": "S", "P": "P", "F": "F",
            "CL": "CL", "BR": "BR", "I": "I", "H": "H", "HD": "H", "HS": "H",
            "MG": "MG", "ZN": "ZN", "CA": "CA", "FE": "FE", "MN": "MN"}


def pdbqt_a_pdb(bloque, con_hidrogenos=False):
    """Lineas ATOM de un pdbqt -> PDB con el elemento correcto en 77-78."""
    out = []
    for linea in bloque.splitlines():
        if not linea.startswith(("ATOM", "HETATM")):
            continue
        tipo = linea[77:79].strip().upper()
        el = ELEMENTO.get(tipo, tipo[:1])
        if el == "H" and not con_hidrogenos:
            continue
        base = (linea[:66] + " " * 66)[:66]
        base = base[:16] + " " + base[17:]          # altLoc fuera (trampa 1)
        out.append(base + " " * 10 + "%2s" % el + "\n")
    out.append("END\n")
    return "".join(out)
