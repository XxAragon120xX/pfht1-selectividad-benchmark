#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Purga de los compuestos propios de TODA la historia del repositorio publico.

Que hace y que NO hace:

  SI  reescribe cada commit quitando las estructuras y los puntajes de los seis
      compuestos propios, dejando el resto del archivo intacto.
  SI  conserva las FECHAS de autor y de committer de cada commit, que es donde
      vive el sello temporal de la pre-especificacion. Lo unico que cambia es
      el SHA.
  SI  verifica la historia reescrita commit por commit ANTES de dejar empujar
      nada, y aborta si queda un solo rastro.
  NO  empuja. El `git push --force` lo lanza usted a mano, en PowerShell,
      despues de leer el informe. Es irreversible.
  NO  toca el repositorio de trabajo: clona en una carpeta aparte.

Lo que esto NO resuelve, y hay que hacer despues a mano:

  Las vistas en cache de GitHub siguen sirviendo los commits viejos por su SHA.
  La documentacion de GitHub es explicita: la unica via de borrado real es
  escribir a GitHub Support para que purguen esas vistas en cache. El informe
  final imprime el texto de esa solicitud.

Correr en WINDOWS, desde la raiz del proyecto, en PowerShell:

    pip install git-filter-repo
    python purgar_historia.py

Las estructuras se leen en tiempo de ejecucion del respaldo local
scripts/prep_ext.py.bak_antes_sacar_propios, que NO esta publicado, y el script
no las imprime nunca, ni en el informe ni en los mensajes de error.
"""
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import time

RAIZ = os.path.dirname(os.path.abspath(__file__))
RESPALDO_SMILES = os.path.join(RAIZ, "scripts",
                               "prep_ext.py.bak_antes_sacar_propios")
REMOTO = "https://github.com/XxAragon120xX/pfht1-selectividad-benchmark.git"
TRABAJO = os.path.join(tempfile.gettempdir(), "pfht1_purga")

# ids de los seis compuestos propios, mas el alias en minuscula del 2S que la
# colision de mayusculas de Windows dejo etiquetado como `2s` en los CSV
IDS = ["A1", "A2", "A10", "2S", "D01", "Z5", "2s"]
MARCA = "ESTRUCTURA_RETIRADA"


def _fuerza_borrado(func, ruta, _exc):
    """git deja sus objetos como de solo lectura y en Windows eso hace fallar
    shutil.rmtree con PermissionError. Se quita el bit y se reintenta."""
    try:
        os.chmod(ruta, stat.S_IWRITE)
        func(ruta)
    except OSError:
        pass


def corre(cmd, cwd=None, comprobar=True):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True,
                       shell=isinstance(cmd, str))
    if comprobar and r.returncode != 0:
        sys.exit("fallo: %s\n%s\n%s" % (cmd, r.stdout[-2000:], r.stderr[-2000:]))
    return r.stdout


def leer_smiles():
    """Las seis estructuras, del respaldo local. Nunca se imprimen."""
    if not os.path.exists(RESPALDO_SMILES):
        sys.exit("no encuentro %s, que es de donde salen las estructuras a "
                 "purgar. Sin el no puedo verificar que la purga fue completa."
                 % RESPALDO_SMILES)
    t = open(RESPALDO_SMILES, encoding="utf-8", errors="replace").read()
    m = re.search(r"MINE\s*=\s*\{(.*?)\}", t, re.S)
    if not m:
        sys.exit("no encuentro el diccionario MINE en el respaldo")
    vals = re.findall(r"[\"']([^\"']{10,})[\"']", m.group(1))
    vals = [v for v in vals if re.search(r"[A-Za-z]", v) and
            not v.startswith(("..", "/", "\\"))]
    if len(vals) != 6:
        sys.exit("esperaba 6 estructuras en el respaldo y encuentro %d. "
                 "Reviselo a mano antes de seguir." % len(vals))
    return vals


def escribe_callback(ruta_py, smiles):
    """Blob-callback de git-filter-repo. Se le pasa por archivo para que las
    estructuras no aparezcan en la linea de comandos ni en el historial de la
    consola."""
    with open(ruta_py, "w", encoding="utf-8") as f:
        f.write("# -*- coding: utf-8 -*-\n")
        f.write("import re\n")
        f.write("SMILES = %r\n" % (smiles,))
        f.write("IDS = %r\n" % (IDS,))
        f.write("MARCA = %r\n" % MARCA)
        f.write('''
_CAMPO = re.compile(
    b"(^|,)\\\\s*\\"?(" + b"|".join(re.escape(i.encode()) for i in IDS) +
    b")\\"?\\\\s*(,|$)")

def _linea_es_de_los_propios(linea):
    return bool(_CAMPO.search(linea))

datos = blob.data

# 1. las estructuras, en cualquier archivo
for s in SMILES:
    datos = datos.replace(s.encode(), MARCA.encode())

# 2. filas de CSV de los seis ids.
#    La deteccion es ESTRICTA a proposito: solo una primera linea que sea una
#    cabecera de CSV de verdad, campos simples sin espacios y tres o mas. Con
#    un criterio flojo (contar comas) una tabla de Markdown o un .py con un
#    diccionario en la primera linea perderian filas en silencio.
_CABECERA = re.compile(rb"^[A-Za-z0-9_.\\-]+(,[A-Za-z0-9_.\\-]+){2,}\\r?$")
if b"\\n" in datos:
    lineas = datos.split(b"\\n")
    if lineas and _CABECERA.match(lineas[0]):
        cab, resto = lineas[0], lineas[1:]
        resto = [l for l in resto if not _linea_es_de_los_propios(l)]
        datos = b"\\n".join([cab] + resto)

# 3. las colecciones MINE, igual que quedaron en HEAD: sin estructuras y sin
#    los nombres, que es como esta el deposito publico ahora mismo.
datos = re.sub(rb"MINE\\s*=\\s*\\[[^\\]]*\\]", b"MINE = []", datos)
datos = re.sub(rb"MINE\\s*=\\s*\\{[^{}]*\\}",
               b"MINE = {}  # retirados: se reservan para otro trabajo", datos)

blob.data = datos
''')


def verifica(repo, smiles):
    """Recorre TODOS los blobs de TODOS los commits buscando rastros."""
    print("\nverificando la historia reescrita, blob por blob...")
    shas = corre(["git", "rev-list", "--all"], cwd=repo).split()
    objs = corre(["git", "rev-list", "--objects", "--all"], cwd=repo).splitlines()
    rutas = {}
    for l in objs:
        p = l.split(" ", 1)
        if len(p) == 2:
            rutas[p[0]] = p[1]

    malos = []
    revisados = 0
    for oid, ruta in rutas.items():
        tipo = corre(["git", "cat-file", "-t", oid], cwd=repo,
                     comprobar=False).strip()
        if tipo != "blob":
            continue
        r = subprocess.run(["git", "cat-file", "blob", oid], cwd=repo,
                           capture_output=True)
        d = r.stdout
        revisados += 1
        for s in smiles:
            if s.encode() in d:
                malos.append((ruta, "estructura"))
                break
        else:
            if ruta.endswith(".csv"):
                for l in d.split(b"\n")[1:]:
                    if re.search(b"(^|,)\\s*\"?(" +
                                 b"|".join(re.escape(i.encode()) for i in IDS) +
                                 b")\"?\\s*(,|$)", l):
                        malos.append((ruta, "fila de CSV"))
                        break
    print("  commits: %d   blobs revisados: %d" % (len(shas), revisados))
    return malos


def main():
    if shutil.which("git-filter-repo") is None:
        try:
            import git_filter_repo  # noqa: F401
        except ImportError:
            sys.exit("falta git-filter-repo.  pip install git-filter-repo")

    smiles = leer_smiles()
    print("estructuras a purgar: %d (no se imprimen)" % len(smiles))

    # Este script clona del REMOTO. Un commit local sin empujar no entraria en la
    # historia reescrita y el force-push lo borraria del remoto. Paso en la
    # decimonovena sesion con 1a90830, el criterio de geometria. Trampa 21.
    aqui = os.path.dirname(os.path.abspath(__file__))
    try:
        corre(["git", "fetch", "origin"], cwd=aqui, comprobar=False)
        pendientes = corre(["git", "rev-list", "--count", "origin/main..HEAD"],
                           cwd=aqui, comprobar=False).strip()
    except Exception:
        pendientes = ""
    if pendientes.isdigit() and int(pendientes) > 0:
        sueltos = corre(["git", "log", "--oneline", "origin/main..HEAD"],
                        cwd=aqui, comprobar=False).strip()
        sys.exit(
            "ABORTA: hay %s commit(s) local(es) sin empujar, y este script clona del\n"
            "remoto, asi que NO entrarian en la historia reescrita y el force-push los\n"
            "borraria del remoto:\n\n%s\n\n"
            "Empujelos primero (git push origin main) y vuelva a correr esto." %
            (pendientes, sueltos))
    print("comprobado: nada local sin empujar")

    # El 11 dic esto borro el clon A MEDIAS y se callo, porque ignore_errors=True
    # oculta el fallo y en Windows no se puede borrar un directorio que es el
    # directorio de trabajo de otro proceso (su PowerShell estaba dentro). Queda
    # un directorio que parece un repositorio y no lo es: sin refs y sin remoto,
    # y los push fallan con "src refspec ... does not match any". Trampa 25.
    global TRABAJO
    if os.path.exists(TRABAJO):
        try:
            shutil.rmtree(TRABAJO, onerror=_fuerza_borrado)
        except OSError as e:
            print("no se pudo borrar %s: %s" % (TRABAJO, e))
        if os.path.exists(TRABAJO):
            sobras = TRABAJO
            TRABAJO = "%s_%s" % (TRABAJO, time.strftime("%Y%m%d_%H%M%S"))
            print("\nAVISO: no se pudo borrar el clon anterior:\n  %s\n"
                  "Suele ser porque una consola o un editor esta DENTRO de esa\n"
                  "carpeta; en Windows eso impide borrarla. Ese clon puede estar\n"
                  "vaciado a medias: no lo use y borrelo a mano cuando salga de el.\n"
                  "Sigo en una carpeta nueva:\n  %s\n" % (sobras, TRABAJO))

    print("clonando en %s ..." % TRABAJO)
    corre(["git", "clone", "--no-local", "--mirror", REMOTO, TRABAJO])

    antes = corre(["git", "log", "--all", "--pretty=%H %ad %s",
                   "--date=iso-strict"], cwd=TRABAJO).strip().splitlines()
    print("commits antes: %d" % len(antes))

    cb = os.path.join(tempfile.gettempdir(), "pfht1_cb.py")
    escribe_callback(cb, smiles)
    try:
        print("reescribiendo...")
        corre(["git", "filter-repo", "--force",
               "--blob-callback", cb], cwd=TRABAJO)
    finally:
        try:
            os.unlink(cb)
        except OSError:
            pass

    despues = corre(["git", "log", "--all", "--pretty=%H %ad %s",
                     "--date=iso-strict"], cwd=TRABAJO).strip().splitlines()
    print("commits despues: %d" % len(despues))

    # git-filter-repo borra el remoto a proposito, para que nadie empuje sin
    # querer. Se vuelve a poner, porque el empuje es el paso siguiente y si no
    # el comando del informe falla con "no such remote".
    if "origin" not in corre(["git", "remote"], cwd=TRABAJO, comprobar=False):
        corre(["git", "remote", "add", "origin", REMOTO], cwd=TRABAJO)
        print("remoto origin repuesto")

    # Diagnostico del clon, porque el 11 dic el push fallo con "src refspec main
    # does not match any" y "origin does not appear to be a git repository", y no
    # habia forma de saber en que estado estaba el clon. Ahora se imprime.
    remotos = corre(["git", "remote", "-v"], cwd=TRABAJO, comprobar=False).strip()
    cabezas = corre(["git", "show-ref", "--heads"], cwd=TRABAJO,
                    comprobar=False).strip()
    otras = [l for l in corre(["git", "show-ref"], cwd=TRABAJO,
                              comprobar=False).strip().splitlines()
             if "refs/replace/" in l]
    print("\nestado del clon:")
    print("  remotos:\n    " + (remotos.replace("\n", "\n    ") or "(ninguno)"))
    print("  ramas:\n    " + (cabezas.replace("\n", "\n    ") or "(ninguna)"))
    if otras:
        print("  refs/replace/: %d  <-- NO empujar estas; con ellas GitHub sigue"
              % len(otras))
        print("                 resolviendo los SHA viejos.")
    if "refs/heads/main" not in cabezas:
        print("\nABORTA: el clon no tiene refs/heads/main, asi que el push fallaria\n"
              "con 'src refspec main does not match any'. Ramas de arriba.")
        return 1
    if "origin" not in remotos:
        print("\nABORTA: el clon no tiene remoto origin.")
        return 1

    malos = verifica(TRABAJO, smiles)
    if malos:
        print("\nABORTA: quedan rastros. NO empuje nada.")
        for ruta, que in sorted(set(malos)):
            print("  %-50s %s" % (ruta, que))
        return 1

    print("\nLIMPIO: ni una estructura ni una fila de los seis en ningun commit.")

    # fechas y mapa de SHA
    print("\nfechas y SHA, antes -> despues:")
    fa = {}
    for l in antes:
        sha, fecha, msg = l.split(" ", 2)
        fa[msg] = (sha, fecha)
    ok_fechas = True
    mapa = []
    for l in despues:
        sha, fecha, msg = l.split(" ", 2)
        viejo, fvieja = fa.get(msg, ("?", "?"))
        igual = (fecha == fvieja)
        ok_fechas = ok_fechas and igual
        mapa.append((viejo, sha, fecha, igual, msg))
    for viejo, nuevo, fecha, igual, msg in reversed(mapa):
        print("  %s -> %s  %s  %s  %s"
              % (viejo[:7], nuevo[:7], fecha,
                 "fecha IGUAL" if igual else "FECHA CAMBIADA", msg[:45]))
    if not ok_fechas:
        print("\nAVISO: alguna fecha cambio. El sello temporal depende de las")
        print("fechas, asi que revise esto antes de empujar.")

    inf = os.path.join(RAIZ, "resultados", "informe_purga.txt")
    os.makedirs(os.path.dirname(inf), exist_ok=True)
    with open(inf, "w", encoding="utf-8") as f:
        f.write("Purga de los compuestos propios de la historia publica\n")
        f.write("=" * 60 + "\n\n")
        f.write("commits antes: %d   despues: %d\n" % (len(antes), len(despues)))
        f.write("verificacion: limpio, sin rastros en ningun blob\n")
        f.write("fechas conservadas: %s\n\n" % ("si" if ok_fechas else "NO"))
        f.write("mapa de SHA (el de la Tabla 1 es el mas antiguo):\n")
        for viejo, nuevo, fecha, igual, msg in reversed(mapa):
            f.write("  %s -> %s  %s  %s\n" % (viejo[:7], nuevo[:7], fecha, msg))
    print("\ninforme: %s" % inf)

    nuevo_primero = mapa[-1][1][:7] if mapa else "?"
    print("""
QUEDA POR HACER, en este orden, y nada de esto lo hace el script:

1. EMPUJAR, que es irreversible:

     cd %s
     git push --force origin refs/heads/main:refs/heads/main
     git ls-remote origin

   Se corre DESDE EL CLON DE TRABAJO de arriba. La refspec va completa a
   proposito: en el intento del 11 dic un "main" suelto fallo con
   "src refspec main does not match any". Si origin se hubiera perdido otra vez,
   el mismo push con la URL en lugar del nombre:
     git push --force %s refs/heads/main:refs/heads/main

   NO use --all (git contesta con el aviso de los grupos de remotos y no empuja)
   ni --mirror (empujaria las refs de refs/replace/, y con ellas GitHub seguiria
   resolviendo los SHA viejos). El remoto tiene un solo ref y no hay tags.
   El ls-remote es para comprobar que solo quedan HEAD y refs/heads/main.

2. AJUSTAR LA TABLA 1 del manuscrito. Ojo: la Tabla 1 NO cita ningun SHA, cita la
   fecha, asi que no hay hash que sustituir. Lo que hay que corregir es el
   argumento del pie, que llama a ese commit el primer sello verificable por un
   tercero. Lo hace, con sus comprobaciones previas:

     python scripts\\aplicar_tabla1_tras_purga.py
     python scripts\\armar_manuscrito_v2.py
     python scripts\\verificar_manuscrito.py --con-bootstrap --duro

   (El primer commit reescrito es %s, por si hace falta en otro sitio.)

3. ESCRIBIR A GITHUB SUPPORT, que es la unica via para que dejen de servir los
   commits viejos por su SHA. Texto sugerido:

     I force-pushed a rewritten history to
     github.com/XxAragon120xX/pfht1-selectividad-benchmark
     to remove unpublished chemical structures that were committed by mistake.
     Please purge the cached views of the now-unreachable commits so they are no
     longer reachable by SHA.

4. BORRAR el clon de trabajo cuando acabe: %s

5. OJO con la recontaminacion: cualquier clon anterior a la reescritura, suyo o
   de un coautor, vuelve a meter las estructuras con un `git pull` seguido de un
   `git push`. Borre esos clones o reclonelos.
   El repositorio de trabajo de este proyecto ES uno de esos clones. Reajustelo
   antes de commitear nada mas:

     cd C:\\Users\\USUARIO\\Desktop\\PfHT1_paper
     git fetch origin
     git reset --soft origin/main
""" % (TRABAJO, REMOTO, nuevo_primero, TRABAJO))
    return 0


if __name__ == "__main__":
    sys.exit(main())
