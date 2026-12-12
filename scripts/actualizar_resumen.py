# -*- coding: utf-8 -*-
"""Pone al dia RESUMEN.md: cabecera, seccion 3, seccion 4, mapa y bitacora.

Edicion de una sola vez, 12 dic 2026 (vigesimosexta sesion).
Respaldo: RESUMEN.md.bak_antes_vigesimosexta
Cada reemplazo se asierta a 1 ocurrencia; si algo cambio de formato, aborta
sin escribir nada.
"""
import io
import os
import sys

RAIZ = os.path.abspath(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if not os.path.exists(os.path.join(RAIZ, "RESUMEN.md")):
    RAIZ = os.getcwd()
RES = os.path.join(RAIZ, "RESUMEN.md")
BAK = RES + ".bak_antes_vigesimosexta"


def muere(m):
    print("ABORTA:", m)
    sys.exit(1)


EDS = []

# ---------------------------------------------------------------- cabecera
EDS.append((
    "fecha de la cabecera",
    "Última actualización: **2026-12-12** (vigesimocuarta sesión).",
    "Última actualización: **2026-12-12** (vigesimosexta sesión).",
))

EDS.append((
    "bloque de estado",
    """> **Estado al 12 dic 2026, 01:30.** Manuscrito: 184 párrafos, 12 tablas, **6 figuras
> con leyenda y llamadas**, 5 PEND, verificador en verde. Repositorio: historia
> reescrita y empujada (`52f66b2`), **74 archivos sin commitear**. Tres revisiones
> externas, la última 7,5/10. **Hecho en la vigesimocuarta: los cuatro cálculos de
> fiabilidad** (descomposición de varianza, ICC, techo de ruido, Δ promediado, nulo
> fuerte), con `scripts/analisis_fiabilidad.py`. **Resultado que cambia el paper:
> el ICC del Δ es 0,853 y su fiabilidad 0,871, así que el techo de ruido es ≈0,90 y
> el nulo NO es un artefacto de ruido — pero eso obliga a matizar el mensaje de la
> varianza de preparación, que es real en kcal/mol y solo el 11,6 % de la varianza
> total.** Lo siguiente: llevar esas cifras al manuscrito (ninguna está escrita aún).
> **Lo que bloquea el envío** sigue en la sección 9 y en la vigesimotercera entrada.""",
    """> **Estado al 12 dic 2026, 11:30.** Manuscrito: **13 tablas**, 3.9 con la Tabla 13,
> suplementario S1/S2/S3, 5 PEND (los cinco dependen de la revista), 13.682 palabras,
> verificador **en verde en su PC y sin avisos**. El recorte de la vigesimoquinta ya
> está dentro (16,5 % del cuerpo) y "Outstanding work" fuera. Repositorio: historia
> reescrita y empujada (`52f66b2`), **76 archivos sin commitear y cero etiquetas**.
> Tres revisiones externas, la última 7,5/10.
> **Hecho en la vigesimosexta: los nueve arreglos baratos de la tercera revisión**,
> con `scripts/arreglos_revision3.py` (aplicado), y este archivo puesto al día.
> **Pendiente inmediato, y es suyo:** regenerar el `.docx` y correr el verificador en
> PowerShell; `python scripts\\aplicar_tabla1_tras_purga.py`, que ya puede correr;
> el commit del día y `git tag v2-completa`; el correo a GitHub Support;
> y `analisis_fiabilidad.py` en su Python con la salida guardada.
> **Lo que bloquea el envío** sigue en la sección 9 y en la vigesimotercera entrada.
> **Lo único que queda del recorte** está en las secciones que ya se descongelaron
> (3.8, Discusión, 3.6, 3.7, 3.2, Abstract, Introducción).""",
))

# ---------------------------------------------------------------- seccion 3
EDS.append((
    "seccion 3: conteo de corridas",
    """**2520 corridas, cero fallos.** Los dos conjuntos completos, cinco receptores, dos
funciones, **tres semillas**. Tabla larga: `produccion/puntajes_largo.csv`.""",
    """**2370 corridas, cero fallos.** Los dos conjuntos completos, cinco receptores, dos
funciones, **tres semillas**. 79 ligandos x 5 x 2 x 3 = 21 de Ortiz, 57 de Huang y
C3361, que se dockea como referencia del redocking y no es de ninguno de los dos
conjuntos.

**OJO, verificado el 12 dic (vigesimosexta): las 2370 están en DOS archivos.**
`produccion/puntajes_largo.csv` tiene **2340 filas y 78 ligandos** — el `2s` de Huang
**no está ahí**; sus 30 corridas están en `produccion/puntajes_2s_huang.csv`. El
verificador concatena los dos (líneas 126-134) y por eso da 2370 OK. El manuscrito dice
2.370 y es correcto, pero la frase *"That figure is the deposited score table"*, en
singular, **no lo es**: quien descargue la tabla larga contará 2340. O se fusionan los
30 en la tabla larga (y hay que revisar todo script que asierte su n), o la frase dice
que el depósito va en dos partes. **Decisión suya, sin resolver.**
Las 2.520 de antes eran con las 150 corridas de los seis compuestos propios, que
salieron del depósito el 11 dic (quinta sesión); el manuscrito las declara y dice que
ningún análisis las usa.""",
))

# ---------------------------------------------------------------- seccion 4
EDS.append((
    "seccion 4: sesgo por tamano, fila de Huang",
    """| ~~Huang (n=63)~~ SUPERADO | ~~−0.663~~ | ~~−0.378~~ | ~~−0.593~~ | ~~−0.433~~ | ~~−0.425~~ |
| **Huang limpio (n=56)** | **−0.645** | **−0.393** | **−0.572** | **−0.463** | **−0.449** |""",
    """| ~~Huang (n=63)~~ SUPERADO | ~~−0.663~~ | ~~−0.378~~ | ~~−0.593~~ | ~~−0.433~~ | ~~−0.425~~ |
| **Huang n=57, EL DEL PAPER** | **−0.663** | **−0.399** | **−0.593** | **−0.484** | **−0.463** |
| Huang n=56 (sensibilidad) | −0.645 | −0.393 | −0.572 | −0.463 | −0.449 |""",
))

EDS.append((
    "seccion 4: aviso sobre n=56 frente a n=57",
    """> **AVISO. Todo lo que diga "Huang" en esta sección está SUPERADO.** El conjunto de 63
> incluía cinco compuestos propios, C3361, y una estructura equivocada. Las cifras buenas
> están en `CORRECCION_HUANG.md` y se repiten abajo marcadas. Las de Ortiz no están
> afectadas.""",
    """> **AVISO. Todo lo que diga "Huang" en esta sección está SUPERADO.** El conjunto de 63
> incluía cinco compuestos propios, C3361, y una estructura equivocada. Las cifras buenas
> están en `CORRECCION_HUANG.md` y se repiten abajo marcadas. Las de Ortiz no están
> afectadas.
>
> **SEGUNDO AVISO (12 dic, vigesimosexta). El conjunto primario de Huang es n = 57, no
> n = 56.** Tras dockear el 2s (octava sesión) el compuesto recuperado volvió al
> conjunto, y el manuscrito reporta **n = 57 (52 sin censurar)** como primario, con el
> 56/51 como análisis de sensibilidad en 3.7. Las cifras de n = 57 de abajo salen de las
> Tablas 8 y 11 del manuscrito y están **re-derivadas por el verificador** desde los CSV.
> Donde esta sección decía n=56/51 sin más, era el conjunto de sensibilidad.""",
))

EDS.append((
    "seccion 4: potencia por receptor",
    """**Potencia por receptor**, controlando tamaño y clogP. ~~n=52: 7CRZ +0.450, 4ZW9 +0.426,
6M20 +0.338, 6THA +0.311, 6M2L −0.256~~ **SUPERADO**. Con el conjunto limpio, **n=51**:
7CRZ **+0.432** (p 0.0020), 4ZW9 **+0.407** (0.0037), 6THA **+0.336** (0.0182),
6M20 **+0.322** (0.0239), **6M2L −0.244 (0.0912)**. **6THA y 6M20 se intercambian.**
rho(resolución, desempeño) pasa de −0.80 (p 0.104) a **−0.90 (p 0.037)**: sigue siendo
exploratorio con n=5 y la resolución confundida con proteína, estado y ligando, pero ya
no se puede llamar no significativo sin más.
Controles triviales con n=51: rho(HAC, pEC50) **+0.106** (p 0.461),
rho(clogP, pEC50) **+0.284 (p 0.043)**, que ya es nominalmente significativo.""",
    """**Potencia por receptor**, controlando tamaño y clogP. **Las del paper, n = 52 sin
censurar del conjunto de 57** (Tabla 11, re-derivadas por el verificador):
7CRZ **+0.414** (p 0.003), 4ZW9 **+0.395** (0.004), 6M20 **+0.316** (0.026),
6THA **+0.311** (0.028), **6M2L −0.258 (0.070)**.
Conjunto de sensibilidad, n = 51: 7CRZ +0.432 (0.0020), 4ZW9 +0.407 (0.0037),
6THA +0.336 (0.0182), 6M20 +0.322 (0.0239), 6M2L −0.244 (0.0912); **ahí 6THA y 6M20 se
intercambian**, y el orden de esos dos es justo lo que el manuscrito declara como no
determinado por los datos (las parciales difieren 0,004).
~~n=52 viejo: 7CRZ +0.450, 4ZW9 +0.426, 6M20 +0.338, 6THA +0.311, 6M2L −0.256~~ SUPERADO.

rho(resolución, desempeño) = **−0.80 con n=57 y −0.90 con n=56**, y **ninguno de los dos
es significativo**: por permutación exacta p = **0.133** y **0.083**. **Corregido el 12
dic: el p 0.037 que esta sección daba era el ASINTÓTICO, que es la trampa 13.** El
manuscrito reporta el exacto y no concluye nada del panel.
Controles triviales: con n=52, rho(HAC, pEC50) **+0.084** (p 0.551) y
rho(clogP, pEC50) **+0.257** (p 0.066); con n=51, +0.106 (0.461) y **+0.284 (0.043)**,
que es el único que cruza el 0,05 y por eso el manuscrito reporta el 57 como primario.""",
))

# ---------------------------------------------------------------- seccion 6
EDS.append((
    "mapa de archivos: scripts nuevos",
    "| `scripts/aplicar_correccion.py`, `ajustar_texto_swap.py`, `cerrar_pendiente_ic50.py` | ediciones de una sola vez, **ya aplicadas; no volver a correr** |",
    "| `scripts/aplicar_correccion.py`, `ajustar_texto_swap.py`, `cerrar_pendiente_ic50.py` | ediciones de una sola vez, **ya aplicadas; no volver a correr** |\n"
    "| `scripts/arreglos_revision3.py` | **NUEVO (12 dic)**: los nueve arreglos baratos de la tercera revisión, con ensayo en seco y comprobación de sintaxis. **Ya aplicado; no volver a correr** |\n"
    "| `scripts/actualizar_resumen.py` | **NUEVO (12 dic)**: esta puesta al día del RESUMEN. **Ya aplicado; no volver a correr** |\n"
    "| `produccion/puntajes_2s_huang.csv` | las **30 corridas del 2s**, fuera de la tabla larga; el verificador las concatena. Ver el aviso de la sección 3 |",
))

print("Puesta al dia de RESUMEN.md")
if not os.path.exists(RES):
    muere("no existe RESUMEN.md")
s = io.open(RES, encoding="utf-8").read()

for nombre, viejo, _ in EDS:
    n = s.count(viejo)
    if n != 1:
        muere("ENSAYO: '%s': %d ocurrencias (esperaba 1). Nada escrito." % (nombre, n))
print("ensayo en seco: las %d ediciones localizadas, 1 ocurrencia cada una" % len(EDS))

orig = s
for nombre, viejo, nuevo in EDS:
    s = s.replace(viejo, nuevo)
    print("  OK  %s" % nombre)

# ---------------------------------------------------------------- bitacora
ENTRADA = u"""
### 2026-12-12 (vigesimosexta) — Los nueve arreglos de la tercera revisión, y las 2370 están en dos archivos

Levantado el congelamiento de la vigesimoquinta, porque lo que lo justificaba (ICC,
techo de ruido, nulo fuerte) ya está escrito y verificado. Hechos **los nueve arreglos
baratos** que la tercera revisión pedía y que seguían sin hacer, comprobados uno por uno
en el `.docx` y no en este archivo (trampa 19). Script:
`scripts/arreglos_revision3.py`, con ensayo en seco de las 12 ediciones antes de escribir
nada y `ast.parse` del generador al final.

**En `scripts/armar_manuscrito_v2.py`, que es la fuente:**
1. **Abstract:** el rho del sesgo por tamaño ya va con el rango — `-0.796` en la
   preparación pre-fijada, **−0,80 a −0,17 across three**. Era el pendiente 4 de la
   vigesimocuarta, que quedó fuera a propósito.
2. **3.1:** fuera *"the failures below are not technical artefacts"*. Ahora dice que lo
   que queda descartado son errores gruesos, y que **el control de glucosa es una
   comprobación débil** porque la glucosa es pequeña y casi rígida. Alineado con la
   Discusión y con S1, que ya lo admitían.
3. **Encabezado 3.2:** *"fail for opposite reasons"* → **"fail in different ways"**. El
   texto iba por detrás de sus propias figuras: la leyenda de la Figura 2 ya decía
   *"or near-degenerate scoring"*.
4. **Tabla 4**, celda de 7CRZ: *"sampling failure"* → **"sampling or near-degenerate
   scoring"**, por el margen de 0,13 kcal/mol a exhaustividad 128.
5. **Tabla 11**, p de 4ZW9: **0.005 → 0.004**. Pasaba por tolerancia; el calculado es
   0,004 y un revisor que recalcule verá 0,004.
6. **3.7:** la diferencia entre las parciales de 6M20 y 6THA es 0.3155 − 0.3113 =
   **0,004**, no 0,005. Mismo borde de redondeo que el anterior, en otra celda; yo había
   leído los dos como si fueran uno.
7. **Discusión, 6M2L:** *"a size bias and a loss of ranking ability that the other four
   don't show"* valía para los dos a la vez y **así no es cierto**. Ahora: el sesgo por
   tamaño es **del conjunto primario solo** (con Huang, 6M2L cancela — error ya cometido,
   sección 8) y **con la reserva de la preparación** de 3.6; la pérdida de ranking es del
   secundario.
8. **Encabezado 3.8:** *"Reproducibility across seeds"* → **"...and across
   preparations"**. La sección dejó de ser solo de semillas hace tres sesiones.
9. Fecha del borrador a **2026-12-12**.

**Fuera del generador, porque las leyendas no viven ahí:** la de S1 está en
`figuras/leyendas/fig_controles_redocking.md` y la escribe
`scripts/figura_controles_redocking.py`. Las dos llevaban *"opposite reasons"*; **las dos
quedaron cambiadas**, para que regenerar la figura no deshaga el arreglo.

**El pie de la Tabla 1 NO se tocó en el generador, a propósito.** Lo reescribe
`scripts/aplicar_tabla1_tras_purga.py`, cuya guardia exige coincidencia exacta y habría
abortado. Lo que se editó es **el texto de reemplazo de ese script**: el pie que instala
ya no afirma el orden como hecho, dice *"We state that the plan predates all docking of
the Ortiz set… what the commit establishes is that the plan predates the analysis and all
reported results"*. Era el punto de la revisión: afirmarlo como hecho dos frases después
de decir que de eso el lector tiene nuestra palabra.
**Ese script ya puede correr:** su guardia pide `resultados/informe_purga.txt` con
7 → 7 commits y el remoto arrancando en `feb99d2`, y las dos cosas se cumplen. Hace
`git fetch`, así que **va en PowerShell**, no desde el puente (trampa 24).

**HALLAZGO NUEVO, y no estaba en ninguna lista. Las 2370 corridas están en dos
archivos.** `produccion/puntajes_largo.csv` tiene **2340 filas y 78 ligandos**: el `2s`
de Huang no está ahí, y sus 30 corridas están en `produccion/puntajes_2s_huang.csv`. El
verificador concatena los dos y por eso da 2370 OK, así que **el número del manuscrito es
correcto**. Lo que no lo es del todo es *"That figure is the deposited score table"*, en
singular: **quien descargue la tabla larga contará 2340**. Dos salidas, y es decisión
suya: fusionar los 30 en la tabla larga, revisando todo script que asierte su n
(trampa 12), o decir en el manuscrito que el depósito va en dos partes. **Sin resolver.**

**Este archivo, puesto al día** con `scripts/actualizar_resumen.py`. Lo que estaba mal:
- La cabecera decía "vigesimocuarta" habiendo una vigesimoquinta, y el bloque de estado
  era de la 01:30 — decía "ninguna está escrita aún" de cifras que ya están dentro.
- La sección 3 decía **2520 corridas**; el manuscrito dice 2370 desde que salieron los
  propios.
- La sección 4 daba Huang como **n=56/51** cuando el manuscrito adoptó **n=57/52** como
  primario y dejó el 56/51 como sensibilidad. Las cifras del 57 ya están puestas.
- La sección 4 daba **rho(resolución) = −0,90 con p 0,037**, que es el **asintótico**: es
  exactamente la trampa 13, escrita en el propio archivo que la documenta. Los exactos
  son **0,133 para −0,80 y 0,083 para −0,90**, y ninguno es significativo.

**Lo que queda, por orden:**
1. En PowerShell, desde la raíz: `python scripts\\armar_manuscrito_v2.py` y
   `python scripts\\verificar_manuscrito.py --con-bootstrap --duro`. El p de 4ZW9 debe
   pasar de "pasa por tolerancia" a coincidencia exacta.
2. `python scripts\\aplicar_tabla1_tras_purga.py`, y regenerar y verificar otra vez.
3. **El commit del día y `git tag v2-completa`**, los dos suyos: 76 archivos sin
   commitear y cero etiquetas, así que el estado actual no está guardado en ningún sitio
   más que el disco.
4. El correo a GitHub Support, que es lo que falta para que la purga no esté a medias.
5. `analisis_fiabilidad.py` en su Python, con la salida guardada.
6. Decidir lo de las dos tablas de puntajes.
7. El resto del recorte, ahora que las secciones están descongeladas: 3.8, Discusión,
   3.6, 3.7, 3.2, Abstract e Introducción. **La meta es que fluya, no el tercio.**
"""

if "vigesimosexta)" in orig:
    muere("la bitacora ya tiene una entrada vigesimosexta")
s = s.rstrip() + "\n" + ENTRADA

io.open(BAK, "w", encoding="utf-8").write(orig)
io.open(RES, "w", encoding="utf-8").write(s)
print("  OK  entrada de bitacora anadida")
print("")
print("escrito. respaldo en %s" % os.path.basename(BAK))
print("tamano: %d -> %d caracteres" % (len(orig), len(s)))
