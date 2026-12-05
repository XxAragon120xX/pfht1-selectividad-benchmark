# Dos pruebas de la revision externa (2026-12-05)

## 1. Los 9 modos: mi mecanismo de la Discusion estaba mal

Criterio: 2.5 A. Se miro el mejor RMSD de los 9 modos, no solo el modo 1.

| receptor | mejor RMSD sobre 27 poses | que significa |
|---|---|---|
| 6M2L (PfHT1) | **2.82 A** | la pose cristalina NO se muestrea; el rango de los 9 modos es 2.8-5.2 A |
| 7CRZ (hGLUT3) | **7.89 A** | no se acerca ni de lejos; los 27 modos estan entre 7.9 y 13.3 A |

**Consecuencia.** Escribi en la Discusion que "el ligando se va a otro subsitio
porque la funcion de puntuacion lo prefiere". **Eso no se puede afirmar**: nunca
se puntuo la pose correcta, asi que no sabemos si la funcion la prefiere o no.
Lo unico demostrado es que con exhaustiveness 16 y 9 modos la busqueda no la
encuentra. Hay que reescribir ese parrafo.

La prueba que separa las dos cosas de verdad es puntuar directamente la pose
cristalografica (`--score_only`, o `--local_only` para minimizar in situ) y
compararla con la encontrada:
- si la cristalina puntua **peor** -> falla la puntuacion
- si puntua **mejor** -> falla el muestreo, y conviene subir exhaustiveness a 64-128

Nota sobre el anomero: la referencia es alfa y el ligando dockeado es beta. El
isomorfismo de grafos ignora la estereoquimica, asi que el RMSD es valido, pero
el suelo de 2.82 A en 6M2L incluye ese desajuste. El efecto es pequeno (un OH
desplazado 2-3 A sobre 23 atomos aporta ~0.5 A en cuadratura), insuficiente para
bajar de 2.5 A, pero `redock_anomeros.py` lo zanja.

## 2. Control de lipofilia: la objecion era buena y la seccion 3.6 sobrevive

La critica proponia que el puntaje recoge lipofilia y longitud de cola, no union
especifica. Tenia parte de razon: clogP **si** correlaciona con la potencia.

| descriptor | rho con pEC50 | p |
|---|---|---|
| clogP | **+0.289** | 0.042 |
| TPSA | -0.309 | 0.029 |
| atomos pesados | +0.106 | 0.463 |

Pero al controlar por tamano **y** lipofilia a la vez, el puntaje aguanta:

| receptor | resol. | bruto | \| HAC | \| clogP | \| ambos | p |
|---|---|---|---|---|---|---|
| 4ZW9 | 1.50 | +0.404 | +0.396 | +0.346 | **+0.391** | 0.006 |
| 7CRZ | 2.30 | +0.437 | +0.430 | +0.373 | **+0.398** | 0.005 |
| 6THA | 2.40 | +0.381 | +0.401 | +0.271 | **+0.335** | 0.020 |
| 6M20 | 2.60 | +0.348 | +0.335 | +0.304 | **+0.353** | 0.014 |
| 6M2L | 3.70 | -0.081 | -0.158 | -0.169 | -0.139 | 0.346 |

El puntaje lleva informacion que clogP no da: clogP solo alcanza +0.289 y el
puntaje en 7CRZ llega a +0.398 **despues** de descontarlo. La tendencia con la
resolucion se refuerza: rho = **-0.80** (p = 0.104, n = 5; con 5 puntos no se
esperaba significacion).

## 3. Correcciones numericas pendientes en resultado_fase1.md y en el manuscrito

| valor | reportado | correcto |
|---|---|---|
| IC95 Wilson de 8/18 | [27 %, 100 %] | **[24.6 %, 66.3 %]** |
| p binomial de 8/18 | 0.760 | **0.815** |

Hay que recalcular todo el bloque de acierto de signo, no solo esas dos cifras.

## 4. Cronologia real de la pre-especificacion (por fechas de archivo)

| cuando | que |
|---|---|
| 1 dic 18:08 | `resultados/scores_all.csv`: Huang ya dockeado en 4 receptores (estudio anterior) |
| 1 dic 20:06 | conjunto de Ortiz ensamblado, sin dockear |
| 2 dic 16:57 | `plan_calculos.md` |
| 2 dic 17:03 / 17:15 | pre-especificacion v1 / v1.1 |
| 2 dic 17:29 | primera corrida (controles de redocking) |
| despues | fase 1: primer docking de Ortiz |

**La pre-especificacion es anterior a todo docking del conjunto de Ortiz**, que
es el que sostiene el desenlace primario. Mi nota [PENDING] del manuscrito decia
lo contrario y era mas pesimista que los hechos.

Lo que si hay que declarar: los resultados de Huang en 4 receptores **ya se
conocian** al escribirla, y pudieron informar la eleccion de 6M2L como primario.

**Problema real: no hay repositorio git.** La unica marca temporal es la fecha de
modificacion del archivo, que no es evidencia de nada. El manuscrito dice
"version-controlled" y eso hoy es falso.
