# Fase 4: el 2x2 cerrado, y una correccion mia

Fecha: 2026-12-05. 1002 corridas acumuladas. Fase 4: 384 corridas de los 64
ligandos de Huang en 6THA, dos funciones, tres semillas.

---

## 0. Las 6 corridas fallidas: todas el mismo compuesto

Los 6 fallos son **3n**, en las dos funciones y las tres semillas. No es azar:
3n tiene **20 torsiones**, es el mas flexible de la serie, y con 15 trabajos en
paralelo a un nucleo cada uno supero el limite de una hora que puse en el
script. En los otros cuatro receptores si habia dockeado, porque aquellas
corridas usaron mas CPU por trabajo.

Solucion: `produccion/reintento_3n.py`, que lo corre solo con 6 nucleos y sin
limite. Son 6 corridas. Mientras tanto el analisis va con 55 compuestos de
Huang en lugar de 56.

## 1. El 2x2 cerrado. Y la respuesta no es la que dije ayer.

rho(Delta-score, atomos pesados):

| conjunto | PfHT1 | vs GLUT1 6THA | vs GLUT3 7CRZ | vs GLUT3 4ZW9 |
|---|---|---|---|---|
| **Huang** | 6M2L | +0.276 | +0.083 | +0.135 |
| **Huang** | 6M20 | +0.391 | +0.136 | +0.186 |
| **Ortiz** | 6M2L | **-0.796** | **-0.512** | **-0.822** |
| **Ortiz** | 6M20 | +0.184 | +0.479 | +0.415 |

**Correccion.** Ayer, con solo el conjunto de Ortiz, escribi que "lo que manda
es cual estructura de PfHT1 se use" y que "el receptor humano apenas importa".
Con Huang medido en los cinco receptores, eso **no se sostiene**: con el
conjunto de Huang, 6M2L cancela perfectamente (+0.08 a +0.28). El problema no
es 6M2L en abstracto.

**Lo que si se sostiene es el mecanismo**, y ahora queda mejor definido:

## 2. La cancelacion depende de si los dos receptores responden igual al tamano

rho(puntaje absoluto, atomos pesados), por conjunto y receptor:

| conjunto | 6M2L 3.70 | 6M20 2.60 | 6THA 2.40 | 7CRZ 2.30 | 4ZW9 1.50 |
|---|---|---|---|---|---|
| **Huang** (30-38 át.) | -0.514 | -0.333 | -0.599 | -0.353 | -0.395 |
| **Ortiz** (20-33 át.) | **-0.715** | **+0.292** | **+0.115** | -0.085 | -0.002 |

Ahi esta todo. Con Huang los cinco receptores dan el mismo signo y una magnitud
parecida, asi que al restar dos de ellos el sesgo se cancela. Con Ortiz los
receptores responden de formas distintas, de -0.72 a +0.29, y restar dos
respuestas distintas no cancela: deja residuo, y el residuo puede ser enorme.

**La regla, enunciada bien esta vez**: el Delta-score cancela el sesgo por
tamano cuando ambos receptores responden al tamano de forma parecida **para ese
conjunto de compuestos**. No es una propiedad del receptor ni del conjunto por
separado: es de la combinacion.

Una explicacion plausible de por que difieren: los de Huang son grandes y de
rango estrecho (30-38 atomos pesados) y llenan el bolsillo de forma parecida en
todos los receptores; los de Ortiz son mas pequenos y de rango mas ancho
(20-33) y exploran cada cavidad de manera distinta.

**La recomendacion operativa sale reforzada y es facil de aplicar**: antes de
confiar en un Delta-score, mide rho(puntaje, atomos pesados) en las dos
proteinas **con tus propios compuestos**. Si se parecen, la resta cancela. Si
no, no. Son dos correlaciones que cuestan segundos y evitan publicar un
artefacto de tamano como si fuera selectividad.

## 3. La prediccion de la resolucion se confirmo con datos que no existian cuando la hice

El 2 de diciembre, con cuatro receptores, el desempeno de potencia seguia a la
resolucion y 6M2L era el unico que fallaba. 6THA no estaba medido entonces.
Ahora si, con tres semillas:

| receptor | proteina | resolucion | rho parcial | p | semillas |
|---|---|---|---|---|---|
| 4ZW9 | hGLUT3 | 1.50 A | +0.396 | 0.005 | 1 |
| 7CRZ | hGLUT3 | 2.30 A | +0.430 | 0.002 | 1 |
| **6THA** | **hGLUT1** | **2.40 A** | **+0.401** | **0.004** | **3** |
| 6M20 | PfHT1 | 2.60 A | +0.335 | 0.019 | 1 |
| 6M2L | PfHT1 | 3.70 A | **-0.158** | 0.277 | 1 |

6THA cayo exactamente donde la tendencia lo predecia, entre 7CRZ y 6M20. Es una
confirmacion fuera de muestra, no un ajuste. rho(resolucion, desempeno) =
**-0.70** sobre cinco receptores.

Y el control se mantiene: rho(atomos pesados, pEC50) = +0.106, p = 0.463, asi
que no es artefacto de tamano.

**6M2L sigue siendo el unico receptor que no alcanza significacion**, y es el de
peor resolucion. Que es tambien el que el campo elige por defecto, y el que
nosotros elegimos como primario.

## 4. Ruido entre semillas de Huang en 6THA

DE media 0.109, mediana 0.076, maxima 0.432 kcal/mol. **Ningun ligando supera
0.5.** Mucho mas estable que los de Ortiz en 6M20 con vinardo, que llegaban a
2.09. Eso sugiere que el ruido alto no es del receptor ni de la funcion por
separado, sino otra vez de la combinacion.

## 5. Lo que falta, por orden

1. **`reintento_3n.py`**: 6 corridas, cierra la fase 4.
2. **`redock_anomeros.py`**: 12 corridas, corrige el control de C3361 tras el
   hallazgo del anomero.
3. **Fase 5**: los 64 de Huang en los cuatro receptores originales con tres
   semillas. Ahora es **obligatoria**, porque cuatro de las cinco filas de la
   tabla de la seccion 3 son de semilla unica y esa tabla es un resultado
   central. 1536 corridas.
4. PoseBusters sobre las poses, y DockM8 para rescorear con mas funciones.
