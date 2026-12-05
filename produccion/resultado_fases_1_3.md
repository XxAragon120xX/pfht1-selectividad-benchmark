# Resultado de las fases 1 a 3

Fecha: 2026-12-04. 630 corridas: 21 ligandos de Ortiz x 5 receptores x 2
funciones x 3 semillas. Pre-especificacion 1.1.

Receptores y su resolucion (leida de la cabecera de cada PDB):
PfHT1 6M2L 3.70 A y 6M20 2.60 A; hGLUT1 6THA 2.40 A; hGLUT3 7CRZ 2.30 A y
4ZW9 1.50 A.

---

## 1. Las 12 combinaciones son nulas. Todas.

| funcion | PfHT1 | humano | rho(Delta, log10 SI) | p | acierto de signo |
|---|---|---|---|---|---|
| Vina | 6M2L | GLUT1 2.40 | **-0.039** | 0.877 | 8/18 |
| Vina | 6M2L | GLUT3 2.30 | +0.042 | 0.868 | 10/18 |
| Vina | 6M2L | GLUT3 1.50 | +0.154 | 0.542 | 7/18 |
| Vina | 6M20 | GLUT1 2.40 | +0.199 | 0.428 | 9/18 |
| Vina | 6M20 | GLUT3 2.30 | -0.077 | 0.760 | 9/18 |
| Vina | 6M20 | GLUT3 1.50 | +0.064 | 0.801 | 9/18 |
| Vinardo | 6M2L | GLUT1 2.40 | +0.013 | 0.958 | 8/18 |
| Vinardo | 6M2L | GLUT3 2.30 | +0.092 | 0.717 | 9/18 |
| Vinardo | 6M2L | GLUT3 1.50 | +0.298 | 0.229 | 7/18 |
| Vinardo | 6M20 | GLUT1 2.40 | +0.102 | 0.687 | 8/18 |
| Vinardo | 6M20 | GLUT3 2.30 | +0.021 | 0.935 | 9/18 |
| Vinardo | 6M20 | GLUT3 1.50 | +0.060 | 0.813 | 9/18 |

La celda en negrita es el desenlace primario pre-especificado.

- rho va de **-0.077 a +0.298**; el azar del acierto de signo es 9/18 y el
  observado va de **7/18 a 10/18**.
- **0 de 12** alcanzan el umbral pre-fijado de 13/18.
- **0 de 12** tienen p < 0.05.

Esto es lo que convierte un negativo en un negativo util: **no hay ninguna
combinacion que elegir**. Nadie puede sugerir que se probo hasta encontrar la
que no funcionaba, ni al reves. El fallo no depende de la funcion de puntuacion
ni del receptor humano ni de la estructura de PfHT1.

## 2. El confundido de la fase 1 queda resuelto, y la respuesta no era la que pensabamos

Tras la fase 1 quedaba la duda de si la amplificacion del sesgo por tamano se
debia al quimiotipo de Ortiz o al receptor humano (GLUT1 frente a GLUT3). Con
las tres estructuras humanas medidas, la respuesta es ninguna de las dos:

rho(Delta-score, atomos pesados), n = 21:

| | GLUT1 2.40 A | GLUT3 2.30 A | GLUT3 1.50 A |
|---|---|---|---|
| **Vina 6M2L** | -0.796 | -0.512 | -0.822 |
| **Vina 6M20** | +0.184 | +0.479 | +0.415 |
| **Vinardo 6M2L** | -0.595 | -0.569 | -0.431 |
| **Vinardo 6M20** | -0.031 | +0.398 | +0.494 |

**Lo que manda es cual estructura de PfHT1 se use.** Con 6M2L el Delta-score
queda fuertemente ligado al tamano en las seis combinaciones (-0.43 a -0.82).
Con 6M20 cambia de signo y baja (-0.03 a +0.49). El receptor humano apenas
mueve la aguja.

Y en el puntaje absoluto (Vina, n = 21) **6M2L es el raro**:

| 6M2L | 6M20 | 6THA | 7CRZ | 4ZW9 |
|---|---|---|---|---|
| **-0.715** | +0.292 | +0.115 | -0.085 | -0.002 |

Todos los demas rondan cero. Solo la estructura de 3.70 A premia el tamano.

## 3. Dos lineas independientes senalan a 6M2L

Esto se suma a lo del reanalisis de Huang del 2 de diciembre, donde 6M2L era el
unico receptor que no correlacionaba con la potencia (rho parcial -0.158, n.s.,
frente a +0.33 a +0.43 de los otros tres).

| | sesgo por tamano | potencia (Huang) |
|---|---|---|
| 6M2L 3.70 A | el unico fuerte | el unico que falla |
| los otros cuatro | cerca de cero | +0.33 a +0.43 |

Dos conjuntos de compuestos distintos, dos preguntas distintas, el mismo
receptor senalado. **La hipotesis de que es la resolucion, y no la biologia, se
refuerza.**

### Lo que esto implica, y que nos toca a nosotros

Elegimos 6M2L como primario (pre-especificacion 4.1) por tener el inhibidor
dual unido, y asumimos los 3.70 A a conciencia. El campo lo elige por lo mismo:
Owoloye 2022 y Jiang 2020 trabajan sobre las estructuras con ligando.

Los datos dicen que esa eleccion mete un sesgo por tamano que las otras cuatro
estructuras no tienen. **No cambia ninguna conclusion de este articulo**, porque
las 12 combinaciones son nulas igual, pero es un aporte practico por si solo:
la estructura con el inhibidor unido no es necesariamente la mejor para
dockear.

## 4. Ruido entre semillas: Vinardo es bastante mas ruidoso

DE media y maxima del puntaje entre tres semillas (kcal/mol):

| receptor | Vina media / max | Vinardo media / max |
|---|---|---|
| 6M2L | 0.019 / 0.056 | 0.083 / 1.537 |
| 6M20 | 0.164 / 1.030 | **0.350 / 2.087** |
| 6THA | 0.089 / 0.948 | 0.136 / 0.972 |
| 7CRZ | 0.055 / 0.532 | 0.069 / 0.704 |
| 4ZW9 | 0.030 / 0.183 | 0.039 / 0.293 |

Vinardo es de dos a cuatro veces mas ruidoso que Vina con el mismo
exhaustiveness, y en 6M20 llega a **2.09 kcal/mol** de diferencia entre
semillas para un mismo ligando. Cualquier trabajo que compare compuestos con
Vinardo a una sola semilla y lea diferencias de 1 kcal/mol esta leyendo ruido.
Ese es un resultado metodologico vendible por si solo, y sale gratis de haber
corrido tres semillas.

## 5. Lo que sigue

1. **Fase 4**: Huang en 6THA, para cerrar el 2x2 del otro lado y tener los
   cinco receptores con tres semillas en los dos conjuntos.
2. **GNINA**: la pregunta que queda abierta es si una funcion aprendida se
   comporta distinto donde la fisica falla, y en particular si tambien se
   degrada con 6M2L.
3. Rehacer el reanalisis de Huang con tres semillas, porque hoy es de semilla
   unica.
