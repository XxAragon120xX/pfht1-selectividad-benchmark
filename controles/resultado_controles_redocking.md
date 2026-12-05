# Resultado de los controles de redocking

Fecha: 2026-12-02. Pre-especificacion seccion 6.11. Criterio fijado de
antemano: RMSD del modo 1 <= 2.5 A. Tres semillas (1, 2, 3), exhaustiveness 16.
RMSD con correccion de simetria (spyrmsd, isomorfismo de grafos), sin realinear.

## Resumen

| Control | RMSD modo 1 (s1, s2, s3) | Veredicto | Puntaje medio +/- DE | Rango entre semillas |
|---|---|---|---|---|
| Glucosa -> 6M20 (PfHT1) | 0.98, 0.98, 0.98 | **PASA** | -6.381 +/- 0.004 | 0.007 |
| C3361 -> 6M2L (PfHT1) | 4.03, 4.01, 3.15 | **FALLA** | -6.543 +/- 0.265 | 0.511 |
| C3361 -> 7CRZ (hGLUT3) | 8.76, 8.75, 8.53 | **FALLA grave** | -6.742 +/- 0.077 | 0.145 |

Ninguna caja se ajusto despues de ver estos numeros, como exige la seccion 6.11.

## 1. La configuracion es correcta: lo demuestra la glucosa

La glucosa reproduce su pose cristalografica a **0.98 A, identico en las tres
semillas**. La preparacion de receptores, la definicion de la caja y la
configuracion de Vina funcionan. **Los fallos que siguen no son artefactos
tecnicos.** Este control es la base que permite interpretar todo lo demas.

## 2. En PfHT1 el azucar se ancla bien; la cola no

Descomposicion por fragmentos del desplazamiento del centroide:

| | azucar (11 atomos) | cola undecenilo (12 atomos) |
|---|---|---|
| 6M2L s1 | 1.26 A | 3.43 A |
| 6M2L s2 | 1.35 A | 3.64 A |
| 6M2L s3 | 1.57 A | 2.08 A |

El docking coloca la cabeza de glucosa esencialmente donde va (1.3-1.6 A) y
falla al ubicar la cola flexible. El RMSD global de 3-4 A lo domina la cola.

**Por que importa**: esa cola es el brazo que ocupa el sitio alosterico, y es
justamente el fragmento que confiere selectividad. Es decir, **la parte de la
molecula que decide la selectividad es la que el docking coloca peor.** Eso es
una explicacion mecanistica, no una excusa.

## 3. En hGLUT3 la pose esta mal, y es reproducible

| | azucar | cola |
|---|---|---|
| 7CRZ s1 | 9.21 A | 5.69 A |
| 7CRZ s2 | 9.31 A | 5.55 A |
| 7CRZ s3 | 9.31 A | 5.70 A |

El centroide del azucar cae a **9.2-9.3 A** de su posicion cristalografica. La
dispersion entre semillas es de 0.1 A: **no es ruido de muestreo, es una
respuesta equivocada y estable**.

Y no es un problema de caja: la caja de 7CRZ se definio a partir del propio
C3361 cristalografico de esa estructura, asi que la pose correcta esta dentro
de la caja. El ligando se va a otro subsitio **porque la funcion de puntuacion
lo prefiere**: el modo equivocado puntua -6.829, mejor que cualquier cosa que
encuentre en 6M2L.

### Consecuencia para el campo, no solo para este articulo

El receptor humano es el **denominador de toda cuenta de selectividad**. Si la
pose en el ortologo humano esta mal por 9 A, entonces todo Delta-score o
Delta-Delta-G de selectividad publicado para este par descansa sobre una pose
equivocada del lado humano. Eso incluye las afirmaciones de selectividad de
Owoloye et al. 2022 contra 6THA.

Agravante: en 6THA **no hay ligando cristalografico**, asi que ahi no se puede
comprobar nada. 7CRZ es la unica ventana que existe para auditar la calidad de
pose del lado humano, y lo que muestra es un fallo.

## 4. El ruido por semilla, cuantificado

| Ligando | Rango del puntaje entre 3 semillas |
|---|---|
| Glucosa (rigida, 12 atomos) | **0.007 kcal/mol** |
| C3361 en 6M2L (11 enlaces rotables) | **0.511 kcal/mol** |
| C3361 en 7CRZ | 0.145 kcal/mol |

Con exhaustiveness 16, un ligando flexible varia medio kcal/mol solo por
cambiar la semilla. La propagacion a una diferencia de dos puntajes da un ruido
del orden de **0.7 kcal/mol**.

### Esto afecta al manuscrito actual

La Tabla 4 reporta Delta-Score de Vina de +0.29 (A2), +0.36 (A1), +0.42 (Z5),
+0.50 (2S) y +0.66 (A10). **Todos esos valores estan dentro del ruido de
muestreo** y no se pueden interpretar como preferencia por una proteina u otra.
Solo TH-PF02 (+1.63), D01 (+1.47) y TH-PF01 (+1.36) superan claramente el
ruido. Hay que recalcular con varias semillas o retirar esa lectura.

Dato relacionado: C3361 en 6M2L dio -6.872 con semilla 42 (corrida de
`docking_local`) y -6.328 con semilla 1. El valor -6.302 de las Tablas 1 y 2 del
manuscrito cae dentro de ese rango, asi que proviene de una corrida con otra
semilla, no de un error.

## 5. Que hacer con esto

1. **No se ajusta ninguna caja.** El criterio se fijo antes y se respeta.
2. Los dos fallos se reportan como **resultado**, no como problema tecnico. Son
   el hallazgo mas fuerte hasta ahora y preceden a todo el analisis principal.
3. El analisis primario de selectividad sigue adelante, pero se interpreta a la
   luz de esto: si el Delta-score no predice selectividad, ya sabemos por que.
4. Se anade un desenlace: para los compuestos de Ortiz no hay pose
   cristalografica, pero se puede reportar que fraccion de sus poses cae en el
   subsitio correcto segun la referencia de glucosa.
5. Conviene verificar el estado conformacional de 6M2L, 6M20, 7CRZ y 6THA
   (6THA declara "inward conformation"). Si PfHT1 y GLUT1 estan en estados
   distintos, parte del Delta-score seria conformacional y no de secuencia.

## 6. Desviaciones respecto a la pre-especificacion 1.1

| Desviacion | Motivo |
|---|---|
| El control de redocking en 6THA no se ejecuto | 6THA no contiene ningun ligando en el sitio: solo detergente (BNG), PEG (P33) y cloruro. Era imposible como estaba especificado |
| Se anadio el redocking de C3361 en 7CRZ | Sustituye al anterior y es mejor: 7CRZ si tiene C3361 cristalografico y permite auditar el lado humano |
