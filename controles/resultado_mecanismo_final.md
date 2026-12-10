# El mecanismo del fallo, resuelto (2026-12-05)

Tres pruebas encadenadas: RMSD de los 9 modos, puntuacion directa de la pose
cristalografica, y repeticion de todo con el anomero correcto.

## 1. El defecto del anomero era real pero no material

Se redockearon ambos anomeros en ambos receptores, 3 semillas.

| | efecto sobre el puntaje | mejor RMSD de 9 modos (alfa) |
|---|---|---|
| 6M2L | 0.04 kcal/mol | 2.97 A |
| 7CRZ | 0.12 kcal/mol | 5.39 A |

El anomero mueve el puntaje entre 0.04 y 0.12 kcal/mol, frente a un efecto de
0.76 a 1.00 que hay que explicar. **No rescata el control**: con el anomero
correcto el redocking sigue fallando el criterio de 2.5 A en los dos receptores.

El control queda corregido y la conclusion no cambia. Esto se reporta asi:
defecto detectado, corregido, sin consecuencias.

## 2. Los dos receptores fallan por razones OPUESTAS

Comparacion limpia, anomero alfa contra anomero alfa:

| receptor | pose cristalina minimizada | docking, modo 1 | diferencia | diagnostico |
|---|---|---|---|---|
| **6M2L** (PfHT1) | -5.561 | -6.559 | **+1.00** | la cristalina puntua PEOR -> **falla la PUNTUACION** |
| **7CRZ** (hGLUT3) | -7.586 | -6.822 | **-0.76** | la cristalina puntua MEJOR -> **falla el MUESTREO** |

**En PfHT1 la funcion prefiere genuinamente la pose equivocada.** Aunque el
muestreo fuera perfecto, clasificaria la pose cristalografica por debajo de la
que encuentra. Subir exhaustiveness no puede arreglarlo.

**En hGLUT3 la funcion acertaria si encontrara la pose correcta**: la puntua
0.76 mejor. Con exhaustiveness 16 y 9 modos, Vina nunca llega a ella.

Consistente con los 9 modos: en 7CRZ ninguno de los 27 modos baja de 5.39 A,
aunque exista una pose mejor puntuada dentro de la caja.

## 3. Lo que esto le da al articulo

El Delta-score resta un numero que viene de un fallo de puntuacion menos un
numero que viene de un fallo de muestreo. **Son dos magnitudes de naturaleza
distinta**, y eso explica mecanisticamente por que su diferencia no lleva
informacion de selectividad. Ya no es una conjetura: esta medido.

## 4. Correccion de lo que yo habia escrito

En el borrador v1 de la Discusion escribi que "el ligando se va a otro subsitio
porque la funcion de puntuacion lo prefiere", referido a **7CRZ**. Es
exactamente donde no es cierto: ahi la funcion prefiere la pose correcta y la
busqueda no la encuentra. Donde si es cierto es en 6M2L, donde no lo afirme.
Ese parrafo hay que reescribirlo entero.

## 5. Experimento pendiente que cerraria la historia

Si en 7CRZ el problema es solo muestreo, exhaustiveness 128 deberia encontrar la
pose cristalografica. Son 3 corridas. Si aparece, el diagnostico queda
confirmado por los dos extremos: en un receptor el fallo se arregla con mas
busqueda y en el otro no.
