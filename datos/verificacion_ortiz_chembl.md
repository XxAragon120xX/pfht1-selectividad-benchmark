# Verificacion independiente del conjunto de Ortiz contra ChEMBL

Fecha: 2026-12-05. Via: API REST de ChEMBL (compound_record -> molecule),
comparacion por InChIKey calculado con RDKit, no a ojo.

## 1. Cobertura

De los 21 compuestos, **9 tienen codigo resoluble en ChEMBL** (8 TCMDC del
conjunto TCAMS de GSK y GNF-Pf-3184). Los otros 12 son codigos de catalogo
(F052-* de ChemDiv, Amb* de Ambinter) y no son verificables por esta via.

## 2. Resultado: 7 coinciden, 2 estan intercambiados

| codigo | ChEMBL | veredicto |
|---|---|---|
| TCMDC-125163 | CHEMBL527419 | coincide (fila 1) |
| TCMDC-137335 | CHEMBL579584 | coincide (fila 2) |
| TCMDC-137333 | CHEMBL525506 | coincide (fila 3) |
| TCMDC-125226 | CHEMBL586471 | coincide (fila 4) |
| **TCMDC-124979** | **CHEMBL548422** | **DIFIERE: su estructura es la que tenemos en la fila 6** |
| **TCMDC-124945** | **CHEMBL529312** | **DIFIERE: su estructura es la que tenemos en la fila 5** |
| GNF-Pf-3184 | CHEMBL581225 | coincide (fila 7) |
| TCMDC-123720 | CHEMBL586888 | coincide (fila 8) |
| TCMDC-125281 | CHEMBL525486 | coincide (fila 9) |

**La transposicion esta confirmada y es un intercambio exacto**: cada una de las
dos filas lleva la estructura de la otra. No hay una tercera posibilidad.

Esto deja de ser una sospecha leida de un dibujo y pasa a ser un hecho
verificable contra el deposito original de GSK, que es la fuente primaria de la
identidad de esos compuestos.

## 3. Que implica para el analisis

El IC50 se reporta por **codigo**, asi que la actividad viaja con el codigo. Por
tanto la estructura correcta para cada codigo es la de ChEMBL, y hay que
**intercambiar los SMILES de las filas 5 y 6**.

Coste: redockear 2 compuestos en 5 receptores, 2 funciones, 3 semillas = 60
corridas.

**La conclusion del articulo no cambia.** El analisis de sensibilidad ya
publicado en resultado_fase1.md muestra que excluir esas dos filas deja
rho = +0.049 y acierto de signo 6/16, igual de nulo que el primario. Corregir
esto mejora la calidad del dato, no el resultado.

## 4. Lo que NO queda resuelto: los IC50

ChEMBL tiene depositado el **cribado primario** de ese trabajo (documento
CHEMBL3433997), no la tabla de dosis-respuesta del articulo. Se nota porque la
gran mayoria de los compuestos estan fijados exactamente en 12000 nM, que es el
techo del ensayo (= inactivo).

Comparacion para las dos filas en disputa:

| | nuestro PfHT | nuestro GLUT1 | ChEMBL PfHT | ChEMBL GLUT1 |
|---|---|---|---|---|
| fila 5 | 3.4 | **0.25** | 3.726 | **3.143** |
| fila 6 | 12.0 | **0.66** | 6.625 | **4.068** |

Los valores de PfHT son del mismo orden; **los de GLUT1 difieren por un factor
de diez**. Pero no se puede concluir que los nuestros esten mal: son dos capas
de datos distintas (cribado primario frente a dosis-respuesta), y nuestros 21
valores van de 0.039 a 91 uM, que es un rango de dosis-respuesta real y no un
cribado con techo.

**Queda abierto y solo lo resuelve el articulo original.** Hay un detalle
inquietante que conviene mirar: nuestro IC50 de PfHT para la fila 6 es
exactamente 12.0 uM, que coincide con el techo del ensayo en ChEMBL. Si ese
valor fuera un ">12" censurado y no una medida, su indice de selectividad seria
una cota y no un numero, y esa fila tendria que salir del analisis.

## 5. Pendiente

1. Intercambiar los SMILES de las filas 5 y 6 y redockear (60 corridas).
2. Leer la tabla de IC50 del articulo original de Ortiz y comprobar en
   particular si el 12.0 de la fila 6 esta censurado.
3. Los 12 compuestos de catalogo siguen sin verificacion independiente.
