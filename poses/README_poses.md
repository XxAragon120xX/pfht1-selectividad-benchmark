# Poses acopladas del par primario

36 archivos de salida de AutoDock Vina: los 18 compuestos con indice de
selectividad definido, en los dos receptores del par primario.

- `6M2L/` : 18 poses en PfHT1 6M2L
- `6THA/` : 18 poses en hGLUT1 6THA

Cada archivo lleva los modos que Vina devolvio para esa corrida (hasta 9; menos
cuando el agrupamiento por RMSD fusiona poses parecidas).

## Procedencia, verificada

El puntaje del modo 1 de cada uno de los 36 archivos coincide **exactamente**
con `produccion/puntajes_largo.csv`, funcion vina, **semilla 1**: desviacion
maxima 0.0000 kcal/mol sobre los 36. Son las corridas de produccion, no una
repeticion.

Eso corresponde a lo que la Seccion 3.2 y el Material Suplementario S5 describen
como "mode 1 at one seed in each receptor", que es el material sobre el que se
corrio PoseBusters.

## Para que sirven

Depositarlos hace verificable la tabla de PoseBusters (Tabla 16), que hasta
ahora era lo unico que el verificador del manuscrito no podia re-derivar.

Faltan ORT10, ORT14 y ORT20: son los tres compuestos excluidos del analisis por
tener uno de sus dos IC50 sin cuantificar, asi que el conjunto esta completo.
