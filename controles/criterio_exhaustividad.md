# Criterio de lectura del control de exhaustividad

**Escrito ANTES de correr nada a exhaustividad 128.** Fecha: 2026-12-10.
Sellado en el repositorio por el commit que introduce este archivo; ese commit
es anterior a cualquier salida de `salidas_exh128/`.

## Qué se corre

C3361, anómero alfa (`anomero/C3361_alfa.pdbqt`), AutoDock Vina **1.2.5**, el mismo
binario `docking_local/vina.exe` que produjo las 2520 corridas de producción, misma
caja, 9 modos, 3 semillas (1, 2, 3), **exhaustividad 128** (frente a 16 en producción).

Dos receptores, por simetría: **7CRZ** (hGLUT3, donde el diagnóstico actual es fallo de
muestreo) y **6M2L** (PfHT1, donde el diagnóstico actual es fallo de puntuación).

Referencias de RMSD: `ref/ref_C3361_7CRZ.pdb` y `ref/ref_C3361_6M2L.pdb`.
RMSD simétrico sin realineamiento, igual que en la Tabla 3.

## Valores vigentes contra los que se compara

| receptor | RMSD modo 1 a exh 16 | mejor de 9 modos | cristalina minimizada | dockeado m1 |
|---|---|---|---|---|
| 7CRZ | 10.05 / 8.12 / 9.59 Å | 5.39 Å | **−7.586** | −6.822 |
| 6M2L | 3.93 / 3.94 / 4.06 Å | 2.97 Å | **−5.561** | −6.559 |

## Cuatro ramas, fijadas de antemano

Criterio de recuperación: **RMSD ≤ 2.5 Å**, el mismo umbral pre-fijado de la Tabla 3.
Se evalúa por receptor. "Mejor puntaje" = puntaje del modo 1 a exh 128.

1. **Recupera la pose en el modo 1** (RMSD ≤ 2.5 Å, modo 1).
   → El fallo a exh 16 era de **MUESTREO**. En 7CRZ confirma el diagnóstico de la
   Tabla 4 y lo convierte en demostración.

2. **La pose aparece en algún modo 2-9 pero no en el 1** (algún modo ≤ 2.5 Å,
   modo 1 > 2.5 Å).
   → El muestreo sí la alcanza y el fallo es de **ORDENAMIENTO (ranking)**: la función
   la encuentra pero no la pone primero. Es un diagnóstico distinto del de la Tabla 4
   y hay que reescribirlo como tal.

3. **No la recupera en ningún modo y el mejor puntaje es ≤ −7.59 kcal/mol**
   (es decir, igual o mejor que la cristalina minimizada de 7CRZ, −7.586).
   → La búsqueda encontró algo igual o mejor que la pose cristalina: el problema es de
   **PUNTUACIÓN**, no de muestreo, y **el diagnóstico de muestreo de la Tabla 4 cae**.
   Hay que reescribir la sección 3.2 y el abstract.

4. **No la recupera en ningún modo y el mejor puntaje es > −7.59 kcal/mol**
   (peor que la cristalina minimizada).
   → Sigue siendo **MUESTREO**: la función aún preferiría la pose cristalina y la
   búsqueda no llega a ella ni a exhaustividad 128. El diagnóstico se mantiene, pero
   se reporta que 128 no basta, lo cual es un resultado más fuerte, no más débil:
   el fallo no se arregla subiendo el esfuerzo por un factor de 8.

En 6M2L el diagnóstico vigente es de puntuación, así que la predicción es la rama 3 o 4
con el mejor puntaje por debajo de −5.561: la búsqueda vuelve a encontrar algo que la
función prefiere a la pose cristalina. Si en 6M2L saliera la rama 1 o 2, el diagnóstico
de puntuación de la Tabla 4 quedaría en duda y habría que revisarlo.

## Qué NO decide este control

Nada sobre el desenlace primario. El sesgo por tamaño, el nulo y las 12 combinaciones no
dependen de este control. C3361 **no está en el conjunto de prueba**: es el ligando
cristalográfico, y el diagnóstico sale de un solo ligando. Esa limitación se declara en
el manuscrito con independencia de lo que salga aquí.

## Control adicional, ya medido

RMSD de la pose cristalina **minimizada en sitio** (`--local_only`) frente a la original,
átomos pesados, orden atómico idéntico:

| receptor | RMSD | desplazamiento máximo |
|---|---|---|
| 6M2L | **0.632 Å** | 1.287 Å |
| 7CRZ | **0.322 Å** | 0.565 Å |

Ambos muy por debajo de 2 Å, así que la minimización no sacó la pose de su sitio y la
comparación de la Tabla 4 sí es contra la pose cristalográfica. Va al manuscrito.
