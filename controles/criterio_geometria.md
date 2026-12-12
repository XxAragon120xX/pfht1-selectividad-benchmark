# Criterio de lectura del test de geometría inicial

**Congelado el 2026-12-11, antes de calcular un solo número sobre los 21
compuestos.** Lo único que se ha mirado al escribirlo es qué archivos hay en
disco y qué columnas tienen; no se ha abierto ningún confórmero ni se ha
calculado ninguna energía. Mismo procedimiento que `criterio_exhaustividad.md`
y `criterio_repreparacion.md`: las ramas se fijan antes y después solo se
aplican.

## Por qué hace falta congelarlo

En la sesión decimosexta del 11 dic salieron, sobre **cuatro compuestos**
(ORT1, ORT9, ORT12, ORT15), amplitudes de anillo y energías MMFF relativas que
sugerían un mecanismo: la semilla del embedding fija el plegamiento del anillo,
una minimización local no cruza la barrera de inversión, Vina trata los anillos
como rígidos y su función no puntúa la energía interna del ligando, así que el
docking puede estar recibiendo una geometría tensionada sin que eso aparezca en
el puntaje.

Dos problemas con esas cifras, y los dos son del tipo que este paper critica:

1. **Los cuatro compuestos se eligieron porque cambian el signo de Delta**, o
   sea un subconjunto seleccionado por el desenlace. Es post hoc.
2. **Ningún script las reproduce.** La tabla de amplitudes vive solo como texto
   en la bitácora, el CSV de anotaciones que quedó en disco tiene `nan` en las
   columnas de torsión y de pucker, y el cálculo de energía MMFF no existe en
   ningún script del proyecto. Es la trampa 12 en versión bitácora.

Este test es la prueba de verdad: los 21 compuestos, las tres preparaciones que
ya están en disco, sin dockear nada.

## Qué se mide

Los confórmeros de partida de las tres preparaciones ya existen:

| preparación | semilla ETKDGv3 | archivos |
|---|---|---|
| producción | 42 | `ortiz_prep/ORT*.pdbqt` (solo pdbqt) |
| repreparación 1 | 2024 | `produccion/reprep2024/ligandos/ORT*.sdf` |
| repreparación 2 | 7 | `produccion/reprep7/ligandos/ORT*.sdf` |

**Reconstrucción homogénea, obligatoria para los tres.** No se comparan los
archivos tal cual: el de producción es `.pdbqt` (órdenes de enlace perdidos,
trampa 2, e hidrógenos solo polares) y los otros dos son `.sdf` de RDKit con
todos los hidrógenos. Para cada confórmero:

1. Leer las **coordenadas de átomos pesados**.
2. Asignar órdenes de enlace con `AssignBondOrdersFromTemplate` desde el SMILES
   de `datos/ortiz2015_pfht.csv`, igual que hace `controles/pdbqt2sdf.py`.
3. `AddHs(addCoords=True)` y minimizar **solo los hidrógenos** con MMFF94s,
   **átomos pesados fijos**.

Así la comparación es sobre la geometría de átomos pesados, que es exactamente
lo que entra al docking, y no sobre qué conjunto de hidrógenos traía cada
archivo. Si algún compuesto no pasa la plantilla, se declara y se excluye del
análisis **nombrándolo**, nunca en silencio (trampa 12: todo script que arme un
conjunto asierta el n esperado antes de calcular).

El Delta de cada preparación sale de los CSV que ya están congelados:
`produccion/puntajes_largo.csv` (42), `puntajes_reprep2024.csv`,
`puntajes_reprep7.csv`. Delta = puntaje(6M2L) − puntaje(6THA), Vina,
exhaustividad 16, **media de las 3 semillas de docking**, que es la convención
del paper.

## El desenlace primario, fijado aquí

**rho de Spearman entre, por compuesto:**

- **x = dispersión de tensión**: max − min, sobre las tres preparaciones, de la
  energía MMFF94s relativa del confórmero (átomos pesados fijos, H relajados),
  en kcal/mol.
- **y = dispersión de Delta**: max − min, sobre las tres preparaciones, de
  Delta, en kcal/mol.

**n = 21.** El n = 18 de los que tienen SI definido va como sensibilidad, no
como primario: Delta está definido para los 21 y la pregunta de este test no
necesita el SI.

**Umbral de éxito, fijado antes de mirar: `rho >= 0.50` y `p < 0.05`, con rho
POSITIVO.** Más dispersión de tensión entre preparaciones, más se mueve el
Delta. Un rho negativo de cualquier magnitud es un fallo del mecanismo
propuesto, no un hallazgo del signo contrario.

**Efecto mínimo detectable:** con n = 21, alfa 0.05 a dos colas y potencia 0.80,
|rho| ~ 0.58. O sea que un nulo aquí dice que **no hay un efecto fuerte**, no
que no haya efecto, igual que el n = 18 del desenlace principal del paper. Esa
frase va en el texto tal cual, salga lo que salga.

## Secundarios, y ninguno se reporta solo

- **S1. Pucker, continuo.** Por compuesto, el máximo sobre sus anillos
  saturados de 5 y 6 miembros del recorrido de **theta de Cremer-Pople**
  (max − min sobre las tres preparaciones). Spearman contra y. Se usan los
  parámetros de Cremer-Pople propiamente dichos — (Q, theta, phi) para anillos
  de 6, (q2, phi2) para los de 5 — y **no** la amplitud suma|tau| de la sesión
  decimosexta, que es un indicio y no una clasificación.
- **S2. Pucker, categórico.** Clases para anillos de 6: **silla** si
  theta <= 30 o theta >= 150; **bote/bote torcido** si 60 < theta < 120;
  **media silla / sobre** en el resto. Se compara la dispersión de Delta de los
  compuestos que cambian de clase entre preparaciones contra la de los que no,
  con Mann-Whitney y **p exacto** (trampa 13: con n pequeño, nunca el
  asintótico).
- **S3. Control de especificidad, y es el importante.** Dispersión del RMSD
  interno de átomos pesados entre preparaciones (`GetBestRMS`, alineamiento
  óptimo, así que es diferencia de geometría y no de colocación), contra y.
  El RMSD mide *cualquier* cambio de geometría; la tensión mide el mecanismo
  concreto. Si el RMSD correlaciona igual o mejor que la tensión, los datos
  **no separan** las dos explicaciones.

## Controles de confusión, fijados aquí

- **C1.** Spearman parcial de (x, y) controlando **átomos pesados** y **número
  de enlaces rotables**. Una molécula más grande y más flexible cambia más de
  todo. Si el rho crudo pasa el umbral y el parcial cae por debajo de 0.30, se
  reportan los dos y **no** se afirma que el efecto sea independiente del tamaño
  y la flexibilidad.
- **C2.** Los compuestos **sin ningún anillo saturado de 5 o 6** se nombran y se
  reportan aparte en los secundarios, pero **siguen dentro del primario**: la
  dispersión de tensión está definida para ellos de todos modos, y sacarlos
  sería elegir el conjunto después de verlo.

## Las ramas

**RAMA A — `rho >= 0.50`, `p < 0.05`, positivo.** El mecanismo se sostiene en
el conjunto completo. Entra en 3.8 como resultado medido, con las cifras de los
21, y **la tabla de los cuatro compuestos se retira** en favor de la de los 21:
ya no hace falta un subconjunto seleccionado. En 2.7 entra una desviación nueva
diciendo que el test tiene criterio congelado propio pero es **post hoc frente a
la pre-especificación original**, que no anticipaba mirar la geometría de
partida.

**RAMA B — `0.30 <= rho < 0.50`, o `rho >= 0.50` con `p >= 0.05`.** Solo
sugerente. Una frase en la Discusión con la cifra y con la declaración explícita
de que **no alcanza el umbral fijado de antemano**. Nada en el Abstract y nada
en las Conclusiones. La tabla de los cuatro compuestos no se promueve a
resultado.

**RAMA C — `|rho| < 0.30`, o rho negativo.** El mecanismo **no generaliza**. La
observación de los cuatro compuestos se declara un subconjunto seleccionado que
no se sostiene en el conjunto completo, y **se retira de todas partes**. El
paper se queda solo con la magnitud de la varianza de preparación, que ya está
establecida por dos repreparaciones independientes y no depende de este test.
Esta rama se escribe igual que las otras, aunque sea la que no conviene.

**RAMA D — transversal, se aplica salga lo que salga.** Si la dispersión del
RMSD interno (S3) correlaciona con y **igual o más** que la dispersión de
tensión, lo que se afirme se formula como **"la geometría de partida"** y no
como **"la tensión del anillo"**, porque los datos no distinguen una de la otra.

## Reglas de aplicación

- **Una sola lectura.** El criterio se aplica una vez. Si el script tiene un
  defecto, se corrige, se anota la corrección en la bitácora y **el criterio no
  se toca**.
- Las cifras de la sesión decimosexta (amplitudes 228/332/315 y energías
  +6.8/+7.0) **no se usan como referencia ni se dan por buenas**: si el script
  nuevo las reproduce sobre esos cuatro, bien; si no, manda el script.
- Todo en un solo script, `scripts/analisis_geometria_preparacion.py`, que
  escribe su CSV por compuesto para que cualquier cifra del texto se pueda
  cotejar a mano.
