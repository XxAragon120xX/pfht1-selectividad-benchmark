# CHANGELOG

Rastro de auditoría del análisis de selectividad PfHT1/hGLUT. Lo que está aquí se
retiró del manuscrito durante el recorte del 12 dic 2026 porque es historia del
cuaderno y no del resultado: en el texto queda el efecto neto, y aquí el detalle.
Nada de esto cambia ninguna cifra publicada.

La historia completa y fechada está en `RESUMEN.md`, que es el archivo maestro del
proyecto. Este archivo recoge solo lo que el manuscrito citaba y dejó de citar.

## Versiones internas anteriores del análisis

**Intervalos de confianza.** Todos los intervalos se recalcularon bajo una sola
implementación después de fijar el plan, porque los intervalos citados en versiones
internas anteriores no se podían reproducir. Las estimaciones puntuales y los valores p
no se vieron afectados. El manuscrito (2.7, segunda desviación) declara el recálculo;
el motivo queda aquí.

**Tablas 8, 9 y 11, conjunto secundario.** Las correlaciones tabuladas para ese
conjunto en versiones internas anteriores reproducen exactamente, a tres decimales en
las diecisiete entradas de las Tablas 8, 9 y 11, una vez se le dan al compuesto
afectado por la colisión de nombres los puntajes que entonces llevaba. Lo que estaba
mal en esas tablas era los puntajes de un compuesto y dos etiquetas de un pie de
figura, **no** la composición del conjunto ni la elección de semillas. Los valores que
se publican difieren de aquellos en 6M20, 7CRZ y 4ZW9, **entre 0,021 y 0,051**, y son
idénticos en 6M2L y 6THA. Es decir: la discrepancia que de otro modo habría que haber
declarado como inexplicada queda explicada por la colisión, y no queda ninguna abierta.

**Conjunto de 56 frente a 57 compuestos.** El compuesto recuperado tras la colisión
estuvo fuera del conjunto en versiones internas anteriores. El análisis de
sensibilidad sobre los 56 sigue en el manuscrito (3.7), ahora justificado como una
decisión que el lector puede querer ver puesta a prueba, sin la remisión al cuaderno.

## Colisión de nombres de archivo en el conjunto secundario

El sistema de archivos usado no distingue mayúsculas de minúsculas, así que dos
compuestos cuyos identificadores difieren solo en la caja compartieron una misma
entrada de docking: un conjugado de la serie secundaria nunca se dockeó, y los puntajes
registrados bajo su identificador eran los de la otra molécula.

Cómo se encontró: comprobando el conteo de átomos pesados de la entrada de docking de
cada compuesto contra su estructura. Esa comprobación confirmó además los otros 56
compuestos de ese conjunto, los 21 del conjunto primario y las entradas de las dos
repreparaciones: todos son las moléculas que dicen ser.

Qué se corrigió: la comprobación corre ahora automáticamente antes de cualquier
docking, y las entradas de los dos conjuntos llevan prefijo para que la colisión no
pueda repetirse. El compuesto afectado se preparó y dockeó bajo el protocolo de
producción y se reportan sus propios puntajes.

## Trabajo pendiente que estaba listado en el manuscrito

La sección "Outstanding work before submission" se retiró del manuscrito el 12 dic
2026: un artículo enviado no lleva su propia lista de tareas. Su contenido vive en la
sección 9 de `RESUMEN.md`, que es donde se sigue. Era: extender el experimento de
varianza de preparación a varios confórmeros por compuesto variando también la
protonación y el generador; validación con PoseBusters a escala; análisis de
sensibilidad a la protonación; rescoring con funciones adicionales, incluida alguna
aprendida; y un estudio estructural de los sitios de unión de los cinco receptores,
que necesita una superposición independiente de secuencia validada contra el sitio
(el primer intento colocó los dos transportadores humanos a más de 20 Å del sitio y
se descartó en vez de reportarse).

## Tabla canonica de puntajes (12 dic 2026)

El deposito lleva **una** tabla de puntajes, no dos. Las 2.370 corridas estaban
repartidas en dos archivos: `produccion/puntajes_largo.csv` (2.340 filas, 78
ligandos) y `produccion/puntajes_2s_huang.csv` (las 30 del compuesto recuperado
de la Seccion 2.7). Quien descargara la tabla larga contaba 2.340, no las 2.370
que declara el manuscrito.

`scripts/tabla_canonica.py` genera `produccion/puntajes_canonica.csv` a partir de
las dos fuentes, que **quedan intactas**: el script no sobrescribe nada, asi que
ningun analisis existente cambia y ningun script que asierte el tamano de la
tabla larga se rompe. El esquema es largo, una fila por corrida, con `batch` para
distinguir el lote (`production` / `recovered_2s`), de modo que la desviacion de
la Seccion 2.7 es visible en los propios datos y el analisis de sensibilidad sin
ese compuesto se obtiene filtrando.

Guardias que corren antes de escribir: 2.370 filas, 79 ligandos (21 primary, 57
secondary, 1 reference), las cinco combinaciones de receptor x funcion x semilla
completas para cada ligando, sin duplicados, todos los puntajes numericos, y
ninguno de los compuestos reservados presente.

`batch_date` va vacia para el lote de produccion a proposito: nunca se registro
la fecha por corrida, y la fecha de modificacion del csv es del 11 dic, cuando se
le quitaron los compuestos reservados, no de cuando se corrio. La ventana de las
fases esta en la Tabla 1 del manuscrito.

SHA-256:

| archivo | suma |
|---|---|
| `produccion/puntajes_largo.csv` | `72ca2a90bcbcef9de5a92bbe7ad969c07fb3d60bcbf999a14aea2c095691bf34` |
| `produccion/puntajes_2s_huang.csv` | `2141613cb63ef1b9c3215996a8eb4f83a487c41a2936ac1f1a79b35c9e74ea46` |
| `produccion/puntajes_canonica.csv` | `c1166838bf815ffe92afe7ff4f504964d0310fd4418a6d557d79a57e86c22604` |

Las 30 filas que antes llevaban la etiqueta `2s` eran del compuesto propio 2S y
no entran en la tabla canonica, coherente con que el articulo dice que esas 150
corridas no se depositan. Quedan en
`produccion/auditoria_filas_2S_propio.csv`, **fuera del repositorio**.
