# ¿Predice el docking la selectividad por PfHT1 frente a GLUT1 humano?

Benchmark retrospectivo pre-especificado. Datos, scripts y análisis.

**Estado: en curso. Este repositorio aún no acompaña a un artículo publicado.**

## Por qué existe este repositorio

Las afirmaciones computacionales de selectividad por el transportador de hexosas
de *Plasmodium falciparum* (PfHT1) frente a sus ortólogos humanos se hacen de
forma rutinaria como una diferencia entre puntajes de docking, y nunca se han
contrastado con selectividad medida. Aquí se contrastan.

## Pre-especificación

`preespecificacion_v1.1.md` fija el desenlace primario, los umbrales y el plan de
análisis. **Cronología, declarada con honestidad:**

| cuándo | qué |
|---|---|
| 1 dic 2026 | Conjunto de Huang ya dockeado en 4 receptores (estudio anterior) |
| 1 dic 2026 | Conjunto de selectividad de Ortiz ensamblado, **sin dockear** |
| 2 dic 2026, 17:03 / 17:15 | Pre-especificación v1 / v1.1 escritas |
| 2 dic 2026, 17:29 | Primera corrida (controles de redocking) |
| después | Fase 1: primer docking del conjunto de Ortiz |

La pre-especificación es anterior a todo docking del conjunto de Ortiz, que es el
que sostiene el desenlace primario. Los resultados de Huang en cuatro receptores
**sí se conocían** al escribirla y pudieron informar la elección de 6M2L como
receptor primario. Esto no es un registro previo (*registered report*): es una
pre-especificación con una marca temporal verificable a partir de este
repositorio.

## Organización

| carpeta | contenido |
|---|---|
| `datos/` | Conjuntos de compuestos con actividad medida y su verificación contra las fuentes |
| `produccion/` | Scripts de docking y resultados por fase; `puntajes_largo.csv` reúne 1.002 corridas |
| `controles/` | Controles de redocking, RMSD con corrección de simetría, hallazgo del anómero |
| `ortiz_prep/` | Preparación de ligandos y receptores, verificación de la caja |
| `figuras/` | Figuras del manuscrito |
| `scripts/` | Utilidades compartidas |

Las salidas crudas de docking (~2.000 archivos) no están en git; se depositan en
Zenodo con el resto.

## Resultado principal

El desenlace primario es nulo: ρ = −0,039 entre la diferencia de puntajes y
log₁₀ del índice de selectividad (n = 18). Las doce combinaciones de receptor y
función de puntuación son nulas. Dos descriptores triviales tampoco predicen la
selectividad, de modo que el fallo no es una tarea fácil mal hecha.

## Licencia

Código bajo MIT. Datos derivados de literatura publicada; cada fuente se cita en
`datos/`.
