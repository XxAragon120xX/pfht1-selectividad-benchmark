# CHEMBL4697: tabulación completa de los tipos de ensayo

**Cerrado el 2026-12-11 (decimoséptima sesión).** Sustituye al PEND del
manuscrito y a la frase cualitativa que decía que no se había tabulado el total.

## Cómo se obtuvo

API pública del EBI, endpoint `activity`, filtrando por
`target_chembl_id=CHEMBL4697`. **No es una muestra: se recorrieron los 14.248
registros** en 15 páginas de 1.000, agregando en la propia página del navegador
con `only=standard_type,assay_type,assay_description,bao_label,assay_chembl_id`,
que es lo que evita descargar los registros enteros.

    https://www.ebi.ac.uk/chembl/api/data/activity.json
        ?target_chembl_id=CHEMBL4697&limit=1000&only=...&offset=N

El `total_count` que devuelve la propia API es **14.248**, que es la cifra que
el manuscrito ya citaba, y los registros leídos son **14.248**: cuadra exacto.
Vía el navegador, porque el EBI está bloqueado desde el contenedor y desde
WebFetch (trampa 7). El conector de ChEMBL no sirve para esto: topa en 1.000
registros por consulta.

## El resultado: solo hay CINCO ensayos en todo el blanco

| n | % | ensayo |
|---|---|---|
| **13.243** | **92,95** | ST_JUDE_LEISH. Citotoxicidad **a 2 µM, concentración única**, frente a promastigotes transgénicos de *Leishmania mexicana* **LmPfHT**, deficientes en transporte de glucosa y complementados con el transportador de hexosas de *P. falciparum*. Lectura por contenido de ADN con SYBR green, in vitro |
| 792 | 5,56 | ST_JUDE_LEISH. Misma línea LmPfHT y misma lectura SYBR green, pero **con curva de concentración** |
| 177 | 1,24 | Ensayos de excreción de lactato sobre cultivos de *P. falciparum*, 48 h, LC-MS |
| 28 | 0,20 | Inhibición de la captación de D-glucosa mediada por PfHT **expresado en ovocitos de Xenopus** |
| 8 | 0,06 | Inhibición de la captación de [³H]glucosa en PfHT **expresado en ovocitos de *Xenopus laevis*** |

**Agregados:**

- **14.035 de 14.248 (98,50 %) son los dos ensayos ST_JUDE_LEISH**, o sea
  proliferación de un protozoo sustituto que depende de PfHT para la glucosa.
- **36 de 14.248 (0,25 %) son captación directa en el transportador**, los dos
  ensayos de ovocitos sumados.
- Por tipo de ensayo: **F (funcional) 14.063, B (unión) 185**. Nada de ADME,
  toxicidad ni sin clasificar.
- Por `standard_type`: **Inhibition 13.243, IC50 851, kon 59, k_off 59, Ki 36**.
- Por `bao_label`: assay format 14.035, single protein format 177,
  cell-based format 36.

## Lo que esto le hace al párrafo de Owoloye

**Owoloye et al. 2022 declara CHEMBL4697 y 13.243 SMILES. Ese número es
exactamente el del primer ensayo de la tabla.** O sea que el eje de actividad de
su R = 0.91 es, registro por registro, **la citotoxicidad SYBR green a una sola
concentración de 2 µM** frente a promastigotes de *Leishmania* complementados
con PfHT. No es afinidad, no es inhibición del transportador medida
directamente, y no es una curva de concentración.

**Lo que SÍ hay que conceder, para ser justos:** la línea LmPfHT depende de PfHT
para captar glucosa, así que su citotoxicidad es un sustituto con fundamento
mecanístico, y **es el mismo cribado del St. Jude de donde sale el conjunto
primario de este paper**. La crítica no es que el dato sea malo, sino qué es:
un punto final de proliferación a concentración única en un organismo sustituto.

**Y un detalle que conviene decir:** los IC50 de captación de [³H]-D-glucosa de
1 minuto sobre nulos Δlmxgt1-3 que Ortiz publica, que son los que usa este paper,
**no están en este blanco de ChEMBL**. Los 792 con curva son SYBR green y los 36
de ovocitos son otros trabajos. Así que la actividad de PfHT1 en ChEMBL está
dominada por un sustituto de proliferación, y los datos de selectividad medidos
directamente que usa este paper hay que sacarlos del artículo, no de ChEMBL.

## Para el manuscrito

La sección que hoy dice, en términos cualitativos, que el blanco está dominado
por una campaña y que **no se tabuló el total**, ya puede dar las cifras: los
porcentajes de arriba son sobre el total completo, no sobre una muestra, y el
13.243 se puede nombrar como lo que es. Se retira esa salvedad.
