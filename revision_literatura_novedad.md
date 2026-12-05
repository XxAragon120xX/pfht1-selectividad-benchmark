# Revision de literatura: que se puede afirmar como novedad, y Molina 2018

Fecha: 2026-12-01

## 1. "Primer estudio" NO se puede escribir

Hay al menos cuatro antecedentes de computacion estructural sobre PfHT1, tres
de ellos con el mismo pipeline (docking + MD + MM-GBSA):

| Trabajo | Que hizo | Por que importa |
|---|---|---|
| Jiang et al., Cell 183:258 (2020) | Glide XP + Prime MM-GBSA sobre PfHT1 | Es el propio grupo de la estructura cristalina |
| Adeniyi et al., PLoS One 17:e0268269 (2022) | Cribado de 21.352 compuestos, Glide XP sobre 6M20, MD 100 ns en Desmond/OPLS_2005, MM-GBSA, selectividad vs hGLUT1 (6THA) | **Antecedente directo del pipeline completo** |
| bioRxiv 2024.05.01.592028 | MD de PfHT1 apo vs holo en membrana tipo plasmatica, cambios conformacionales, diseno de novo | MD en membrana, que nosotros no hicimos |
| Front. Phys. (2026), 10.15302/frontphys.2026.011200, "Molecular determinants of orthosteric-allosteric dual inhibition of PfHT1 by computational assessment" | MD + volumen de bolsillo + energetica sobre **los mismos inhibidores duales de Huang** | Es el trabajo mas cercano al nuestro y es reciente. Hay que conseguirlo y citarlo si o si |

Conclusion: toda frase del tipo "primer estudio computacional de PfHT1",
"primera MD de PfHT1" o "primer MM-GBSA sobre PfHT1" es falsa y un revisor la
va a encontrar en una busqueda de treinta segundos.

## 2. Lo que si parece defendible como novedad

Ninguno de los cuatro hace una **evaluacion retrospectiva** de las funciones de
puntuacion contra datos de actividad medidos, con metricas fijadas de antemano.
Todos van en la direccion contraria: usan el pipeline para proponer compuestos.

Redaccion sugerida, que es verificable y no se pasa de la raya:

> "A nuestro entender, este es el primer trabajo que evalua de forma
> retrospectiva el desempeno de funciones de puntuacion de docking y de MM-GBSA
> frente a datos de actividad medidos sobre PfHT1, con metricas definidas antes
> del analisis y control explicito del sesgo por tamano molecular."

Lo que sostiene esa frase: metricas prefijadas, correlacion parcial controlando
por numero de atomos pesados, AUC con intervalos de confianza, replicas de MD,
y sensibilidad al campo de fuerza. Ninguno de los cuatro antecedentes reporta
replicas ni analisis de sensibilidad.

## 3. El punto fuerte: hay una correlacion publicada de R = 0.91 que contradice la nuestra

Adeniyi et al. 2022 reportan una correlacion de Pearson **R = 0.91 (p = 2.2e-9)**
entre la inhibicion de PfHT1 registrada en ChEMBL y los puntajes de docking de
Glide XP sobre 6M20. Nosotros obtenemos rho entre -0.09 y 0.41 segun el
receptor, y AUC entre 0.51 y 0.75.

Segun la descripcion del propio articulo, el grafico se construyo con
"puntajes de docking de 5000 compuestos elegidos al azar" del cribado, frente a
valores de inhibicion de ChEMBL (diana CHEMBL4697, que si es PfHT1: UniProt
O97467). Tres cosas que hay que revisar leyendo el articulo original antes de
escribir una sola palabra:

1. **La biblioteca cribada (21.352 fitoligandos) no es el conjunto de ChEMBL
   (13.243 compuestos).** Si los dos ejes no corresponden a las mismas
   moleculas, no es una correlacion: son dos vectores emparejados, y si ambos
   van ordenados el R alto sale solo.
2. **La estadistica no cierra.** Con n = 5000 y R = 0.91 el valor p seria
   astronomicamente menor que 2.2e-9. Ese numero sugiere otro n, u otra prueba.
3. **El endpoint de ChEMBL para CHEMBL4697 es mayoritariamente actividad sobre
   el parasito**, no inhibicion del transportador: es el mismo problema de
   proxy celular que nosotros declaramos y ellos no mencionan.

Si al leerlo se confirma, el articulo deja de ser "un resultado negativo mas" y
pasa a ser una correccion de una afirmacion publicada. Eso es exactamente el
tipo de aporte que JCIM o Digital Discovery publican. Pero hay que leerlo
primero: lo anterior viene de la descripcion del articulo, no de haberlo leido
entero.

Tono recomendado: no acusar. Mostrar nuestro resultado, senalar que difiere de
lo reportado, y explicar que el diseno del analisis previo no controla ni el
emparejamiento de las moleculas ni el sesgo por tamano. Que el lector concluya.

## 4. Apoyo bibliografico para el control de sesgo por tamano

Kalinowsky et al., ACS Omega (2017), "A Diverse Benchmark Based on 3D Matched
Molecular Pairs for Validating Scoring Functions": documentan que las funciones
de puntuacion suelen correlacionar con el **tamano molecular** antes que con la
afinidad. Es la cita que respalda por que reportamos la correlacion parcial
controlando por atomos pesados y por que medimos rho(-vina, HAC) = 0.37 a 0.57.

## 5. Molina 2018: que es y que puede sostener

**Molina D, Cossio-Perez R, Rocha-Roa C, Pedraza L, Cortes E, Hernandez A,
Gomez-Marin JE. "Protein targets of thiazolidinone derivatives in Toxoplasma
gondii and insights into their binding to ROP18". BMC Genomics 19 (2018).**

Es un estudio **enteramente computacional**, sobre **Toxoplasma gondii**, que
explora in silico sitios activos de varias proteinas del parasito y estima
energia libre de union de tiazolidinonas; concluye proponiendo la quinasa
**ROP18** como diana mas probable.

Lo que SI puede sostener:
- Que el nucleo tiazolidinona tiene actividad antiparasitaria reportada con
  IC50 y buen indice terapeutico (dato experimental que ese articulo cita).
- Que existe un precedente de busqueda computacional de dianas para ese andamio.

Lo que NO puede sostener, bajo ninguna redaccion:
- Nada sobre PfHT1.
- Nada sobre *Plasmodium*.
- Nada sobre union experimentalmente validada: ROP18 es una hipotesis
  computacional del propio articulo, no una diana confirmada.

La nota que ya estaba en el contexto era correcta. Ahora queda con la cita
exacta para poder redactar la frase sin ambiguedad.

## 6. Pendiente de esta revision
- Conseguir y leer el articulo de Front. Phys. 2026 sobre los inhibidores duales.
- Leer el PDF completo de Adeniyi 2022 y localizar la figura de la correlacion.
