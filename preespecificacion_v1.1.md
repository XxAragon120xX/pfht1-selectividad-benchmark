# Pre-especificacion del analisis
## Benchmark retrospectivo de prediccion de selectividad PfHT1 / hGLUT1

**Version 1.1 — 2 de diciembre de 2026**

*Cambios respecto a la 1.0, hechos ANTES de ejecutar ningun calculo: se fija
6M2L como receptor primario de PfHT1 con su justificacion y su limitacion de
resolucion (seccion 4); se anade la linea base de descriptores como desenlace
secundario (seccion 6.10); se documenta la decision de protonacion (seccion 5)
y el metodo de alineamiento de GLUT1 (seccion 4).*

Este documento se congela ANTES de ejecutar cualquier calculo de docking,
rescoring o MM-GBSA del estudio. Toda desviacion posterior se registra en la
seccion 11 con su fecha y su motivo, y se reporta en el articulo. El documento
se deposita con los datos y recibe el mismo DOI.

Autor: Daniel Aragon Giraldo. Universidad del Quindio.

---

## 1. Vacio que se aborda

Las afirmaciones de selectividad PfHT1 sobre GLUT humano se hacen de forma
rutinaria a partir de calculos (Jiang et al. 2020 con Prime-MM/GBSA; Owoloye et
al. 2022 con docking de Glide y MM-GBSA contra 6THA) pero **nunca se han
validado contra razones de selectividad medidas**. Este trabajo hace esa
validacion.

Precedente metodologico, que se cita explicitamente: el benchmark pareado
auditado de 5-HT2A/5-HT2B (2026) establecio el diseno de validar Delta-score
contra selectividad experimental pareada. Aquel par son subtipos casi identicos
en el sitio de union; PfHT1 y GLUT1 comparten solo **29% de identidad de
secuencia y 48% de similitud**. Este trabajo cubre el regimen de ortologos
lejanos, que es complementario y no esta cubierto.

## 2. Hipotesis

**H1 (cancelacion de sesgo).** El sesgo por tamano molecular que domina el
puntaje absoluto se cancela en gran medida al restar dos sitios homologos.
*Prediccion*: |rho(Delta-score, atomos pesados)| < 0.2, frente a 0.37-0.57
medido para el puntaje absoluto.
*Falsacion*: |rho| >= 0.3.

**H2 (utilidad para selectividad).** El Delta-score ordena la selectividad
medida.
*Prediccion*: rho(Delta-score, log10 SI) >= 0.5 con IC95 que excluye 0.
*Falsacion*: IC95 que incluye 0.

**H3 (acierto de signo).** El Delta-score asigna el lado correcto de la
selectividad mejor que el azar.
*Prediccion*: acierto >= 13/18 (72%), p < 0.05 binomial de una cola.
*Falsacion*: <= 12/18.

**H4 (disociacion potencia/selectividad).** La prediccion de selectividad puede
funcionar aunque la de potencia absoluta falle; no son la misma capacidad.
Se evalua comparando los resultados de 6.1 y 6.4. Es exploratoria, sin umbral
predefinido.

El estudio **no** se disena para confirmar que estos metodos funcionan. Un
resultado nulo es un resultado publicable y asi se reportara.

## 3. Conjuntos de datos

### 3.1 Conjunto primario de selectividad — Ortiz et al. 2015 (PLoS One 10:e0123598)

Ensayo: inhibicion de captacion de [3H]-D-glucosa por PfHT expresado en
*Leishmania mexicana* nula en sus transportadores endogenos; hGLUT1 en el mismo
ensayo. Es una medida **del transportador**, no de proliferacion del parasito.

- Compuestos totales: 21
- **Con SI definido: n = 18** (se excluyen 10, 14 y 20, sin IC50 medible en PfHT)
- Balance: **9 selectivos a PfHT1 (SI>1) y 9 anti-selectivos (SI<1)**. El nulo
  del acierto de signo es exactamente 50%.
- Rango de log10(SI): de -1.26 a +1.97, es decir **3.23 ordenes de magnitud**
- SI = IC50(hGLUT1) / IC50(PfHT). SI > 1 significa selectivo a PfHT1.

### 3.2 Conjunto de potencia — Huang et al. 2021 (PNAS 118:e2017749118)

- 57 compuestos, EC50 de proliferacion de *P. falciparum* 3D7 y Dd2
- 5 censurados en 3D7 (">50 uM"): 1a, 1b, 1c, 1d, 5a
- **n = 52** para correlaciones de potencia
- Endpoint **proxy celular**, no del transportador. Se declara siempre como tal.
- Verificado contra la Tabla S2 del material suplementario el 1 dic 2026;
  los 57 pares de EC50 coinciden y la asignacion TH-PF01=3a, TH-PF02=1g,
  TH-PF03=5b es correcta.

### 3.3 Conjunto confirmatorio — TH-PF01/02/03

Los tres tienen IC50 de PfHT1 y de hGLUT1 (0.62/111, 0.33/92.3, 1.22/97.3 uM).
Se usan como conjunto confirmatorio separado, **no** se mezclan con el primario,
porque provienen de otro laboratorio y otro ensayo. Los tres son selectivos, asi
que no aportan balance.

### 3.4 Clasificacion de potencia (Ortiz)

- Activos: IC50(PfHT) <= 5 uM -> **n = 11**
- Inactivos: IC50(PfHT) >= 20 uM o sin inhibicion -> **n = 6**
- Zona gris (5-20 uM) excluida de la tarea binaria -> 4 compuestos
- Los 3 sin inhibicion son negativos reales de la misma quimica, no senuelos
  generados por computador.

### 3.5 Reglas de manejo de datos, fijadas aqui

1. Los censurados de Huang entran en clasificacion como inactivos y **se
   excluyen** de las correlaciones.
2. Los "sin inhibicion" de Ortiz entran en clasificacion como inactivos y se
   excluyen de la correlacion de selectividad por tener SI indefinido.
3. Los compuestos **5 y 6 de Ortiz** tienen los codigos TCMDC transpuestos
   respecto a ChEMBL. Se conserva la estructura dibujada en la figura con el
   IC50 de su propia fila, y **todo analisis primario se repite sin ellos**
   (seccion 9).
4. No se excluye ningun compuesto por ser atipico en el puntaje. Los valores
   atipicos se reportan, no se eliminan.

## 4. Receptores y cajas

| Proteina | PDB | Papel |
|---|---|---|
| PfHT1 | **6M2L** | primario; unido a C3361, bolsillo ensanchado |
| PfHT1 | 6M20 | secundario; unido a D-glucosa, bolsillo cerrado |
| hGLUT1 | **6THA** | primario; es contra GLUT1 que Ortiz midio la selectividad |
| hGLUT3 | 7CRZ, 4ZW9 | secundarios; comparacion proxy contra ortologo real |

### 4.1 Eleccion del receptor primario de PfHT1: **6M2L**

Decidido el 2 dic 2026, antes de correr nada. Razones:

1. Es la estructura **unida a C3361**, un inhibidor que ocupa a la vez el sitio
   ortosterico y el alosterico. El conjunto de prueba son inhibidores, no
   sustratos, asi que la conformacion con inhibidor unido es la apropiada.
2. **La caja se deriva de su propio ligando F00**, asi que es la unica
   estructura donde el sitio esta definido por un dato experimental y no por
   transferencia.
3. En 6M20 el bolsillo esta cerrado sobre un azucar. Ya se observo que D01
   sufre tension esterica ahi (128 contactos a <4 A con peor puntaje que en
   6M2L), lo que indica que esa conformacion no acomoda ligandos largos.

**Limitacion aceptada y declarada**: 6M2L esta a **3.7 A de resolucion**,
frente a 2.6 A de 6M20. Dockear en un modelo de 3.7 A es una debilidad real,
las cadenas laterales estan mal definidas. Se asume a conciencia por las tres
razones anteriores, se declara en Limitaciones, y **6M20 se analiza siempre en
paralelo como analisis de sensibilidad** (seccion 9.4). Si los dos receptores
dan conclusiones opuestas, se reporta esa discordancia como resultado, no se
elige el que convenga.

### 4.2 Cajas

- Caja A ("sitio"): 28 A de arista, centrada de modo que cubra el sitio
  ortosterico y el alosterico. Para 6THA el centro se obtiene por
  **superposicion estructural sobre 6M2L y aplicacion de la matriz de
  alineamiento**, no a ojo.
- Caja B ("canal"): cubre todo el canal de translocacion. Es el control del
  riesgo de que los quimiotipos no-azucar se unan fuera del sitio asumido.
- Verificacion obligatoria antes de correr: los residuos a menos de 7 A del
  centro de cada caja deben ser equivalentes estructurales entre PfHT1 y GLUT1.
  Para PfHT1 ya se verifico que la caja A incluye VAL44 y PHE85, del sitio
  alosterico.

### 4.3 Alineamiento de hGLUT1 sobre el marco de PfHT1

6M2L y 6M20 se alinean emparejando numeros de residuo iguales, y 4ZW9 sobre
7CRZ igual, porque en cada par es la misma proteina. **Eso no se puede hacer
con GLUT1 contra PfHT1**: son proteinas distintas, con numeracion distinta y
29% de identidad. Para 6THA se usa:

1. Alineamiento global de secuencia (sustitucion BLOSUM, hueco -11/-1)
2. Kabsch sobre los CA de los residuos alineados
3. Refinamiento iterativo descartando los pares con desviacion mayor, hasta
   converger al nucleo estructural comun
4. Se reporta el RMSD final del nucleo y el numero de CA usados

Script: `ortiz_prep/prep_glut1.py`. **Si el RMSD del nucleo supera 3.5 A, el
alineamiento se considera no fiable y se reporta**, porque entonces la caja
transferida no seria comparable.

## 5. Programas y parametros

- AutoDock Vina 1.2.x, funciones **vina** y **vinardo**
- exhaustiveness = 16, num_modes = 9
- **semillas 1, 2 y 3**; el puntaje de cada ligando es la **media de las tres**,
  y se reporta la desviacion estandar entre semillas
- GNINA v1.3: rescoring de las poses de Vina (CNNscore, CNNaffinity) y docking
  propio
- MM-GBSA de punto unico, igb = 2, sin entropia, sobre la mejor pose
- Todas las versiones exactas se registran al ejecutar

### 5.1 Preparacion de ligandos y decision de protonacion

Protocolo identico al usado para la serie de Huang (`prep_ext.py`): RDKit
ETKDGv3 con semilla 42, optimizacion MMFF con UFF de respaldo, conversion con
obabel y cargas Gasteiger, **sin `-p 7.4`**, es decir, en forma neutra.

Esa eleccion se hizo originalmente para evitar un artefacto de tipo HD en el
N1 de quinolinio, y la serie de Huang no tiene grupos ionizables relevantes a
pH 7.4. **En el conjunto de Ortiz si hay una excepcion**: el compuesto 9
(TCMDC-125281) lleva una N-etilpiperazina que a pH 7.4 estaria protonada. Los
otros 20 no tienen centros basicos fuertes; las sulfonamidas, bencimidazoles y
quinolin-2-aminas son neutras a ese pH.

Se mantiene el protocolo neutro **por consistencia con la serie ya procesada**,
y el compuesto 9 entra en el analisis de sensibilidad (seccion 9.8).

Los 21 ligandos de Ortiz se prepararon el 2 dic 2026; los 21 convergieron con
MMFF, ninguno requirio UFF. Rango de atomos pesados: 20 a 33.

## 6. Desenlaces

### 6.0 Desenlace primario, uno solo

**rho de Spearman entre Delta-score y log10(SI), en el conjunto de 18
compuestos de Ortiz, con la configuracion:**

> receptores 6M2L y 6THA · caja A · funcion vina · media de 3 semillas

donde **Delta-score = score(PfHT1) - score(hGLUT1)**, de modo que un valor mas
negativo indica preferencia predicha por PfHT1.

Todo lo demas es secundario. Esta eleccion se hace aqui, antes de ver ningun
resultado, para que no haya duda de que no se escogio la combinacion favorable.

### 6.1-6.9 Desenlaces secundarios

1. Potencia: rho(-score, pIC50 PfHT) en Ortiz, y rho(-score, pEC50) en Huang
2. Correlacion parcial de lo anterior controlando atomos pesados
3. Clasificacion: AUC de activos contra inactivos, con IC
4. Acierto de signo del Delta-score (H3)
5. **Prueba de H1**: rho(Delta-score, atomos pesados)
6. Lo mismo con vinardo, con 6M20, con la caja B y con hGLUT3
7. Lo mismo con GNINA (CNNaffinity) y con MM-GBSA de punto unico
8. Ordenamiento intra-serie en las dos series congenericas de Ortiz
   (10-15 quinolin-2-amina-6-sulfonamida; 8 y 16-21 bencimidazol-anilida)
9. Conjunto confirmatorio TH-PF01/02/03

### 6.10 Linea base de descriptores (control nulo)

Declarado aqui, antes de correr, precisamente para que no parezca una busqueda
posterior. **No es un QSAR propuesto: es un control nulo.**

Pregunta que responde: ¿son estos datos siquiera aprendibles, y cuanto de lo
que logra el docking lo lograria un descriptor trivial?

- 6.10.1 rho de Spearman entre log10(SI) y descriptores 2D sueltos: logP,
  peso molecular, atomos pesados, TPSA, donadores y aceptores de enlace de
  hidrogeno
- 6.10.2 lo mismo contra pIC50 de PfHT
- 6.10.3 modelo lineal de **como maximo 3 descriptores**, con validacion
  dejando uno fuera y aleatorizacion de y (100 permutaciones)

**Interpretacion fijada de antemano**: se reporta como descriptivo. Con n = 18
incluso el dejar-uno-fuera es optimista y asi se dira. No se propondra el
modelo como herramienta predictiva, no se ajustaran hiperparametros, y no se
probaran mas combinaciones de descriptores que las declaradas.

**Resultado que seria notable**: que un solo descriptor iguale o supere al
Delta-score de las funciones basadas en estructura. Eso se reportaria como
hallazgo principal del control, no como anecdota.

### 6.11 Controles de validez, previos a todo lo demas

- Redocking de C3361 en 6M2L: **RMSD contra la pose cristalografica**
- Redocking de D-glucosa en 6M20
- Redocking del ligando cristalografico de 6THA
- Criterio: si el RMSD de redocking supera 2.5 A, se reporta y se interpreta
  todo lo demas a la luz de ese fallo. **No se ajusta la caja para mejorarlo.**

## 7. Analisis estadistico

- Spearman para todas las correlaciones (no se asume linealidad)
- IC95 por bootstrap BCa con 10.000 remuestreos
- Acierto de signo: prueba binomial de una cola contra 0.5, IC de Wilson
- AUC con IC por bootstrap
- **Multiplicidad**: hay 12 definiciones posibles de Delta-score
  (3 pares de receptores x 2 cajas x 2 funciones). El primario esta fijado en
  6.0. Los secundarios se corrigen por **Holm** dentro de su familia y se
  etiquetan como exploratorios.
- No se hace seleccion de modelo ni ajuste de parametros contra el desenlace.

## 8. Potencia estadistica, declarada de antemano

Con n = 18 y alfa = 0.05 bilateral:

| rho verdadero | potencia |
|---|---|
| 0.4 | 0.37 |
| 0.5 | 0.57 |
| 0.6 | 0.77 |
| 0.7 | 0.92 |
| 0.8 | 0.99 |

- **rho minimo detectable como significativo: 0.47**
- Acierto de signo: se requieren **>= 13/18 (72%)** para p < 0.05

**Consecuencia que se declara en el articulo**: el estudio tiene potencia para
detectar correlaciones fuertes, no moderadas. Un resultado nulo significa
"no hay efecto fuerte", **no** "no hay efecto". Esta frase va en Limitaciones
tal cual.

## 9. Analisis de sensibilidad, todos planeados

1. Con y sin los compuestos 5 y 6 de Ortiz (transposicion de codigos)
2. Con y sin los censurados
3. Caja A contra caja B
4. 6M2L contra 6M20 como representante de PfHT1
5. hGLUT1 real (6THA) contra proxy hGLUT3 (7CRZ, 4ZW9)
6. Media de semillas contra semilla unica, para cuantificar el ruido de muestreo
7. Las dos series congenericas por separado contra el conjunto completo
8. **Compuesto 9 de Ortiz**: con la forma neutra (protocolo) y con la
   N-etilpiperazina protonada, para cuantificar el efecto de la decision de
   protonacion
9. Desenlace primario con y sin el compuesto 9

## 10. Lo que NO se hara

- No se probaran otras definiciones de activo/inactivo hasta ver cual da mejor
  AUC.
- No se cambiara el centro ni el tamano de las cajas despues de ver resultados.
- No se excluiran compuestos por dar puntajes incomodos.
- No se cambiara el desenlace primario.
- No se afirmara actividad de ningun compuesto no ensayado.

## 11. Registro de desviaciones

| Fecha | Version | Cambio | Motivo |
|---|---|---|---|
| 2026-12-02 | 1.0 -> 1.1 | Se fija 6M2L como primario; se anade la linea base de descriptores (6.10); se documenta la protonacion y el alineamiento de GLUT1 | Decisiones tomadas antes de ejecutar ningun calculo |

*A partir de la version 1.1 congelada, toda entrada nueva en esta tabla es una
desviacion real y se reporta en el articulo.*

### Decisiones mantenidas de la 1.0 sin cambio
- Umbrales de clasificacion: activo <= 5 uM, inactivo >= 20 uM o sin inhibicion
- Umbral de H2: rho >= 0.5 con IC95 que excluye 0
- Convenio de signo: Delta-score = score(PfHT1) - score(hGLUT1); mas negativo
  significa preferencia predicha por PfHT1

## 12. Limitaciones declaradas de antemano

1. **Fuga de datos**: los compuestos de Ortiz estan en ChEMBL desde 2010-2015 y
   pudieron estar en el entrenamiento de GNINA y Boltz-2. Irrelevante para Vina
   y Vinardo, que son funciones fisicas. Se declara.
2. **Sitio de union desconocido** para los quimiotipos no-azucar de Ortiz. Si
   el docking falla no se podra distinguir fallo de funcion de puntuacion de
   caja equivocada. Mitigado parcialmente con la caja B.
3. **Resolucion de 6M2L: 3.7 A.** El receptor primario es un modelo de baja
   resolucion con cadenas laterales mal definidas. Se asume a conciencia
   (seccion 4.1) y se contrasta siempre con 6M20 a 2.6 A.
4. **Receptor rigido** y **sin membrana**. PfHT1 y GLUT1 son transportadores de
   la superfamilia MFS que cambian de conformacion durante el transporte; se
   dockea en una sola conformacion de cada uno.
5. **n = 18** en el desenlace primario. Potencia limitada, ya cuantificada.
6. **Dos ensayos distintos** entre el conjunto primario y el confirmatorio;
   por eso no se mezclan.
7. El EC50 de Huang es un **proxy celular** del transportador.

## 13. Ampliaciones previstas

Si se consiguen los datos de Heitmeier 2019 (WU-1) y Kraft 2015/2016
(lopinavir, MMV009085), se incorporaran como **conjunto de prueba
independiente**, nunca al conjunto primario, y se reportaran por separado.
