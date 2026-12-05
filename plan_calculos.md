# Plan de calculos: benchmark de selectividad PfHT1 vs GLUT1

Fecha: 2026-12-02

Pregunta central: **¿puede el docking, el rescoring con ML o el MM-GBSA
predecir la selectividad medida PfHT1 / GLUT1?**
Hipotesis mecanistica a probar: los errores sistematicos de las funciones de
puntuacion (sobre todo el sesgo por tamano) deberian cancelarse al restar dos
sitios homologos, asi que el Delta-score podria predecir selectividad aunque el
puntaje absoluto no prediga potencia.

Nota de encuadre: el diseno pareado ya existe para 5-HT2A/5-HT2B (benchmark
auditado, 2026). Se cita como precedente metodologico. Lo nuevo aqui es el par
PfHT1/GLUT1 (29% de identidad, ortologos lejanos, frente a subtipos casi
identicos) y que es el par donde se hacen afirmaciones de selectividad sin
validar.

---

## BLOQUE 0 — Pre-especificacion (sin computo, pero va primero)

**0.1** Documento fechado con: endpoint, umbrales de activo/inactivo, trato de
los censurados y de los NI, definicion de Delta-score y de log(SI), metricas
primarias y secundarias, y criterios de exclusion. Se congela antes de correr.
Sin esto el articulo pierde la mitad de su valor.

---

## BLOQUE 1 — Receptores

| # | Calculo | Donde | Costo |
|---|---|---|---|
| 1.1 | Descargar y preparar **6THA (hGLUT1)**; protonacion a pH 7.4, mismo protocolo que los otros cuatro | PC | minutos |
| 1.2 | Mantener 6M2L y 6M20 (PfHT1) ya preparados | — | — |
| 1.3 | Mantener 7CRZ y 4ZW9 (hGLUT3) como receptores secundarios | — | — |
| 1.4 | **Superposicion estructural** de 6THA sobre 6M2L y transferencia del centro de caja por la matriz de alineamiento | PC | minutos |
| 1.5 | Verificacion de la caja de 6THA: listar residuos a <7 A del centro y comprobar que son los equivalentes de ASN311, TRP436, GLN306, PHE40 | PC | minutos |
| 1.6 | Definir una **segunda caja que cubra todo el canal** en los tres receptores, para el riesgo de que los quimiotipos no-azucar se unan en otro sitio | PC | minutos |

Por que 6THA y no hGLUT3: Ortiz midio la selectividad contra **GLUT1**, no
contra GLUT3. Usar GLUT1 de verdad elimina la limitacion del proxy y ademas
deja la comparacion contra Owoloye 2022 en la misma estructura que ellos usaron.

## BLOQUE 2 — Ligandos

| # | Calculo | Donde | Costo |
|---|---|---|---|
| 2.1 | Preparar los **21 de Ortiz**: SMILES -> protonacion pH 7.4 -> 3D -> pdbqt, mismo protocolo que la serie de Huang | PC | minutos |
| 2.2 | Verificar estados de protonacion y tautomeros de los ionizables del conjunto de Ortiz | PC | minutos |
| 2.3 | Reutilizar los 57 de Huang ya preparados | — | — |

Total de ligandos: 78 (21 Ortiz + 57 Huang), mas C3361.

## BLOQUE 3 — Docking (el nucleo)

| # | Calculo | Donde | Costo |
|---|---|---|---|
| 3.1 | **Controles de redocking**: C3361 en 6M2L y RMSD contra la pose cristalografica; glucosa en 6M20; el ligando cristalografico de 6THA en 6THA | PC | minutos |
| 3.2 | **Vina**: 79 ligandos x 3 receptores x 2 cajas x 3 semillas | PC | ~2 h |
| 3.3 | **Vinardo**: lo mismo | PC | ~2 h |
| 3.4 | Opcional: repetir en hGLUT3 (7CRZ, 4ZW9) para comparar proxy contra GLUT1 real | PC | ~2 h |

Son unas 2800 corridas en total. Con 8 nucleos, media jornada.

El 3.1 no es opcional: sin control de redocking, un revisor no sabe si la
configuracion puede siquiera reproducir una pose conocida, y todo lo demas
queda en el aire. **Ahora mismo falta.**

El 3.2 y 3.3 con **tres semillas** es un cambio importante respecto a lo que
tienes: todo el pipeline actual usa `--seed 42` fijo. Reportar puntaje con
desviacion entre semillas permite decir si una diferencia de 0.5 kcal/mol
significa algo o es ruido de muestreo.

## BLOQUE 4 — Rescoring con GNINA

| # | Calculo | Donde | Costo |
|---|---|---|---|
| 4.1 | Rescoring de las poses de Vina con GNINA (CNNscore y CNNaffinity) | Mendieta, GPU | ~1 h |
| 4.2 | Docking propio con GNINA, no solo rescoring | Mendieta, GPU | pocas horas |

Los scripts ya estan en `por_hacer_gnina_boltz/`. Esto convierte el trabajo en
"fisica contra aprendizaje automatico" en la misma pregunta, que es mas fuerte
que probar solo Vina.

## BLOQUE 5 — MM-GBSA de punto unico sobre las poses

| # | Calculo | Donde | Costo |
|---|---|---|---|
| 5.1 | MM-GBSA de punto unico (igb=2, sin MD) sobre la mejor pose de cada ligando en cada receptor | PC o Mendieta | horas |
| 5.2 | Delta-Delta-G = MM-GBSA(PfHT1) - MM-GBSA(GLUT1) frente a log(SI) medido | — | minutos |

**Esto es clave y es barato.** El MM-GBSA de Owoloye y el Prime-MM/GBSA de
Jiang son de punto unico sobre poses dockeadas, no promediados sobre MD. O sea
que replicar exactamente lo que ellos hicieron no cuesta microsegundos de
simulacion: cuesta horas. Y es la prueba directa de la afirmacion publicada.

## BLOQUE 6 — Metricas (baratas, pero congeladas desde el Bloque 0)

| # | Metrica |
|---|---|
| 6.1 | Potencia: rho de Spearman entre -puntaje y pIC50 de PfHT, por receptor, con IC por bootstrap |
| 6.2 | Correlacion parcial controlando atomos pesados |
| 6.3 | Clasificacion: AUC de activos contra inactivos, incluidos los 3 NI reales |
| 6.4 | **Selectividad (primaria)**: rho entre Delta-score y log10(SI) medido |
| 6.5 | **Acierto de signo**: fraccion de compuestos cuyo Delta-score predice el lado correcto. Es la metrica que mas le importa a alguien que disene farmacos |
| 6.6 | **Prueba de la hipotesis de cancelacion**: rho(Delta-score, atomos pesados). Si el sesgo por tamano se cancela, debe ser ~0, frente a 0.37-0.57 del puntaje absoluto |
| 6.7 | Ordenamiento intra-serie: series congenericas 10-15 y 16-21 por separado |
| 6.8 | Ruido de muestreo: desviacion entre semillas frente al tamano del efecto |
| 6.9 | Sensibilidad: con y sin los compuestos 5 y 6; con y sin censurados; caja de sitio contra caja de canal |

## BLOQUE 7 — Opcional, solo si sobra tiempo

| # | Calculo | Donde |
|---|---|---|
| 7.1 | Boltz-2 u otro co-folding sobre un subconjunto balanceado | Mendieta, GPU |
| 7.2 | MD corta (1 replica, 50 ns) en PfHT1 y en GLUT1 de 3 selectivos y 3 anti-selectivos, con MM-GBSA promediado, para ver si la MD mejora lo que el punto unico no logra | Mendieta |

El 7.2 es el unico que cuesta tiempo de Mendieta de verdad, y es prescindible:
el articulo se sostiene sin el.

---

## Lo que se cae del plan anterior
- Las 3 x 100 ns por sistema de los seis compuestos propios.
- El MM-GBSA promediado sobre replicas.
- La comparacion CGenFF contra OpenFF.
- Las redes de contactos.

Todo eso queda disponible para un segundo articulo sobre parametrizacion de
quimiotipos dificiles, que es un tema legitimo por si solo.

## Riesgo principal, declarado
Los compuestos de Ortiz no son azucares y no se sabe donde se unen. Si el
docking falla, no se podra distinguir entre fallo de la funcion de puntuacion y
caja en el sitio equivocado. Por eso el Bloque 1.6 y el 6.9: se corre con las
dos cajas y se reportan las dos.
