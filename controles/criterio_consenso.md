# Criterio de lectura del analisis de consenso entre protocolos

**Congelado el 17 dic 2026, ANTES de calcular ningun consenso y antes de mirar ninguna
cifra derivada de el.** Se commitea Y SE EMPUJA antes de ejecutar, como la exhaustividad
(`criterio_exhaustividad.md`), la repreparacion (`criterio_repreparacion.md`), la
geometria (`criterio_geometria.md`) y la protonacion (`criterio_protonacion.md`). Sin
`PushEvent` anterior a los numeros no hay sello de tercero.

---

## 1. Por que se corre

El manuscrito reporta las doce combinaciones de protocolo **por separado** y las doce
son nulas. Pero en la practica nadie decide con una sola corrida: se usa consenso, es
decir se promedia entre receptores y entre funciones de puntaje con la idea de que el
promedio filtra el ruido de cada protocolo. Un revisor puede decir, con razon, que el
trabajo ha refutado doce protocolos individuales y no la forma en que el campo los usa
de verdad.

Este control cierra esa salida. Es el unico analisis pendiente que puede cambiar la
lectura del desenlace primario sin docking nuevo.

## 2. Que se calcula exactamente

**Fijado aqui y no renegociable despues.** Todo sale de `produccion/puntajes_canonica.csv`,
cuyo SHA-256 esta depositado, sin corridas nuevas.

Las doce combinaciones son las de la tabla de combinaciones del manuscrito: dos funciones
de puntaje (Vina, Vinardo) x dos modelos de PfHT1 (6M2L, 6M20) x tres transportadores
humanos (6THA, 7CRZ, 4ZW9). Para cada combinacion y cada compuesto, el Delta-score es el
que ya usa el trabajo: media de las tres semillas en el receptor de PfHT1 menos media de
las tres semillas en el receptor humano.

- **Consenso primario**: media aritmetica sin pesos de los doce Delta-score, en kcal/mol.
  Se elige la media y no la mediana porque conserva signo y magnitud, y por tanto es
  directamente comparable con el desenlace primario.
- **Consenso secundario, solo como robustez**: media del rango del Delta-score dentro de
  cada combinacion. No tiene signo, asi que de el solo se lee la correlacion.

Conjunto: los mismos **n = 18** compuestos con SI definido del desenlace primario. No se
anade ni se quita ninguno. Convencion de signo sin cambios: un Delta mas negativo predice
selectividad por PfHT1.

## 3. Que se lee

Dos cantidades del consenso primario, las mismas dos del plan original:

1. **rho de Spearman** entre el consenso y log10 del cociente de selectividad, con su
   IC95 por bootstrap BCa de 10.000 remuestreos.
2. **Acierto de signo** sobre 18.

Y una tercera, para situarlas: el **mejor** rho y el **mejor** acierto de signo entre las
doce combinaciones individuales, que ya estan en el manuscrito. El consenso se juzga
contra ellos, no solo contra cero.

Los umbrales de exito son los del plan original y no se tocan: rho <= -0.50, o acierto de
signo >= 13/18.

## 4. Ramas de lectura

- **RAMA A — el consenso tampoco predice.** |rho| < 0.20 y acierto < 13/18. Lectura: la
  practica real del campo tampoco funciona, no solo los protocolos sueltos. **Esto
  refuerza el resultado principal** y cierra la objecion mas previsible. Se reporta en
  3.3 junto a las doce combinaciones, en una frase, sin tabla nueva.

- **RAMA B — mejora pero no llega.** El consenso supera a la mejor combinacion individual
  en rho o en acierto de signo, pero sigue por debajo de los dos umbrales. Lectura: el
  promediado recupera algo de senal, y hay que decirlo con esa misma honestidad. Se
  reporta la mejora en magnitud, no solo que sigue siendo no significativa.

- **RAMA C — el consenso alcanza el umbral.** rho <= -0.50 o acierto >= 13/18. Lectura:
  **el titulo del trabajo deja de ser correcto tal como esta.** La conclusion pasaria a
  ser que el protocolo de una sola corrida no predice pero el consenso si, lo cual es un
  resultado positivo y mas util que el actual. Obligaria a reescribir el resumen, 3.3 y
  las conclusiones, y a declarar este analisis como post hoc respecto al plan de
  diciembre. Es improbable con doce protocolos todos nulos, pero una rama que no se
  escribe antes no es una rama.

- **RAMA D — el consenso es peor que la peor combinacion individual.** Se declara. Seria
  evidencia de que promediar protocolos que miden cosas distintas destruye informacion en
  vez de filtrar ruido, y conecta con el resultado de varianza de preparacion de 3.8.

Las ramas A, B y C son excluyentes. D se suma si ocurre.

## 5. Que NO decide este control

No dice nada sobre otros esquemas de consenso: ponderados por resolucion, por calidad de
redocking, por puntaje, o con seleccion de protocolos. **Cualquiera de esos seria una
decision tomada despues de ver estos numeros**, y se declararia post hoc. Tampoco cubre
consenso entre programas de docking distintos, que exigiria receptores preparados que el
deposito no contiene.

Tampoco rescata la fila de protonacion retirada el 16 dic, ni toca el conjunto de Huang.

## 6. Cifra de resumen

El rho del consenso con su IC95 y su acierto de signo, puestos al lado del mejor rho y el
mejor acierto entre las doce combinaciones individuales, para que el lector vea de un
golpe si promediar cambia algo.
