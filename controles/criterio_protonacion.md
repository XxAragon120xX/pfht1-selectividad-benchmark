# Criterio de lectura del control de protonacion a pH 7.4

**Congelado el 13 dic 2026, ANTES de generar ninguna estructura protonada y antes de
correr ninguna corrida.** Se commitea Y SE EMPUJA antes de lanzar, como con la
exhaustividad (`criterio_exhaustividad.md`), la repreparacion (`criterio_repreparacion.md`)
y la geometria (`criterio_geometria.md`). Sin `PushEvent` anterior a los numeros no hay
sello de tercero: eso ya se pago una vez con `1a90830`.

---

## 1. Por que se corre

Limitaciones declara que la protonacion se dejo en el estado de entrada, para replicar el
protocolo del trabajo anterior sobre este blanco, y anuncia un analisis de sensibilidad
"planeado". Un analisis marcado como planeado es una peticion de revision mayor. Este
control lo cierra.

## 2. Que compuestos estan en juego, y como se determino

**Determinado ANTES de congelar este criterio, sobre los SMILES de
`datos/ortiz2015_pfht.csv`, que son entrada y no resultado.**

Regla aplicada: se cuenta como ionizable a pH 7.4 todo nitrogeno alifatico basico
(amina primaria, secundaria o terciaria, amidina o guanidina) que NO sea amida,
sulfonamida, nitrilo, anilina ni nitrogeno aromatico; y todo grupo acido con pKa por
debajo de 7.4 (acido carboxilico, tetrazol, fenol acido, sulfonamida NH aril-sustituida).
Las piridinas y las anilinas del conjunto tienen pKa por debajo de 5 y a pH 7.4 estan
neutras, asi que no entran.

**Resultado: UN compuesto de los 21, no tres.**

| id | codigo | grupo | SI | estado a pH 7.4 |
|---|---|---|---|---|
| ORT9 | TCMDC-125281 | N-etilpiperazina, dos aminas alifaticas terciarias | 2.7 | monocation |

Falsos positivos descartados atomo por atomo, y queda escrito para que no se repita el
barrido: en ORT12 y ORT13 el nitrogeno que un SMARTS laxo marca como basico es el
**nitrilo** (grado 1, enlace triple); en ORT1, ORT12 y ORT13 el nitrogeno del anillo de
piperidina es **sulfonamida**, no amina.

**Correccion de contabilidad que este control obliga:** la frase de Limitaciones dice
"three of the 21 Ortiz compounds". Es **uno**. El tres venia contagiado de los **tres
compuestos con estereocentro sin declarar** (ORT10, ORT11, ORT12), que es otra limitacion
y ya esta cerrada con los enantiomeros. Es la trampa 16: una cifra que solo vivia en la
prosa.

ORT9 tiene SI definido, asi que esta dentro de los n = 18 del desenlace primario. Y es
exactamente el compuesto que la Tabla 6 ya aisla en la fila
"Excluding the basic piperazine" (n = 17, rho = -0.009, 7/17).

## 3. Que se corre

Par primario **6M2L / 6THA**, Vina, exhaustividad 16, **3 semillas de docking**, las
mismas tres de produccion. **6 corridas.** Todo lo demas identico a produccion: misma
caja, mismo binario Vina 1.2.5, ETKDG semilla 42, minimizacion MMFF94.

Lo unico que cambia es el estado de protonacion de ORT9:

- **Primario**: Open Babel `-p 7.4`, que es la herramienta que ya esta en la tuberia.
- **Comprobacion de sitio**: el monocation escrito a mano en SMILES, protonando la amina
  mas basica de la piperazina. Si Open Babel protona otro nitrogeno, o protona los dos,
  **se declara y se reporta el de Open Babel**, que es el que un lector reproduciria.
  La discrepancia, si la hay, va escrita en el manuscrito.

Guardia obligatoria antes de calcular (trampa 12): el analisis asierta **n = 18**, que
**solo ORT9** cambia de puntaje, y que los 17 restantes son byte a byte los de produccion.

## 4. Las ramas. Se fijan AHORA, antes de ver ningun puntaje

Se recalcula el desenlace primario, rho(Delta, log10 SI) con n = 18, sustituyendo
unicamente el Delta de ORT9 por el protonado.

- **RAMA A — la protonacion no cambia nada.** |rho_protonado - (-0.031)| <= 0.05 **y**
  el acierto de signo se mantiene en 8/18. Lectura: el estado de protonacion no mueve el
  desenlace. Se escribe **una linea** en 3.4, una fila nueva en la Tabla 6, y la frase de
  Limitaciones pasa de "a sensitivity analysis is planned" a la cifra medida.

- **RAMA B — mueve el compuesto pero no el conjunto.** El Delta de ORT9 se mueve por
  encima de la dispersion entre semillas de produccion de ese mismo compuesto, pero
  |rho_protonado - (-0.031)| < 0.10 y no se cruza ningun umbral pre-fijado. Lectura: hay
  un efecto local, real y declarable, que no alcanza al desenlace. Se reporta el
  desplazamiento del Delta en kcal/mol junto al resultado, no solo el rho.

- **RAMA C — el nulo no sobrevive.** |rho_protonado| >= 0.5 **o** acierto de signo
  >= 13/18, que son los dos umbrales pre-especificados de exito. Lectura: el desenlace
  primario dependeria de una decision de preparacion que el plan no fijo. **Habria que
  reescribir 3.3 y declararlo como hallazgo principal, no como sensibilidad.** Con un
  solo compuesto de 18 esto es muy improbable; se fija igual, porque una rama que no se
  escribe antes no es una rama.

- **RAMA D — cambio de signo.** El Delta de ORT9 invierte su signo. Se cumpla o no
  cualquiera de las anteriores, **se declara**, y se declara junto al resultado de la
  varianza de preparacion de 3.8 y 3.9: seria una **cuarta instancia independiente** de
  la misma fragilidad, despues de la repreparacion 2024, la 7 y los enantiomeros. ORT9
  tiene |Delta| = 0.699 kcal/mol en produccion, por encima de la mediana de 0.602, asi
  que no esta en la zona de decision; un cambio de signo ahi seria mas fuerte que los
  cinco de la repreparacion, concentrados cerca de cero.

Las ramas no son excluyentes. A o B o C describen el conjunto; D se suma si ocurre.

## 5. Que NO decide este control

No dice nada sobre el resto del conjunto: 20 de los 21 compuestos no tienen grupo
ionizable, asi que no hay nada que variar en ellos. **No es un barrido de protonacion
del conjunto**, y el manuscrito no debe presentarlo como tal. Tampoco cubre tautomeros,
que es otra decision de preparacion y sigue sin tocar.

## 6. Cifra de resumen

El desplazamiento de Delta de ORT9 en kcal/mol, y el rho primario recalculado, los dos
junto a la dispersion entre semillas del mismo compuesto, para que el lector compare el
efecto de la protonacion contra el ruido que el estudio ya controla.
