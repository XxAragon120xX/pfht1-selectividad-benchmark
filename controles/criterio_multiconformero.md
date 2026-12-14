# Criterio de lectura: acoplamiento multiconformero

**Congelado antes de generar ningun confomero y antes de leer ningun puntaje.**
Commitear Y EMPUJAR este archivo antes de lanzar `produccion/run_multiconformero.py`.
Un commit sin empujar no tiene sello de tercero: esa leccion ya se pago con
`1a90830` (criterio del test de geometria).

## 1. Por que

Las secciones 3.8 y 3.9 del manuscrito establecen que repreparar el mismo ligando
desde otro confomero de partida mueve el Delta mucho mas que la semilla de docking
(mediana 0.16-0.47 frente a 0.03-0.04 kcal/mol; invierte el signo en cuatro o cinco
de los 18) y que la fiabilidad del Delta tal como lo mide el paper es 0.871. La
explicacion mecanica es que Vina trata anillos y amidas como rigidos, asi que el
generador de confomeros fija esa geometria antes de que empiece la busqueda, y
promediar semillas no la toca.

El remedio obvio, y el unico que este paper puede ofrecer sin cambiar de programa,
es **acoplar varios confomeros por ligando**. Esta corrida mide si ese remedio
(a) recupera senal de selectividad y (b) estabiliza el Delta. Las dos preguntas se
responden por separado y **ninguna de las dos respuesta se elige despues de verla**.

## 2. Diseno

21 ligandos de Ortiz x **10 confomeros ETKDGv3** (semilla unica 2026,
`EmbedMultipleConfs`, cada uno minimizado con MMFF94 y UFF de respaldo) x 2
receptores del par primario (6M2L, 6THA) x **1 semilla de docking** (s=1) =
**420 corridas**. Vina, exhaustividad 16, 9 modos, receptores de
`docking_local/receptors/` (trampa 26). Todo lo demas identico a produccion.

Una sola semilla de docking es deliberado: 3.8 ya establecio que la semilla es el
termino pequeno, y el presupuesto se gasta en confomeros, que es el termino grande.

## 3. Regla de agregacion, fijada aqui

- **Primaria: mejor de los 10** (`min` del puntaje de modo 1 sobre los 10
  confomeros) por receptor, y luego `Delta_best10 = best(6M2L) - best(6THA)`.
  Es lo que hace en la practica quien acopla un ensamble.
- **Secundaria: media de los 10** por receptor, y luego la resta.
- No se reportara una tercera regla elegida despues de ver los numeros.

## 4. Ramas

Desenlace primario: rho de Spearman entre `Delta_best10` y log10(SI), n = 18,
IC95 BCa, 10.000 remuestreos, semilla 1, y acierto de signo.

- **RAMA A — el remedio funciona.** rho <= -0.5 **y** signo >= 13/18, los dos
  umbrales pre-especificados del plan original. Entonces el acoplamiento
  multiconformero recupera la prediccion de selectividad donde el confomero unico
  falla, y eso es un hallazgo positivo y accionable: cambia Abstract,
  Conclusiones y la segunda recomendacion. Se declarara que es un analisis
  **post hoc respecto del plan original** y que un solo blanco no lo generaliza.
- **RAMA B — estabiliza sin crear senal.** El primario sigue nulo (no se cumple A)
  **y** la dispersion baja materialmente segun 5. Lectura: el nulo del paper **no
  es un artefacto de la preparacion**, porque sobrevive a la correccion que
  elimina la mayor parte de esa varianza. Refuerza 3.9 y la recomendacion pasa a
  ser "acople varios confomeros, pero no espere que eso rescate una diferencia de
  puntajes".
- **RAMA C — no cambia nada.** Primario nulo y la dispersion no baja. La cantidad
  es irreparable para este blanco con esta familia de funciones, y la
  recomendacion se endurece.
- **RAMA D — aparece senal del signo equivocado.** |rho| >= 0.5 con rho **positivo**.
  Se reporta tal cual, sin llamarlo remedio, y se declara que la direccion es la
  contraria a la que exigiria un metodo que funciona.

Si se cumplen A y D a la vez es imposible por construccion. Si no se cumple
ninguna de las cuatro (|rho| < 0.5 con dispersion ambigua), manda **RAMA C**.

## 5. Medida de la dispersion, y su umbral

Dos lecturas, las dos fijadas aqui:

1. **Mitades disjuntas.** Los 10 confomeros se parten en dos mitades de 5 por
   indice par/impar (no por sorteo, para que sea reproducible). Se calcula
   `Delta_best5` en cada mitad y se cuenta en cuantos de los 18 cambia el signo.
   **Umbral: <= 2 de 18 = bajo materialmente**, frente a los 4-5 de 18 entre
   confomeros unicos. 3 de 18 es ambiguo y cuenta como no bajar.
2. **Magnitud.** Mediana sobre los 18 de |Delta_best5(par) - Delta_best5(impar)|,
   contra la mediana de |Delta_42 - Delta_2024| y |Delta_42 - Delta_7| ya
   publicadas (0.469 y 0.164). **Umbral: reduccion >= 50 % frente a la menor de
   las dos (o sea mediana <= 0.082)**.

**Conservadurismo declarado aqui, antes de correr nada.** Las mitades miden la
estabilidad de un protocolo de *mejor de 5*, no la del *mejor de 10* que usa la
regla primaria, que por construccion es mas estable. El umbral es por tanto mas
exigente de lo necesario y sesga **en contra** de declarar que la dispersion baja.
Se deja asi a proposito y se escribe antes de ver ningun numero.

"Baja materialmente" exige **las dos**. Si solo se cumple una, se declara
reduccion parcial y manda la rama C para la recomendacion, pero se reporta la
cifra.

## 6. Guardias obligatorias antes de calcular

- Asertar **420 filas** en el CSV y **cero fallos**, como en las tres
  preparaciones anteriores (trampa 12: todo script que arme un conjunto asierta su n).
- Asertar **n = 18** en el analisis, y que son los mismos 18 con SI definido.
- Asertar que los 10 confomeros de cada ligando son **distintos**: RMSD minimo
  entre pares > 0.1 A tras alineamiento, por ligando. Un `EmbedMultipleConfs` que
  devuelva copias invalidaria el experimento entero y lo haria en silencio.
- Receptores de `docking_local/receptors/`, nunca de `ortiz_prep/` (trampa 26).
- Correr desde la raiz `PfHT1_paper` (trampa 9) y en el Python de Windows, que es
  el unico con rdkit (trampa 8).

## 7. Lo que este control NO decide

- No generaliza a otros blancos ni a otros programas. Para eso hace falta el
  benchmark publico (CASF o DUD-E), que es otro trabajo.
- No convierte el estudio en prospectivo ni en un registered report.
- No toca el desenlace primario pre-especificado del paper, que se reporta
  siempre con la preparacion 42. Esto es un control adicional, no un reemplazo.
