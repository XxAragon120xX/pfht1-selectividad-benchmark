# Criterio de lectura del experimento de repreparación

**Congelado el 2026-12-11, mientras corrían las 126 corridas y antes de leer
ningún puntaje de la repreparación.** El CSV `produccion/puntajes_reprep2024.csv`
no existía cuando se escribió este archivo (las corridas de 6M2L habían
terminado en disco, pero no se abrió ninguna salida ni se corrió ningún
análisis). Mismo procedimiento que `criterio_exhaustividad.md`: las ramas se
fijan antes, y después solo se aplican.

## Qué se mide

Repreparar los 21 compuestos de Ortiz desde un confórmero independiente
(ETKDGv3 semilla 2024 en vez de 42; todo lo demás idéntico a producción) y
redockear el par primario 6M2L / 6THA, Vina, exhaustividad 16, semillas de
docking 1/2/3. 126 corridas. `produccion/run_repreparacion.py`.

Origen: al repreparar tres compuestos (sección 3.8) los puntajes se movieron
hasta 1.2 kcal/mol y el signo de Delta cambió en dos de los tres, mientras que
las semillas dentro de una preparación coinciden a 0.01-0.08. Tres compuestos
no son una muestra y no se eligieron para esto.

## Las tres cantidades que se leen, en este orden

1. **El rho primario sobre el conjunto repreparado.** Es la cifra que le
   importa al lector: si el nulo del paper sobrevive a cambiar el confórmero de
   partida. `scripts/analisis_primario.py produccion\puntajes_reprep2024.csv`.
2. **La magnitud de la varianza de preparación**: mediana y máximo de
   |Delta_42 - Delta_2024| por compuesto, al lado de la dispersión entre
   semillas de docking que ya reporta la Tabla 12.
3. **Los cambios de signo de Delta, contra lo que predice el ruido de semilla
   solo.** Contar los cambios sin ese contraste no dice nada: un compuesto con
   |Delta| cercano a cero cambia de signo con cualquier ruido. El contraste está
   especificado abajo y se calcula con `scripts/reprep_nulo.py`.

## La hipótesis nula de los cambios de signo

Si repreparar no añadiera nada más allá del ruido que ya hay entre semillas,
la diferencia entre los dos Delta (cada uno media de 3 semillas) se
distribuiría, por compuesto, con desviación

    sd_nula(lig) = sqrt(2) * sqrt( sd_6M2L(lig)^2/3 + sd_6THA(lig)^2/3 )

con las sd entre semillas tomadas de `produccion/puntajes_largo.csv`. Se
simulan 10.000 réplicas (semilla 1) de Delta_2024 = Delta_42 + N(0, sd_nula) y
se cuenta en cada réplica cuántos de los 18 cambian el signo de Delta. Eso da
la distribución nula del número de cambios, su mediana y su percentil 95, y un
p de una cola para el número observado.

## Las ramas

**RAMA A — la preparación no añade nada.** Observados <= percentil 95 de la
nula **y** mediana de |diferencia| <= 2 veces la mediana de la dispersión
entre semillas. Lectura: el hallazgo de los tres compuestos era anecdótico.
**La sección 3.8 y la limitación correspondiente hay que ablandarlas**, y
decir que al escalar a los 18 la varianza de preparación no se distingue de la
de semilla.

**RAMA B — la preparación añade varianza, como en los tres.** Observados >
percentil 95 de la nula **o** mediana de |diferencia| > 2 veces la de semilla.
Lectura: el hallazgo se confirma a escala del conjunto. Se reporta el número de
compuestos afectados, la mediana y el máximo, y la razón frente al ruido de
semilla. **La sección 3.8 pasa de tres casos a los 18 y deja de decir "no
podemos decir a cuántos afecta".**

**RAMA C — el nulo del paper depende de la preparación.** El rho del conjunto
repreparado alcanza |rho| >= 0.5 **o** el acierto de signo llega a 13/18, los
dos umbrales pre-especificados. Lectura: esto manda sobre todo lo demás. No
convierte el paper en positivo, porque el resultado pre-especificado sigue
siendo el de producción, pero **obliga a reportar que el desenlace depende de
una decisión de preparación arbitraria**, y eso es un resultado más fuerte, no
más débil, que el nulo actual. Se reporta con las dos cifras a la vista, como
se hizo con la corrección de las filas 5 y 6.

**RAMA D — los cambios se concentran donde Delta ya era casi cero.** Si los
compuestos que cambian de signo son los de |Delta_42| más pequeño (se
comprueba con el rho entre |Delta_42| y la indicadora de cambio, y mirando la
posición de los que cambian en el orden de |Delta_42|), el conteo crudo no es
evidencia de varianza extra y hay que decirlo explícitamente: lo que decide es
la rama A o B por magnitud, no el conteo.

Las ramas A/B y C/D no se excluyen: se leen las tres cantidades y se declara
cada una.

## Lo que este experimento NO cierra

Una sola repreparación más. Dos confórmeros no dan una desviación estándar de
la preparación, dan una diferencia. Cuantificarla de verdad pediría varias
semillas de confórmero por compuesto. Y cambia el confórmero de partida, no el
protocolo: la protonación, el método de minimización y el generador siguen
siendo los mismos, así que esto acota una fuente de varianza, no todas.

---

## Adenda: la tercera preparación (congelada el 2026-12-11, antes de correrla)

La segunda preparación (semilla 2024) dio RAMA B, RAMA D, y RAMA C no se cumple. Y dio
además un resultado **post hoc, fuera de este criterio**: el sesgo por tamaño se mueve
mucho (rho(Delta, HAC) de −0.796 a −0.173; el bootstrap pareado 6M2L frente a 6THA de
p<0.0001 a p 0.338). Con dos preparaciones eso es una diferencia, no una dispersión.

La tercera preparación (semilla de confórmero 7, `run_repreparacion.py 7`, mismas 126
corridas) se lee así, y esto se fija **antes** de correrla:

**Para el desenlace primario**, los mismos umbrales pre-especificados de siempre:
|rho| >= 0.5 o acierto de signo >= 13/18. Si ninguna de las tres preparaciones los
alcanza, el nulo es robusto a la preparación y así se reporta. Se dan las tres cifras a
la vista, nunca una sola.

**Para el diagnóstico de tamaño de la sección 3.6**, que es lo que esto viene a decidir,
se cuenta en cuántas de las tres preparaciones el bootstrap pareado de 6M2L frente a
6THA da p < 0.05:

- **3 de 3** → el diagnóstico aguanta. La preparación 2024 era el caso raro. 3.6 se
  mantiene y se le añade la dispersión como dato de reproducibilidad.
- **2 de 3** → el diagnóstico aguanta **con reserva explícita**. Se matiza 3.6 diciendo
  que una de tres preparaciones no lo reproduce, y la recomendación de las Conclusiones
  pasa a exigir que el test se corra sobre preparaciones independientes.
- **1 de 3**, o sea solo producción → **el hallazgo es específico de una preparación.**
  3.6 se reescribe, la frase del Abstract sobre el diagnóstico de dos correlaciones se
  cae, y el diagnóstico pasa de contribución a ejemplo de por qué un resultado de este
  tipo no es fiable con una sola preparación.
- **0 de 3** no puede ocurrir: producción ya dio p<0.0001.

**La cifra que se reporta como resumen** es el rango de rho(Delta, HAC) entre las tres
preparaciones. Es la medida directa de cuánto depende de una decisión que nadie reporta.

Nada de esto cambia el desenlace primario del paper, que sigue siendo el de producción.
