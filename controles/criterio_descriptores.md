# Criterio de lectura del panel ampliado de descriptores

**Congelado el 17 dic 2026, ANTES de calcular ningun descriptor nuevo y antes de mirar
ninguna correlacion derivada de ellos.** Se commitea Y SE EMPUJA antes de ejecutar, junto
con `criterio_consenso.md`.

**Condicion de orden respecto al plan original.** Este analisis no estaba en la
preespecificacion de diciembre: es una ampliacion decidida el 17 dic 2026, despues de
conocer el desenlace primario. Por tanto es **post hoc respecto al plan** y asi debe
declararse en el manuscrito, exactamente como se declararon las dos repreparaciones. Lo
que este documento protege es lo otro: que las cantidades y su lectura se fijan antes de
ver los numeros de los descriptores nuevos.

---

## 1. Por que se corre

La tabla de predictores ya muestra que dos descriptores triviales ordenan la selectividad
medida tan bien como el Delta-score, que es uno de los argumentos del trabajo. Un panel
mas amplio contesta la pregunta siguiente, que un revisor hara: si el Delta-score no
aporta nada sobre el tamano, ?aporta algo sobre cualquier propiedad de bulto?

## 2. Que se calcula exactamente

Todo desde los SMILES de `datos/ortiz2015_pfht.csv`, que son entrada y no resultado. Sin
docking y sin tocar `puntajes_canonica.csv`.

Descriptores, con RDKit y version registrada en la salida: recuento de atomos pesados (ya
en el manuscrito), peso molecular, cLogP de Crippen, superficie polar topologica,
enlaces rotables, donadores de puente, aceptores de puente y numero de anillos aromaticos.
**Ocho en total, fijados aqui.** No se anade ninguno despues, y si alguno falla al
calcularse se reporta el fallo en vez de sustituirlo.

Conjunto: los mismos **n = 18** con SI definido.

## 3. Que se lee

Para cada descriptor, rho de Spearman frente a log10 del cociente de selectividad, con
IC95 por bootstrap BCa de 10.000 remuestreos.

**No se lee acierto de signo**, porque para estos descriptores no hay direccion esperada
que se pueda declarar de antemano, y un acierto de signo sin direccion previa no
significa nada.

**Correccion por comparaciones multiples: Holm sobre los ocho p**, fijada aqui y no
elegida despues. Se reportan los p crudos y los corregidos.

La referencia de comparacion es el rho del Delta-score primario, -0.031.

## 4. Ramas de lectura

- **RAMA A — ningun descriptor predice.** Ningun |rho| alcanza 0.50 y ningun p corregido
  baja de 0.05. Lectura: no es que el docking falle y las propiedades simples acierten;
  **en este conjunto no predice nada**. Refuerza el resultado y acota su alcance con
  honestidad: el trabajo no esta diciendo que haya un atajo mejor.

- **RAMA B — algun descriptor supera al Delta-score pero no alcanza umbral.** Se reporta
  cual y cuanto. Refuerza el argumento de que el Delta-score no aporta sobre lo trivial.

- **RAMA C — algun descriptor alcanza |rho| >= 0.50 con p corregido < 0.05.** Lectura:
  **una propiedad de bulto predice la selectividad mejor que el docking.** Es un resultado
  positivo y mas util que el actual, y obliga a reescribir 3.6 y las conclusiones. Con
  n = 18 y ocho pruebas corregidas es poco probable; se fija igual.

- **RAMA D — el recuento de atomos pesados sigue siendo el mejor del panel.** Se declara,
  porque conecta con el mecanismo de 3.6: el Delta-score arrastra tamano.

A, B y C son excluyentes. D se suma si ocurre.

## 5. Que NO decide este control

No dice nada sobre modelos multivariantes ni sobre combinaciones de descriptores:
**ajustar un modelo con ocho variables y n = 18 sobreajusta**, y cualquier resultado asi
seria ruido. Si alguien quiere hacerlo despues, es otro estudio con su propia validacion.
Tampoco cubre descriptores dependientes de conformacion, que volverian a depender de la
preparacion y por tanto de la fragilidad de 3.8.

## 6. Cifra de resumen

Los ocho rho con su IC95 y su p corregido, en una sola tabla, con el rho del Delta-score
en la misma columna para comparar.
