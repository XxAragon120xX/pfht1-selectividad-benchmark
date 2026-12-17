# Apendice al criterio de consenso: las ramas no cubrian el desenlace

**Escrito el 17 dic 2026, DESPUES de ejecutar el analisis y de ver los numeros.** Se
declara asi de entrada. No se modifica `criterio_consenso.md`: aquel queda como se
congelo y se empujo en `9947773`, con su error incluido, y este apendice dice lo que
paso.

---

## 1. Que fallo

`criterio_consenso.md` seccion 4 define cuatro ramas:

- A exige `|rho| < 0.20` y acierto `< 13/18`.
- B exige que el consenso **supere** a la mejor combinacion individual en rho o en
  acierto de signo.
- C exige alcanzar un umbral preespecificado.
- D exige que el consenso sea **peor que la peor** combinacion individual.

El resultado fue `rho = +0.250`, IC95 BCa `[-0.377, +0.692]`, acierto `8/18`. Frente a la
mejor combinacion individual (`rho = -0.110`, acierto `10/18`) y a la peor
(`rho = +0.288`, acierto `7/18`).

Ese desenlace **no cumple ninguna de las cuatro**: `|rho| = 0.250` pasa del corte de A, no
hay mejora sobre la mejor como pide B, no se alcanza umbral como pide C, y no es peor que
la peor como pide D. Queda en un hueco que la redaccion no previo.

## 2. De donde viene el error

El corte de `|rho| < 0.20` de la Rama A se fijo sin referirlo al ancho del intervalo que
este diseno puede producir con n = 18. El IC95 del consenso mide 1.07 unidades de rho: un
punto estimado de 0.250 dentro de un intervalo asi es indistinguible de cero, pero el
corte numerico lo expulsa de la rama que describe exactamente esa situacion. El corte
debio escribirse sobre el intervalo, no sobre el punto.

## 3. Lectura que se adopta

**La del fondo de la Rama A: el consenso tampoco predice.** El IC95 contiene el cero con
holgura por los dos lados, el acierto de signo es `8/18`, identico al del desenlace
primario, y ningun umbral preespecificado se alcanza. La objecion de que el campo usa
consenso y no corridas sueltas queda contestada: promediar las doce combinaciones no
recupera senal.

**Lo que NO se afirma.** El punto estimado es positivo, es decir de signo contrario a la
premisa, y el acierto baja de 10/18 a 8/18 respecto a la mejor combinacion individual.
Con un intervalo de esa anchura **eso no se interpreta**: no se declara que el consenso
empeore, solo que no mejora. Cualquier lectura mas fuerte seria leer ruido.

## 4. Consecuencia para el manuscrito

Una frase en 3.3, junto a las doce combinaciones, con el rho del consenso, su IC95 y su
acierto de signo, y la mencion de que el analisis es **post hoc respecto al plan de
diciembre** y que su criterio de lectura resulto incompleto, con remision a este
apendice. No lleva tabla propia.

## 5. Para la proxima vez

Un criterio que fija cortes sobre puntos estimados debe fijarlos tambien, o en su lugar,
sobre la posicion del intervalo. En un diseno donde el IC95 de rho mide una unidad
entera, un corte de 0.20 sobre el punto no separa nada.
