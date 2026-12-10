# Resultado de la fase 1: el desenlace primario

Fecha: 2026-12-02. Pre-especificacion 1.1, desenlace 6.0.
126 corridas: 21 ligandos de Ortiz x 2 receptores (6M2L, 6THA) x vina x 3 semillas.

> **Correccion del 2026-12-10 — leer antes que nada.** Este documento es el
> registro fechado de la fase 1 (2 dic) y se conserva como tal. Las cifras de
> abajo son anteriores a dos cambios posteriores, asi que **las que mandan son
> las de `RESUMEN.md`**, resumidas aqui:
>
> 1. **Intercambio de las filas 5 y 6 de Ortiz** (verificado por InChIKey contra
>    ChEMBL, aplicado sin redockear el 10 dic).
> 2. **Todos los IC se recalcularon con un solo metodo**: BCa, 10.000
>    remuestreos, semilla 1, `scipy.stats.bootstrap`. Los IC que aparecen abajo
>    salieron de una implementacion que no se pudo reproducir.
>
> | cifra | abajo (vieja) | vigente |
> |---|---|---|
> | rho(Delta, log10 SI) | -0.039, IC [-0.459, +0.421] | **-0.031**, p 0.903, IC **[-0.433, +0.434]** |
> | acierto de signo | 8/18 | 8/18 (sin cambio), binomial p 0.815, Wilson [24.6 %, 66.3 %] |
> | secundario, -puntaje(6M2L) vs pIC50 PfHT | -0.008, p 0.974 | **-0.045**, p 0.858 |
> | control, atomos pesados vs log10 SI | -0.017, IC [-0.531, +0.457] | **-0.026**, p 0.918, IC **[-0.486, +0.513]** |
> | control, peso molecular vs log10 SI | +0.134, IC [-0.394, +0.553] | **+0.132**, p 0.601, IC **[-0.366, +0.580]** |
> | sensibilidad, sin la fila 9 | -0.018, 7/17 | **-0.009**, 7/17 |
> | rho(Delta, atomos pesados), n=18 | -0.827 | -0.827 (sin cambio) |
>
> No cambia ninguna conclusion: el desenlace primario sigue siendo nulo, H2 y H3
> siguen rechazadas, y el sesgo por tamano del Delta sigue siendo -0.83. Las
> demas filas de las tablas de abajo (sesgo por receptor, subconjuntos sin las
> filas 5 y 6, ruido entre semillas) no se mueven con el intercambio.

## Desenlace primario

**rho(Delta-score, log10 SI) = -0.039   p = 0.877   IC95 bootstrap [-0.459, +0.421]**

n = 18, con 9 selectivos a PfHT1 y 9 anti-selectivos.
Delta-score = puntaje(PfHT1) - puntaje(GLUT1); un metodo que funcione da rho
**negativo**. El valor obtenido es indistinguible de cero.

**Acierto de signo: 8/18 = 44 %**, p = 0.815, IC95 Wilson [24.6 %, 66.3 %].
El umbral pre-especificado era 13/18 (72 %). Esta **por debajo del azar**.

Potencia (secundario): rho(-puntaje PfHT1, pIC50 de PfHT) = -0.008, p = 0.974.
El docking tampoco ordena la potencia sobre el transportador medido directamente.

## H1 fallo, y de la forma mas informativa posible

La hipotesis era que el sesgo por tamano se cancela al restar dos sitios
homologos: se predijo |rho(Delta-score, atomos pesados)| < 0.2.

| | rho con atomos pesados |
|---|---|
| puntaje absoluto en PfHT1 (6M2L) | -0.715 |
| puntaje absoluto en GLUT1 (6THA) | +0.115 |
| **Delta-score** | **-0.827**  IC95 [-0.912, -0.612] |

**El sesgo no se cancela: se amplifica.** El Delta-score correlaciona con el
tamano molecular mas fuerte que cualquiera de los dos puntajes de los que sale.

El mecanismo es claro. La caja de PfHT1 abarca el sitio ortosterico y el
alosterico, es una cavidad grande, y premia el tamano (rho = -0.72). La de
GLUT1 no lo premia (rho = +0.12). Al restar dos respuestas distintas al tamano,
la diferencia no se cancela: **aisla la tendencia de tamano de PfHT1**.

## El resultado en una frase

El Delta-score lleva casi toda la senal de tamano (rho = -0.83) y casi ninguna
de la selectividad (rho = -0.04). Y el tamano, por si mismo, tampoco predice la
selectividad (rho = -0.02 con log10 SI). Es decir: **el metodo mide algo real
pero irrelevante**. En la practica declararia selectiva a PfHT1 a toda molecula
grande.

## Linea base de descriptores (control nulo, 6.10)

| | rho con log10(SI) | p | IC95 |
|---|---|---|---|
| atomos pesados | -0.017 | 0.948 | [-0.531, +0.457] |
| peso molecular | +0.134 | 0.595 | [-0.394, +0.553] |
| **Delta-score** | **-0.039** | 0.877 | [-0.459, +0.421] |

Ningun descriptor trivial predice la selectividad tampoco. Esto es importante y
hay que decirlo: **el fallo del docking no se debe a que la tarea sea facil y la
hayamos hecho mal**. La tarea es dificil para todo lo probado. El metodo basado
en estructura, con dos cristales y horas de computo, no supera a un descriptor
que se calcula en un milisegundo; pero ninguno de los dos funciona.

## Sensibilidad: el resultado no se mueve

| subconjunto | n | rho | acierto de signo |
|---|---|---|---|
| todos (primario) | 18 | -0.039 | 8/18 |
| sin 5 y 6 (codigos transpuestos) | 16 | +0.049 | 6/16 |
| sin 9 (piperazina basica) | 17 | -0.018 | 7/17 |
| sin 5, 6 y 9 | 15 | +0.059 | 5/15 |
| solo serie quinolina (11-15) | 4 | +0.200 | 1/4 |
| solo serie bencimidazol (16-21) | 5 | +0.400 | 2/5 |

Ningun subconjunto se acerca al umbral. Las dos series congenericas tienen n
demasiado pequeno para concluir por separado, y se reportan solo como
descriptivas.

## Ruido entre semillas

| receptor | DE media | mediana | maxima |
|---|---|---|---|
| 6M2L | 0.019 | 0.013 | 0.056 |
| 6THA | 0.089 | 0.027 | **0.948** |

Los ligandos de Ortiz son mucho mas rigidos que C3361 y el ruido es pequeno,
salvo un caso: **ORT21 (Amb6343340) varia 0.95 kcal/mol entre semillas en
GLUT1**, y es ademas el valor atipico del panel b (Delta = -3.92). La
pre-especificacion prohibe excluirlo por atipico (seccion 10), asi que se
reporta tal cual y se senala su inestabilidad.

## Lo que NO se puede concluir

Con n = 18 el rho minimo detectable es 0.47. El intervalo de confianza
[-0.46, +0.42] abarca casi todo el rango plausible. Por lo tanto:

> **Este resultado significa que no hay un efecto fuerte. No significa que no
> haya efecto.**

Esa frase va en Limitaciones tal cual, como quedo escrito en la
pre-especificacion antes de ver ningun numero.

## Aclaracion de una inconsistencia de la pre-especificacion 1.1

La seccion 2 enuncia H2 como "rho >= 0.5", pero la seccion 6.0 define
Delta-score = puntaje(PfHT1) - puntaje(GLUT1), con lo cual un metodo que
funcione da rho **negativo**. El signo estaba mal escrito; la hipotesis
sustantiva (que el metodo funcione) no cambia. Se evaluo |rho| en la direccion
que exige el convenio de signo. Queda registrado como aclaracion, no como
desviacion de contenido.

## Que sigue

1. Fase 2 (vinardo) y fase 3 (receptores secundarios) para ver si el resultado
   depende de la funcion o del receptor.
2. Fase 4 (Huang en 6THA).
3. GNINA: la pregunta que queda abierta es si una funcion aprendida hace algo
   distinto donde la fisica falla.
4. El resultado de hoy encaja con el control de redocking: si la pose en GLUT1
   no se puede auditar y la de hGLUT3 esta a 9 A de la cristalografica, no
   sorprende que una diferencia de puntajes entre PfHT1 y GLUT1 no signifique
   nada.
