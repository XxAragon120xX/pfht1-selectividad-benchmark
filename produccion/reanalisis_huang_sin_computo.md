# Reanalisis de los datos de Huang que ya existian

Fecha: 2026-12-04. **Sin computo nuevo**: usa `resultados/scores_all.csv` y
`vinardo_scores_all.csv`, que ya estaban, mas los atomos pesados calculados de
los SMILES de `th_series.csv`. 56 compuestos de Huang, 51 sin censurar.

Resoluciones leidas de la cabecera de cada PDB (no de memoria):
6M2L 3.70 A, 6M20 2.60 A, 7CRZ 2.30 A, 4ZW9 1.50 A, 6THA 2.40 A.

---

## 1. H1 no es falsa: es CONDICIONAL. Y la condicion es comprobable.

En la fase 1 (Ortiz) la cancelacion del sesgo por tamano fallo y se amplifico.
En la serie de Huang **la cancelacion funciona**:

| conjunto | receptor humano | rho(score PfHT1, HAC) | rho(score humano, HAC) | rho(Delta, HAC) |
|---|---|---|---|---|
| Ortiz | GLUT1 (6THA) | -0.715 | **+0.115** | **-0.827** |
| Huang | GLUT3 (7CRZ) | -0.541 | -0.386 | **+0.078** |
| Huang | GLUT3 (4ZW9) | -0.541 | -0.425 | **+0.124** |

Con vinardo, lo mismo: -0.065, +0.024, -0.025, +0.155.

**La regla que sale de aqui es util y generalizable**: el Delta-score cancela el
sesgo por tamano **solo si las dos cavidades responden al tamano de forma
parecida**. Cuando una lo premia (-0.72) y la otra no (+0.12), la resta no
cancela, aisla. Y eso se puede comprobar antes de confiar en un Delta-score, con
dos correlaciones que cuestan segundos.

Eso convierte un resultado negativo en una **recomendacion operativa**, que es
mucho mas publicable.

### Pero hay un confundido, y las fases 3 y 4 lo resuelven

Ahora mismo Ortiz esta emparejado con GLUT1 y Huang con GLUT3. No se puede
separar "es el quimiotipo" de "es el receptor humano". El diseno que lo separa
ya esta planeado:

| | PfHT1 vs GLUT3 | PfHT1 vs GLUT1 |
|---|---|---|
| Ortiz | **fase 3** | hecho (fase 1) |
| Huang | hecho | **fase 4** |

Completar las dos casillas que faltan cierra el 2x2. **La fase 4 deja de ser
periferica: es la mitad del experimento.**

## 2. El puntaje en la diana humana predice la potencia antipalarica mejor que el de la diana del parasito

Correlacion parcial controlando atomos pesados, n = 51 sin censurar:

| receptor | proteina | resolucion | rho bruto | rho parcial | p |
|---|---|---|---|---|---|
| 6M2L | PfHT1 | 3.70 A | -0.075 | **-0.158** | 0.274 |
| 6M20 | PfHT1 | 2.60 A | +0.347 | **+0.334** | 0.018 |
| 7CRZ | hGLUT3 | 2.30 A | +0.433 | **+0.428** | 0.002 |
| 4ZW9 | hGLUT3 | 1.50 A | +0.398 | **+0.392** | 0.005 |

No es artefacto de tamano: rho(atomos pesados, pEC50) = +0.106, p = 0.46, y las
correlaciones parciales apenas se mueven respecto a las brutas.

## 3. La explicacion mas probable no es biologica, es la calidad del modelo

Ordenados por resolucion, el desempeno sigue a la resolucion:
rho(resolucion, desempeno parcial) = **-0.80** sobre los cuatro receptores
(n = 4, solo indicativo, pero el patron es monotono salvo un cruce).

Lo decisivo es que el contraste tambien ocurre **dentro de PfHT1**: 6M20 a
2.60 A funciona (+0.334, p = 0.018) y 6M2L a 3.70 A no (-0.158, n.s.). Misma
proteina, misma caja, mismo quimiotipo. La diferencia es el modelo.

### Esto toca una decision nuestra, y hay que decirlo

Elegimos **6M2L como receptor primario** (pre-especificacion 4.1) por tres
razones buenas: tiene el inhibidor dual unido, la caja sale de su propio
ligando, y 6M20 tiene el bolsillo cerrado. Aceptamos los 3.7 A a conciencia y lo
declaramos como limitacion.

Estos numeros sugieren que **esa eleccion pudo ser la peor de las dos**, y que
el campo entero la hace por el mismo motivo que nosotros: 6M2L es la estructura
con el inhibidor. Si se confirma, es un aporte practico por si solo.

No cambiamos el desenlace primario: quedo congelado antes y 6M20 ya estaba
planeado como sensibilidad obligatoria (seccion 9.4). Lo que cambia es el peso
que esa sensibilidad va a tener en la discusion.

## 4. Cautelas

1. Estos datos son de **una sola semilla** (42). El efecto es grande, pero hay
   que rehacerlo con tres semillas antes de publicarlo.
2. El EC50 de Huang es **proxy celular**, no inhibicion del transportador.
3. n = 4 receptores para la relacion con la resolucion. Es sugerente, no
   concluyente. Con 6THA (2.40 A) en la fase 4 seran cinco.
4. 7CRZ y 4ZW9 son GLUT3 con C3361 o analogos: sus bolsillos pueden estar
   preorganizados para este quimiotipo, lo que es una explicacion alternativa a
   la resolucion. La fase 3 ayuda, porque mete el quimiotipo de Ortiz en esos
   mismos receptores.
