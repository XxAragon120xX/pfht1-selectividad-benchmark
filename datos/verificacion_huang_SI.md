# Verificacion de th_series.csv contra el SI de Huang et al. PNAS 2021

Fecha: 2026-12-01
Fuente: pnas.2017749118.sapp.pdf, Tabla S2 (paginas 38-40 del SI),
"Characterization of in vitro parasite inhibition and cytotoxicity for each compound".
La tabla esta como imagen; se leyo por rasterizado de las tres paginas.

## 1. Valores de EC50

Se cotejaron los 57 compuestos (1a-1i, 2a-2s, 3a-3n, 4a-4j, 5a-5e) en las dos
columnas de EC50 (PfD7 y PfDd2) contra th_series.csv.

Resultado: **coinciden los 57 pares, sin excepcion**.

Censura: la Tabla S2 reporta ">50" en 3D7 para 1a, 1b, 1c, 1d y 5a. El CSV los
marca con cens_3D7=1 y valor 50. Correcto.
5a es ">50" en 3D7 pero 33.4 en Dd2; el CSV lo refleja (cens_Dd2=0).

De ahi sale el n del benchmark: 57 - 5 censurados en 3D7 = **52**, que es el n
usado en validation_stats.csv. Queda confirmado.

La Tabla S2 tambien trae CC50 (HEK293T17 y HepG2) y los controles DHA,
mefloquina y quinina, que no estan en el CSV. Si se quiere un indice de
selectividad celular, el dato esta disponible.

## 2. Asignacion TH-PF01 / TH-PF02 / TH-PF03

La Tabla S2 rotula explicitamente, bajo el codigo del compuesto:

| Codigo SI | Compuesto | EC50 3D7 (uM) | EC50 Dd2 (uM) |
|---|---|---|---|
| 3a (TH-PF01) | quinolin-6-il 2-Cl, ligador (CH2)8 | 0.371 +/- 0.026 | 0.349 +/- 0.003 |
| 1g (TH-PF02) | quinolin-6-il, ligador (CH2)9 | 0.308 +/- 0.004 | 0.298 +/- 0.021 |
| 5b (TH-PF03) | quinolin-6-il, ligador (CH2)8, union en O2 | 0.165 +/- 0.03 | 0.141 +/- 0.002 |

**La asignacion del CSV es correcta.** La nota amarilla del manuscrito
("Verificar valores y asignacion de compuestos contra el articulo original")
queda resuelta.

## 3. Los cinco SMILES de confianza media

Se compararon atomo por atomo contra los dibujos de la columna R2.

| Id | Dibujo del SI | SMILES del CSV | Veredicto |
|---|---|---|---|
| 2f | benzofuran-5-il eter | Oc2ccc3occc3c2 | correcto |
| 2g | benzotiofen-5-il eter | Oc2ccc3sccc3c2 | correcto |
| 2k | isoquinolin-6-il eter | Oc2ccc3cnccc3c2 | correcto |
| 2l | isoquinolin-7-il eter | Oc2ccc3ccncc3c2 | correcto |
| 2n | 5-amino-naftalen-2-il eter (sin N en el anillo) | Nc1cccc2cc(OR)ccc12 | correcto |

2n era el de mayor riesgo porque los vecinos de la serie son quinolinas; el
dibujo confirma que es un naftaleno con NH2 en posicion peri, no una
aminoquinolina. El SMILES del CSV ya era el correcto.

Los cinco pasan de smiles_confidence = media a alta en th_series.csv.

### Consecuencia para el manuscrito
El analisis de sensibilidad "smiles_alta" (n=47) ya no tiene razon de ser:
los 52 compuestos son de confianza alta. Se puede eliminar esa columna de
validation_stats.csv del texto y las tablas, o dejarla como nota al pie
diciendo que se verificaron las estructuras contra el SI y la distincion
desaparecio. Esto simplifica el reporte y quita una fuente de dudas del
revisor.

## 4. Lo que NO se pudo verificar aqui
- C3361 sigue marcado como confianza media. Su estructura
  (3-O-undec-10-enil-D-glucosa) es de Joet 2003, no de la Tabla S2; hay que
  cotejarla contra el texto principal de Huang o contra Joet.
- Isomeria E/Z y tautomeros: no aplica a esta serie (son glucoconjugados sin
  hidrazona). La nota amarilla del isomero E/Z se refiere a los seis
  compuestos de diseno propio, no a esta serie.
- IC50 directo sobre PfHT1: la Tabla S2 no lo trae. Solo existe para
  TH-PF01-03 y esta en el texto principal / otras figuras. Sigue siendo
  correcto declarar el EC50 de parasito como proxy celular.
