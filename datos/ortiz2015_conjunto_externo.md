# Conjunto externo PfHT1: Ortiz et al. 2015 (PLoS One 10:e0123598)

Fecha: 2026-12-01. Fuente: figuras 2, 4 y 6 del articulo (acceso abierto).
SMILES de los compuestos TCMDC obtenidos de ChEMBL por el codigo de deposito
(documento CHEMBL1157539, la deposicion TCAMS de GSK); los demas transcritos
de los dibujos. Los 21 SMILES pasan por RDKit.

Archivo: ortiz2015_pfht.csv

## Por que este conjunto sirve y el de Huang no alcanzaba

| | Huang 2021 | Ortiz 2015 |
|---|---|---|
| Endpoint | EC50 de parasito (3D7/Dd2) | **IC50 de captacion de [3H]-glucosa via PfHT** |
| Sistema | cultivo de P. falciparum | *L. mexicana* nula en transportadores que expresa PfHT |
| Selectividad | solo 3 compuestos (IC50 hGLUT1) | **GLUT1 medido para los 21** |
| Quimiotipos | uno (glucosa-ligador-arilo) | **cinco o mas, ninguno es un azucar** |
| n util | 52 | 18 con IC50 + 3 sin inhibicion |

Es decir: mide el transportador directamente, no la proliferacion del parasito.
Con esto el benchmark deja de depender de un proxy celular, que es la objecion
mas obvia que haria un revisor de Q1.

## Rango de los datos
- IC50 PfHT: 0.039 a 91 uM (mas de 3 ordenes de magnitud) + 3 compuestos sin inhibicion.
- Selectividad GLUT1/PfHT: 0.12 a 94. Hay compuestos que inhiben **mejor** a GLUT1
  (5, 6, 8, 15, 21 con SI < 0.3), que son los casos duros para una funcion de
  puntuacion: no basta con acertar la potencia, hay que acertar el signo de la
  selectividad.
- Dos mini-series congenericas con el mismo andamio (10-15 quinolin-2-amina
  6-sulfonamida; 8 y 16-21 bencimidazol-anilida), utiles para medir si el docking
  ordena dentro de una serie, que es mas exigente que ordenar entre quimiotipos.

## Discrepancia que hay que declarar: compuestos 5 y 6

La figura 2 y ChEMBL no coinciden en estos dos:

| Fila de la Fig 2 | Codigo impreso | Estructura dibujada | ChEMBL asigna ese SMILES a |
|---|---|---|---|
| 5 | TCMDC-124979 | difenilacetamida-pirazolil-pirimidinona | TCMDC-**124945** (CHEMBL529312) |
| 6 | TCMDC-124945 | acetamidofenil-aminopirimidina-metoxifenilo | TCMDC-**124979** (CHEMBL548422) |

Es una transposicion limpia entre dos filas contiguas. Los otros siete codigos
TCMDC coinciden exactamente entre la figura y ChEMBL, asi que no es un problema
sistematico.

En el CSV se guardo la **estructura dibujada** con el IC50 de su propia fila,
porque estructura y valor vienen de la misma fila de la figura, y se marco la
nota. Recomendacion: correr el benchmark con y sin estos dos compuestos y
reportar que no cambia la conclusion; si cambiara, excluirlos y decirlo.

## Compuestos sin inhibicion (NI)
10 (F052-1406), 14 (F052-1005) y 20 (Amb1268317) no inhiben PfHT. Son
verdaderos negativos de la misma quimica que los activos, no senuelos
generados por computador: eso es justo lo que falta en casi todos los
benchmarks de docking y da un AUC honesto.

## Fuga de datos: hay que declararla
Los nueve compuestos de la figura 2 estan en ChEMBL desde la deposicion TCAMS
(Gamo et al. 2010) y los de las figuras 4 y 6 son de catalogo (Life Chemicals,
Ambinter). Cualquier modelo entrenado con ChEMBL pudo haberlos visto. Para
Vina/Vinardo da igual (son funciones fisicas), pero para GNINA y sobre todo
para Boltz-2 hay que decirlo explicitamente en Limitaciones.

## Lo que falta de la lista de fuentes
- Heitmeier 2019 (WU-1, 5.8 uM) y Kraft 2015/2016 (lopinavir ~14 uM, MMV009085):
  aun por obtener. Son pocos compuestos y de quimiotipos sueltos; aportan menos
  que Ortiz, pero sirven como conjunto de prueba independiente.
- C3361 y HTI-1 ya estan.
