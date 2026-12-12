# Verificacion independiente de los 12 compuestos de catalogo

Hecha el 2026-12-10 contra **registros de sustancia de PubChem depositados por los
propios proveedores**. Esto si es verificacion independiente: el deposito lo hace el
vendedor, su campo "External ID" es el codigo de catalogo, y la estructura es la que el
vendedor declara. No depende de las Figs. 4 y 6 de Ortiz.

## Como se hizo

1. InChIKey calculado con RDKit desde nuestros SMILES de `datos/ortiz2015_pfht.csv`.
2. En PubChem, el codigo de proveedor buscado como **RegistryID de sustancia**:
   `/rest/pug/substance/xref/RegistryID/<codigo>/sids/JSON`. Es la unica ruta que
   funciona: por nombre de compuesto, por nombre de sustancia y por sinonimos del CID,
   los 12 codigos **no estan indexados**.
3. Del SID, el CID asociado y su InChIKey, comparado con el nuestro bloque por bloque.
   El **primer bloque** del InChIKey es la conectividad; el **segundo** lleva estereo.

Confirmado a mano en la pagina del SID 328673931: Source **ChemDiv**, External ID
**F052-1336**, nombre *N-(3-chloro-4-methoxyphenyl)-6-(2-methylpiperidine-1-sulfonyl)-
quinolin-2-amine*, depositado 2017-01-31.

## Resultado: 8 de 12 verificados

| id | codigo | SI | depositario | SID | CID | veredicto |
|---|---|---|---|---|---|---|
| 10 | F052-1406 | — | ChemDiv | 328673936 | 92887050 | conectividad OK, **estereo no declarado por nosotros** |
| 11 | F052-1336 | 65 | ChemDiv | 328673931 | 92887039 | conectividad OK, **estereo no declarado por nosotros** |
| 12 | F052-1303 | 0.92 | ChemDiv | 328673926 | 92864414 | conectividad OK, **estereo no declarado por nosotros** |
| 13 | F052-1316 | **94** | — | — | — | **sin registro** |
| 14 | F052-1005 | — | ChemDiv | 328673893 | 46283440 | **InChIKey completo identico** |
| 15 | F052-1572 | 0.27 | ChemDiv | 328673938 | 50760422 | **InChIKey completo identico** |
| 16 | Amb6435357 | 3.1 | — | — | — | **sin registro** |
| 17 | Amb6434629 | 0.92 | — | — | — | **sin registro** |
| 18 | Amb1624894 | 0.75 | Ambinter | 367618989 | 969400 | **InChIKey completo identico** |
| 19 | Amb1268313 | 2.1 | Ambinter | 366989776 | 719528 | **InChIKey completo identico** |
| 20 | Amb1268317 | — | Ambinter | 366989781 | 3426461 | **InChIKey completo identico** |
| 21 | Amb6343340 | 0.12 | — | — | — | **sin registro** |

Cinco con InChIKey completo identico. Tres con la **conectividad identica** y diferencia
solo en el bloque estereoquimico. Cuatro sin registro en PubChem.

Sumado a ChEMBL: de los 21 compuestos, **17 estan verificados contra una fuente
independiente** (9 por ChEMBL, 7 exactos y 2 corregidos por el intercambio; 8 por
deposito de proveedor). Quedan **4 sin verificar**.

## Lo que esto resuelve

**La regioquimica Cl/OMe de la fila 11 queda resuelta.** ChemDiv declara
`C[C@H]1CCCCN1S(=O)(=O)c1ccc2nc(Nc3ccc(OC)c(Cl)c3)ccc2c1`, es decir
**3-cloro-4-metoxifenilo**, y el primer bloque del InChIKey coincide exactamente con el
nuestro (KHCKRGTZEKMYGG). Nuestra transcripcion era correcta.

## Lo que esto abre: un problema nuevo

**Tres compuestos tienen un centro estereogenico que nosotros dockeamos sin declarar.**
Es el carbono con metilo de la 2-metilpiperidina, y ChemDiv lo deposita definido:

| codigo | SMILES del proveedor | nuestro |
|---|---|---|
| F052-1406 | `C[C@H]1CCCCN1S(=O)(=O)...` | `CC1CCCCN1S(=O)(=O)...` |
| F052-1336 | `C[C@H]1CCCCN1S(=O)(=O)...` | `CC1CCCCN1S(=O)(=O)...` |
| F052-1303 | `C[C@H]1CCCCN1S(=O)(=O)...` | `CC1CCCCN1S(=O)(=O)...` |

RDKit genero un confomero sin estereoquimica definida, asi que el enantiomero que se
dockeo es arbitrario. Los otros dos F052 (1005 y 1572) no tienen centro: llevan
pirrolidina y morfolina sin metilo, y su InChIKey coincide completo. Consistente.

**Hay que declararlo en Limitaciones.** El analisis de sensibilidad que lo cierra es
dockear los dos enantiomeros de esos tres compuestos (3 x 2 x 2 receptores x 3 semillas =
36 corridas en el par primario) y reportar el rango del desenlace primario. No es caro.

## Lo que queda sin resolver

Los cuatro sin registro: **F052-1316, Amb6435357, Amb6434629, Amb6343340**.

Dos cosas que pesan:

1. **F052-1316 es el compuesto mas selectivo del conjunto (SI = 94)** y esta sin verificar.
2. **Amb6343340 (fila 21) sigue con la ambiguedad del sentido de la amida central**, y
   tiene el tercer SI mas bajo (0.12). Era una de las dos que queriamos cerrar y no se
   cerro. Las dos estan en los extremos del rango, donde mas pesa cada punto en un
   Spearman con n = 18.

Rutas que quedan, en orden de costo:

- Catalogos de ChemDiv y Ambinter por codigo. Suelen pedir login.
- **Escribir a los autores de Ortiz** pidiendo el SDF o los SMILES. Es lo unico realmente
  independiente para estos cuatro, y de paso aclara el intercambio TCMDC-124979/124945.
- **Acotar la incertidumbre por calculo**: dockear las combinaciones de isomeros posibles
  de las filas 11 y 21 y reportar el rango del primario. La 11 ya no hace falta, porque
  ChemDiv la resolvio; queda solo la 21.

---

## Adenda del 11 dic: relectura de las figuras a 5x

Las cuatro sin deposito de proveedor (F052-1316, Amb6435357, Amb6434629, Amb6343340) se
releyeron renderizando el PDF del editor a **5 veces la escala nominal**
(`literatura/ortiz2015.pdf`, Fig. 4 en la pagina 10 y Fig. 6 en la pagina 11). A esa
resolucion **no queda ambiguedad** y las cuatro coinciden con nuestra transcripcion:

| id | codigo | lo que muestra el dibujo | coincide |
|---|---|---|---|
| 13 | F052-1316 | 2-metilpiperidina-sulfonil-quinolina, anilina con **CN en meta** | si |
| 16 | Amb6435357 | bencimidazol-fenilo(meta)-NH-CO-fenilo con **CH3 en para** | si |
| 17 | Amb6434629 | igual, con **CH3 en meta** | si |
| 21 | Amb6343340 | bencimidazol-fenilo(**para**)-**NH-CO**-fenilo(para)-NH-CO-tBu | si |

**La ambiguedad de la amida de la fila 21 queda resuelta**: el carbonilo esta en el anillo
que lleva el pivaloilamino y el NH en el que lleva el bencimidazol. Era un problema de
resolucion de lectura, no del dibujo.

**El metodo se valido antes de usarlo.** El compuesto 8 de la misma figura
(TCMDC-123720) es uno de los nueve que ChEMBL resuelve y coincidio alli. Leido del dibujo
con el mismo procedimiento reproduce la estructura de ChEMBL, incluida la sustitucion en
**meta** que lo distingue del 21, que es **para**. Si el procedimiento acierta donde hay
respuesta conocida, es razonable fiarse donde no la hay.

**Lo que esto NO es.** Sigue siendo la misma fuente: el dibujo del propio paper. Cierra el
**error de transcripcion**, no la **procedencia**. Y la distincion no es teorica: en las
filas 5 y 6 el dibujo del paper contradice a ChEMBL, asi que **un error en el dibujo esta
documentado en este mismo conjunto** y no se puede descartar para estas cuatro.

Conclusion practica: el correo a los autores sigue valiendo la pena, pero ya solo para la
procedencia. No hay nada que preguntarles sobre como leer la figura.
