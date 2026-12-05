# El SMILES de C3361 es el anomero equivocado

Fecha: 2026-12-04. Encontrado al preparar PoseBusters.

## Que pasa

PoseBusters marco `tetrahedral_chirality` como fallo en las dos poses de C3361
(6M2L y 7CRZ) pero no en la glucosa. Al rastrearlo:

| | SMILES canonico |
|---|---|
| th_series.csv (el que usamos) | `C=CCCCCCCCCCO[C@@H]1[C@@H](O)[C@H](O)O[C@H](CO)[C@H]1O` |
| ligando preparado (pdbqt) | identico al anterior |
| pose dockeada | identico al anterior |
| **cristal F00 de 6M2L** | `C=CCCCCCCCCCO[C@@H]1[C@@H](O)[C@@H](O)O[C@H](CO)[C@H]1O` |
| **cristal F00 de 7CRZ** | identico al cristal de 6M2L |

Difieren en **un solo centro**. Construyendo C3361 desde su definicion quimica
(3-O-undec-10-enil-D-glucosa) se identifica cual:

- **Nuestro SMILES = anomero beta**
- **El cristal F00 = anomero alfa**

Es el **centro anomerico C1**, el unico que se interconvierte solo en
disolucion por mutarrotacion.

## Que significa, y que no

**No es un error quimico.** C3361 es un azucar reductor libre: en disolucion
existe como mezcla en equilibrio de los dos anomeros (en D-glucosa, en torno a
36 % alfa y 64 % beta). Ninguna de las dos formas es "la molecula equivocada".

**Pero si es un error de control.** El redocking comparaba la pose de un
anomero contra la pose cristalografica del otro. Un control de redocking tiene
que redockear **la misma especie** que esta en el cristal.

**Cuanto puede explicar.** Poco del fallo observado, y hay que decirlo asi:

- La configuracion anomerica cambia la orientacion de un OH, axial contra
  ecuatorial. Mueve ese oxigeno unos 2-3 A, no mas.
- En 6M2L el centroide del azucar ya estaba a solo 1.3-1.6 A y el problema era
  la cola (2.1-3.6 A). El anomero no explica la cola.
- En 7CRZ el azucar estaba a **9.2-9.3 A**. El anomero no explica eso ni de
  lejos.

Asi que lo mas probable es que el fallo de redocking **se mantenga** tras la
correccion. Pero hay que rehacerlo y reportarlo corregido, porque tal como esta
el control tiene un defecto senalable.

## Que mas toca revisar

1. **Las 3 x 100 ns de MD de C3361** se corrieron con el anomero beta. Si esa
   MD entra en el articulo, hay que declarar la forma usada. Como el articulo
   ahora es de benchmark y la MD se queda fuera, puede que no importe.
2. **C3361 estaba marcado `smiles_confidence = media`** en th_series.csv. La
   marca era correcta y ahora se sabe por que. Conviene anotar en el CSV que la
   forma usada es la beta y que el cristal es la alfa.
3. **Los glucoconjugados de Huang**: todos llevan el mismo nucleo de azucar.
   Hay que comprobar si sus SMILES tienen el mismo problema anomerico. No lo he
   mirado todavia.

## Como rehacer el control

Preparados con tu mismo protocolo (ETKDGv3 semilla 42, MMFF, obabel gasteiger):

- `controles/anomero/C3361_alfa.pdbqt`  (el del cristal)
- `controles/anomero/C3361_beta.pdbqt`  (el que usamos)

Script: `controles/redock_anomeros.py`. Son 12 corridas, dos anomeros en 6M2L y
7CRZ con tres semillas. Pocos minutos.

    cd $HOME\Desktop\PfHT1_paper\controles
    python redock_anomeros.py

Lo que se reporta despues: el RMSD de cada anomero contra la pose
cristalografica. Si el alfa mejora mucho, el control original estaba sesgado y
hay que rehacer la conclusion. Si mejora poco, el fallo de redocking se
confirma y queda mejor sustentado que antes.

## Nota sobre PoseBusters

Esto lo encontro PoseBusters, no nosotros. Es un argumento a favor de
incorporarlo: la comprobacion de estereoquimica frente a la referencia es justo
el tipo de control que nadie corre y que aqui destapo un defecto real del
montaje.

Detalle tecnico para Metodos: convertir los .pdbqt con Open Babel pierde los
ordenes de enlace y hace que **todas** las comprobaciones quimicas de
PoseBusters den falso negativo. Hay que reasignar los ordenes de enlace desde
el SMILES. El script que lo hace esta en `controles/pdbqt2sdf.py`.
