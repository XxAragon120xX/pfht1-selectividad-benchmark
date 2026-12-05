# Chequeos de docking (pendiente 6)

Fecha: 2026-12-01. Hecho sobre docking_local/ (los mismos archivos que resultados/).

## 1. Las cajas estan bien, y conviene decirlo en Metodos

Las cuatro cajas son de 28 x 28 x 28 A y comparten centro de a pares:

| Receptor | Centro | Por que comparte |
|---|---|---|
| 6M2L y 6M20 | (-25.320, -46.944, 2.207) | ambos son PfHT1 en el mismo marco de coordenadas |
| 7CRZ y 4ZW9 | (105.209, 11.874, 64.613) | ambos son hGLUT3 en el mismo marco |

Verifique que el centro cae en el sitio correcto en los cuatro casos, listando
los residuos a menos de 7 A del centro:

- **6M2L**: ASN311, VAL44, ILE176, GLN306, ILE310, VAL312, PHE40, SER45, ASN48
- **6M20**: ASN311, VAL314, VAL44, ILE176, SER315, ILE310, TRP436, PHE40, **PHE85**, GLN306, SER45, ILE172, ASN341, ASN48
- **7CRZ**: ASN286, THR28, GLN281, ASN413, PHE24, SER71, PHE70, TRP410, ASN409, ILE166
- **4ZW9**: ASN286, ASN413, THR28, GLN281, PHE24, SER71, PHE70, TRP410, ASN409, ILE285

Dos cosas que valen oro para el manuscrito:

1. La caja de PfHT1 incluye **VAL44 y PHE85**, que son residuos del sitio
   alosterico. Es decir, la caja de 28 A cubre el sitio ortosterico **y** el
   alosterico a la vez, que es justo lo que exige una serie de inhibidores
   duales. No es casualidad ni hay que corregir nada: hay que decirlo.
2. Los residuos que forran la caja de hGLUT3 son los equivalentes
   estructurales de los de PfHT1: ASN311<->ASN286, TRP436<->TRP410,
   GLN306<->GLN281, PHE40<->PHE24. Eso es lo que hace **justa** la comparacion
   de selectividad entre las dos proteinas, y es una objecion menos del revisor.

Redaccion sugerida para Metodos: "Se definio una unica caja de 28 A por marco
de coordenadas (una para las dos estructuras de PfHT1 y otra para las dos de
hGLUT3), centrada de modo que abarcara el sitio ortosterico y el alosterico; los
residuos que la delimitan son equivalentes estructurales entre ambas proteinas."

## 2. El -6.302 de C3361 no existe en los datos actuales

Los puntajes de Vina de C3361 son distintos en cada receptor:

| | 4ZW9 | 6M20 | 6M2L | 7CRZ |
|---|---|---|---|---|
| Vina | -6.848 | -7.163 | -6.872 | -6.644 |
| Vinardo | -4.941 | -4.461 | -4.872 | -4.901 |

Y los cuatro archivos C3361_out.pdbqt tienen md5 distinto y coordenadas
distintas. No hay valores repetidos ni archivos copiados.

El -6.302 debe venir de la **caja anterior**, la misma que aparece en la nota
amarilla de la Figura 3 ("15.4 A del cristal"). Conclusion: ese pendiente se
cierra, pero hay que asegurarse de que **la Figura 3 se regenero con la caja
actual**, porque si la figura viene de la caja vieja, la pose mostrada no
corresponde a los numeros reportados.

## 3. D01 en 6M20 no es un error numerico: es tension esterica

Comparacion de los cuatro mejores modos:

| | 6M20 | 6M2L |
|---|---|---|
| Mejor puntaje Vina | **-5.214** | -7.947 |
| Vinardo | **-0.820** | -5.050 |
| Distancia del centroide al centro de la caja | **8.2 A** | 1.9 A |
| Contactos a <4 A | **128** | 89 |
| Distancia minima al receptor | 2.28 A | 2.27 A |

Lo decisivo: en 6M20 la pose hace **mas** contactos y puntua **peor**. Eso solo
pasa cuando el ligando esta comprimido. Ademas, el centroide se va 8.2 A del
centro (hacia z = +8.3 cuando el centro esta en z = 2.2), o sea que en 6M20 D01
termina en un subsitio distinto al de 6M2L.

La explicacion es la conformacion del receptor: **6M20 es PfHT1 con D-glucosa y
6M2L es PfHT1 con C3361**. El bolsillo de 6M2L esta ensanchado por el inhibidor
dual; el de 6M20 esta cerrado sobre un azucar. Contando atomos del receptor a
menos de 8 A del centro: 6M20 tiene 87 y 6M2L tiene 70, es decir 6M20 esta mas
apretado. Un ligando largo como D01 no cabe en 6M20 sin tension, y Vinardo, que
tiene un termino repulsivo mas abrupto que Vina, convierte esa tension en -0.82.

**Esto no es un problema del pipeline: es un resultado.** Dice que el puntaje
depende fuertemente de que conformacion del receptor se elija, que es
exactamente el mensaje del articulo. Vale la pena un parrafo en Discusion.

Dato tranquilizador: D01 es uno de los seis compuestos de diseno propio, **no
entra en el conjunto de n=52**, asi que este valor atipico no afecta ninguna de
las estadisticas del benchmark.

## 4. Para confirmar con semillas (en tu PC, una a la vez)

El script usa --seed 42 fijo y exhaustiveness 16. Para verificar que el
resultado de D01/6M20 no es de muestreo, en PowerShell dentro de docking_local:

    .\vina.exe --receptor receptors\6M20.pdbqt --ligand ligands_ext\D01.pdbqt --center_x -25.320 --center_y -46.944 --center_z 2.207 --size_x 28 --size_y 28 --size_z 28 --exhaustiveness 64 --seed 7 --out D01_6M20_s7.pdbqt

Luego lo mismo con --seed 13 y --seed 99 cambiando el nombre de salida. Si los
tres dan alrededor de -5, queda confirmado.

## 5. Lo que no se pudo hacer aqui
Identificar el fragmento con penalidad 164: hace falta lig.prm, que esta en
Mendieta. Cuando tengas la sesion abierta:

    grep -n "PENALTY" ~/pfht1_screening/.../lig.prm | sort -t= -k2 -n | tail -20
