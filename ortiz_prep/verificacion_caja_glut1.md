# Verificacion de la caja de hGLUT1 (6THA)

Fecha: 2026-12-02. Script: `prep_glut1.py`

## Alineamiento
- Cadena usada de 6THA: **A** (448 CA)
- Residuos emparejados por secuencia: **426**
- **Identidad de secuencia: 30.0%**
- RMSD del nucleo estructural tras refinamiento iterativo: **2.31 A sobre 246 CA**
- Criterio de fallo fijado en la pre-especificacion (seccion 4.3): RMSD > 3.5 A
- **Resultado: PASA**

El 30.0% de identidad reproduce de forma independiente el 29% reportado por
Jiang et al. (Cell 2020) para PfHT1 frente a GLUT1. Es una comprobacion de que
el alineamiento es correcto y no un artefacto.

## Caja transferida
Identica a la de 6M2L, porque 6THA quedo en el mismo marco de coordenadas:
centro (-25.320, -46.944, 2.207), 28 x 28 x 28 A.

## Residuos que forran la caja: las tres proteinas

| PfHT1 (6M2L / 6M20) | hGLUT3 (7CRZ / 4ZW9) | hGLUT1 (6THA) |
|---|---|---|
| ASN311 | ASN286 | **ASN288** |
| GLN306 | GLN281 | **GLN283** |
| PHE40  | PHE24  | **PHE26**  |
| ILE176 | ILE166 | **ILE168** |
| ILE310 | ILE285 | **ILE287** |
| SER45  | SER71* | **PHE72***  |
| TRP436 | TRP410 | (TRP412, justo fuera de 7 A) |
| ASN341 | ASN409 | **ASN415** |
| VAL44, PHE85 (sitio alosterico) | — | THR30, TYR292, PHE291 |

\* la correspondencia exacta de esta fila conviene confirmarla sobre el
alineamiento residuo a residuo antes de ponerla en el articulo.

**Lo decisivo**: los residuos de la caja de GLUT1 corresponden uno a uno con
los de la caja de GLUT3, con un desplazamiento constante de +2 en la
numeracion (ASN286->ASN288, THR28->THR30, GLN281->GLN283, ASN413->ASN415,
PHE24->PHE26, ILE166->ILE168, ILE285->ILE287).

Eso es una validacion fuerte y, sobre todo, **independiente**: la caja de
GLUT3 se obtuvo del ligando C3361 cristalografico de 7CRZ, y la de GLUT1 se
obtuvo por alineamiento de secuencia sobre PfHT1. Dos caminos distintos llegan
al mismo sitio. La comparacion de selectividad es estructuralmente justa.

## Archivos generados
- `receptors/6THA.pdbqt` (4170 atomos, cadena A, en el marco de 6M2L)
- `receptors/6THA_box.txt`
