# Docking score differences between PfHT1 and human glucose transporters do not predict measured selectivity: a pre-specified retrospective benchmark

**Preprint / Manuscript repository — Data, scripts, and analysis**

![Graphical Abstract](figuras/graphical_abstract.png)

## Authors & Affiliations

**D. Aragon Giraldo**ᵃ, **J. P. Viedma**ᵇ, **Pedro A. Guzmán-Cacua**ᶜ, **Paula S. Cappellari**ᵈ, **Cristian C. Villa**ᵃ

* ᵃ *Grupo de Investigación en Fisicoquímica Aplicada y Computacional (GIFAC)*, Programa de Química, Facultad de Ciencias Básicas y Tecnologías, Universidad del Quindío, Armenia, Colombia.
* ᵇ *Grupo de Investigación en Síntesis y Mecanismos de Reacción en Química Orgánica (SIMERQO)*, Departamento de Química, Facultad de Ciencias Naturales y Exactas, Universidad del Valle, A.A. 25360, Cali, Colombia.
* ᶜ *Grupo de Bioquímica Teórica (GBQT)*, Escuela de Química, Facultad de Ciencias, Universidad Industrial de Santander, Carrera 27 Calle 9, Bucaramanga, Colombia.
* ᵈ *Research Institute for Energy Technologies and Advanced Materials (IITEMA-CONICET)*, National University of Río Cuarto (UNRC), Río Cuarto, Córdoba, Argentina.

---

## Motivation

Computational selectivity claims for the *Plasmodium falciparum* hexose transporter (**PfHT1**) over human orthologues (**hGLUT1** and **hGLUT3**) are routinely made by taking the difference between docking scores ($\Delta\text{Score}$) computed in the two targets, yet this metric had never been benchmarked against paired experimental selectivity ratios. This repository provides the pre-specified analysis, curated datasets, redocking controls, and reproducible scripts testing that claim.

## Pre-specification & Transparent Chronology

`preespecificacion_v1.1.md` froze the primary endpoint, decision thresholds, and statistical analysis plan **prior to running any docking calculations on the primary selectivity dataset**:

| Timestamp (2026) | Milestone |
|---|---|
| Dec 1 | Huang *et al.* potency set docked across 4 receptors (prior study) |
| Dec 1 | Ortiz *et al.* paired selectivity set curated (**undocked**) |
| Dec 2, 17:03 / 17:15 | Pre-specification v1 / v1.1 written and frozen |
| Dec 2, 17:29 | First execution (redocking controls) |
| Subsequent phases | Production docking across 5 crystal structures, 3 preparation protocols, 2 scoring functions, and 3 random seeds (2,370 runs) |

Results for the Huang dataset across four receptors were known when drafting the pre-specification and informed the selection of **6M2L** as the primary PfHT1 receptor. Therefore, this work constitutes a pre-specified retrospective benchmark with a verifiable repository timestamp rather than a registered report.

## Repository Structure

| Directory | Contents |
|---|---|
| `datos/` | Curated compound sets with measured bioactivity ($IC_{50}$, $EC_{50}$, $SI$) and source verification against primary literature and ChEMBL |
| `produccion/` | Docking scripts and aggregated phase results (`puntajes_largo.csv`) across receptor pairs and scoring functions |
| `controles/` | Redocking controls, symmetry-corrected heavy-atom RMSD calculations (`spyrmsd`), anomer checks, and crystal-pose rescoring |
| `ortiz_prep/` | Ligand and receptor preparation workflows and binding-box verification |
| `ortiz_prep/receptors/` | The five prepared receptors in PDBQT format and the two docking boxes, regenerable from `scripts/prep_ext.py` and `ortiz_prep/prep_glut1.py` |
| `figuras/` | Publication-ready figures (300–400 DPI), Graphical Abstract, and auto-generated figure captions (`figuras/leyendas/`) |
| `scripts/` | Shared plotting/PyMOL style modules, figure generators, and manuscript assembly scripts |

> **Note on raw trajectories:** Raw docking output files (~2,000+ `.pdbqt` poses) are excluded from Git tracking and archived alongside the frozen release on Zenodo.

> **Note on the run count:** 2,520 production runs were executed in total; 2,370 of them are reported here and deposited (79 ligands x 5 receptors x 2 scoring functions x 3 seeds: 21 primary compounds, 57 secondary compounds and the reference ligand C3361). The remaining 150 belong to compounds of an unrelated, unpublished project; they are neither reported nor deposited, and no analysis in the paper uses them. Internal notes such as `controles/criterio_exhaustividad.md` quote the 2,520 figure.

> **Note on the docking boxes:** `box_from()` in `scripts/prep_ext.py` derives a box from the extent of the co-crystallised ligand plus a 10 A margin, which gives non-cubic boxes (19.3 x 12.3 x 22.5 for the PfHT1 frame, 13.2 x 20.1 x 25.2 for the hGLUT3 frame). The production docking used cubic 28 x 28 x 28 A boxes on the same two centres, (-25.320, -46.944, 2.207) and (105.209, 11.874, 64.613). The deposited `*_box.txt` files carry the production boxes; the script's own output does not reproduce their size.

## Key Findings

1. **Null primary endpoint:** Across the balanced Ortiz *et al.* dataset ($n = 18$ compounds with defined $SI = IC_{50,\text{hGLUT1}}/IC_{50,\text{PfHT1}}$, spanning 3.23 orders of magnitude), $\Delta\text{Score}$ shows no correlation with $\log_{10}\text{SI}$ ($\rho = -0.031$, 95% BCa CI $[-0.433, +0.434]$) and fails sign-agreement thresholds ($8/18$ vs. $\ge 13/18$ pre-specified).
2. **Consistent across all 12 receptor/scoring combinations:** Evaluating all pairings of PfHT1 (`6M2L`, `6M20`) and human orthologues (`6THA`, `7CRZ`, `4ZW9`) with AutoDock Vina and Vinardo yields $\rho \in [-0.110, +0.288]$, with no protocol reaching statistical or practical utility.
3. **Mechanistic diagnosis (Scoring vs. Sampling failure):** Redocking controls distinguish valid glucose redocking in PfHT1 (`6M20`, $\text{RMSD} \approx 1.0\text{ \AA}$) from **scoring failure** for C3361 in PfHT1 (`6M2L`, $\Delta E > 0$ favoring an incorrect pose) and **sampling failure** for C3361 in hGLUT3 (`7CRZ`, where the induced sub-pocket is absent).

## Reproducing the Figures

All figures are generated programmatically without manual number entry:

```bash
# Data figures (matplotlib, Times New Roman, 400 DPI)
python scripts/figura_selectividad.py
python scripts/figura_benchmark_12.py
python scripts/figura_sesgo_y_resolucion.py
python scripts/figura_controles_redocking.py

# 3D structural panels (requires PyMOL, RDKit, and spyrmsd)
python scripts/figura_mecanismo_3d.py
python scripts/figura_varianza_preparacion.py
