# Cell-Type Distribution of Cortisol-Response Genes in the Human Brain: Higher FKBP5 in Dentate Granule Cells and Lower FKBP5 in Interneurons

Code and derived results for the manuscript:

> Virto-Farfán CH, Váscones-Román FF, Virto Concha CA, Tafet GE. Cell-Type Distribution of Cortisol-Response Genes in the Human Brain: Higher FKBP5 in Dentate Granule Cells and Lower FKBP5 in Interneurons.

**Status:** Manuscript submitted to *Biological Psychiatry*; under review. The article reference and the Zenodo DOI will be added on publication.

Distribution of cortisol-response genes (FKBP5, NR3C1 and related genes) across human brain cell types in single-nucleus RNA-seq atlases, with pseudobulk donor-level tests and a secondary regional analysis against Allen Human Brain Atlas expression and ENIGMA maps.

Corresponding author: Carlos Hesed Virto Farfán, Centro de Investigación en Neurociencias (CENEURO), Universidad Andina del Cusco, Cusco, Peru (hesedvirto@gmail.com).

## Contents

| Path | Content |
|---|---|
| `analisis_extra` | Analysis and figure scripts, with their outputs (`salidas/`) and small input tables. (33 files) |
| `CITATION.cff` | How to cite this repository. |
| `figuras` | Final figures of the article (PNG, and PDF where available). (10 files) |
| `LICENSE` | MIT licence (code). |
| `LICENSE-DATA.md` | Licences of the derived data and figures. |
| `requirements-abagen.txt` | Separate environment for abagen (Allen data processing). |
| `requirements.txt` | Python packages and versions used. |

Folder names keep the authors' working layout (Spanish), so that the relative paths inside the scripts still work: `analisis_extra` = analyses and figures of the final submission; `salidas` = outputs; `figuras` = figures; `datos_entrada`/`datos_entrada_copia` = small input tables produced by earlier steps of the pipeline; `codigo_original`/`codigo_original_copia`/`codigo_copiado`/`codigo_base` = scripts of the original analysis; `comun` = shared helper library (Desikan–Killiany regions, spatial nulls, FDR).

### Scripts (in running order)

| Script | Purpose |
|---|---|
| `analisis_extra/e1_pseudobulk_fkbp5.py` | Project 03 - pseudobulk FKBP5 and NR3C1 (counts per million UMIs, CPM) per cell type and donor. |
| `analisis_extra/e2_parcial_SA_variograma.py` | Project 03 - re-test of the partial correlation between the regional cortisol-sensitivity index and the ENIGMA MDD thickness maps controlling for the sensorimotor-association (S-A) axis. |
| `analisis_extra/s5_regional_COPIA_original.py` | Statistics review, project 03 - regional cortisol-sensitivity index vs ENIGMA MDD maps. |
| `analisis_extra/e6_indice_vs_pvalb.py` | Project 03 - reviewer (ciencia #3): is the regional cortisol-sensitivity index collinear with the parvalbumin-interneuron gradient (PVALB) and with the sensorimotor-association axis? Computed in this paper's own data (abagen AHBA,… |
| `analisis_extra/e5_figuras_1_2.py` | Project 03 - Figures 1 and 2 redrawn for Biological Psychiatry (fonts 8 pt at 190 mm double-column width, Okabe-Ito colours, no titles inside figure files). |
| `analisis_extra/e4_figura3.py` | Project 03 - rebuilt Figure 3 (the 21-Nov version had a small panel A with large empty space and no variogram/partial results). |
| `analisis_extra/e3_figura_sintesis.py` | Project 03 - Figure 4 (synthesis schematic for the Discussion). |
| `analisis_extra/e7_figura_S1.py` | Copy of revision_franjic_2026-11-21/03/code/f3_figura_S1.py (read only). |
| `analisis_extra/codigo_principal/analisis_03.py` | Project 03 — Cellular and regional map of cortisol sensitivity. |
| `analisis_extra/codigo_principal/figura_donantes.py` | Project 03 — Figure 2 after peer review: donor-level hippocampal contrasts (raw per donor and UMI-matched) and neuronal MR/GR ratio per donor and region. |
| `analisis_extra/codigo_principal/replicacion_ayhan.py` | Independent replication of the hippocampal cell-type profile with Ayhan et al. 2021 (GEO GSE160189, 131k nuclei). |
| `analisis_extra/codigo_principal/revision_donantes.py` | Projects 03 and 08 — donor-level and depth-matched single-nucleus analyses added after peer review. |
| `analisis_extra/comun/analisis.py` | Shared helper library: Desikan–Killiany regions, input maps (ENIGMA, PET, neuromaps, AHBA), spherical-rotation and variogram nulls, expression-matched gene-set nulls, FDR and cortical-surface figures. |
| `analisis_extra/figsave.py` | Project 03 - common figure export: PDF (vector, text as text), TIFF 600 dpi RGB without alpha (LZW, white background) and PNG 300 dpi for the Word file. |
| `analisis_extra/revision_estadistica/code/s10_etiquetas_corregidas.py` | Statistics review, project 03 - corrected cell-type labels (_corr) and re-computed tables. |
| `analisis_extra/revision_estadistica/code/s10b_tabla1_regla30.py` | Table 1 with corrected labels, reproducing the published pooling rule (analisis_03.py: a type enters the hippocampal pool from a dissection only if it has >= 30 nuclei there). |
| `analisis_extra/revision_estadistica/code/s1_extraer_nucleos.py` | Statistics review, project 03. |
| `analisis_extra/revision_estadistica/code/s2_ayhan_nucleos.py` | Statistics review, project 03. |
| `analisis_extra/revision_estadistica/code/s3_verificar.py` | Check that the re-extracted per-nucleus table reproduces the published numbers (Table 1, Table 2 within-donor, MR/GR). |
| `analisis_extra/revision_estadistica/code/s4_modelos_hipocampo.py` | Statistics review, project 03 - donor-aware and depth-adjusted models for the hippocampal cell-type contrasts. |
| `analisis_extra/revision_estadistica/code/s4b_emparejamiento_por_donante.py` | Statistics review, project 03 - depth matching WITHIN donor and dissection (common-support check for s4). |
| `analisis_extra/revision_estadistica/code/s6_ayhan_donantes.py` | Statistics review, project 03 - donor-aware, depth-adjusted replication in Ayhan et al. 2021 (GSE160189). |
| `analisis_extra/revision_estadistica/code/s7_siletti_regiones.py` | Statistics review, project 03 - Human Brain Cell Atlas: donor-level and depth-standardised checks beyond the hippocampus. |
| `analisis_extra/revision_estadistica/code/s8_potencia_donantes.py` | Statistics review, project 03 - how much inference do 2-3 donors allow? (1) smallest attainable two-sided p of exact donor-level tests (sign / sign-flip permutation) for k donors; |
| `analisis_extra/run_e4.cmd` | Windows launcher of e4 (sets the environment and log file). |

`analisis_extra/codigo_principal/` holds the original pipeline (`analisis_03.py`, `revision_donantes.py`, `replicacion_ayhan.py`, `figura_donantes.py`) and `analisis_extra/revision_estadistica/code/` the statistical review (s1–s10b; `s5_regional.py` is `analisis_extra/s5_regional_COPIA_original.py`). Not included: `s9_franjic_stream_NOT_RUN.py` (never run), `s11_build_edits.py` and `informe_03.py` (they only edited the manuscript or wrote a report). Some scripts import helper modules of the atlas build (`DATA_DIR/web_build/`, e.g. `procesar_siletti.py`); those modules are public in the repository of article 01 (https://github.com/VFrankl0404/stress-atlas-3d, `code/build/`).

Scripts that only assembled the manuscript, supplement, cover letter or reference checks are not included (the manuscript is unpublished).

## What is not included

- The manuscript, supplementary material and cover letter (unpublished).
- Third-party data that can be downloaded from their providers (see *Data sources*); they are cited and linked instead.
- Participant-level or raw imaging data of any kind.
- Temporary and working files, logs and caches.
- The single-nucleus count matrices and cell metadata (download from CZ CELLxGENE Discover and GEO).

## Requirements

- Python 3.13 (main analyses): `pip install -r requirements.txt`.
- Python 3.11 with abagen 0.1.3 (Allen Human Brain Atlas processing; abagen 0.1.3 does not run with pandas >= 2): `pip install -r requirements-abagen.txt`.

## Configuration

The scripts originally used absolute paths of the authors' computer. They now read the location of the input data from the environment variable `DATA_DIR` (default: `data_external/` at the root of this repository, ignored by git). `REPO_DIR` is the repository root and is computed automatically.

```bash
# Linux / macOS
export DATA_DIR=/path/to/inputs
# Windows PowerShell
$env:DATA_DIR = 'D:\path\to\inputs'
```

`DATA_DIR` must reproduce the folder layout used by the authors. The scripts read these paths under `DATA_DIR`:

- `datos_proyectos/03_cortisol/ayhan2021/GSE160189_Hippo_Counts.csv.gz`
- `resultados/10_codigo/salidas/10_saaxis_dk.csv`
- `revision_franjic_2026-11-21/03/outputs`
- `revision_franjic_2026-11-21/03/outputs/figuras_relabel`
- `revision_profunda_2026-11-17/03/estadistica/outputs`
- `web_build`

`atlas/` holds the downloaded sources (for example `atlas/enigma/`, `atlas/_neuromaps/`, `atlas/freesurfer_icbm152/` with the fsaverage Desikan–Killiany annotation, `atlas/siletti2023/`). Paths under `resultados/` and `revision_*` are outputs of the earlier steps of the analysis (original pipeline and statistical review); where those scripts are part of this repository they are listed above, and copies of the small intermediate tables are provided in `analisis_extra/datos_entrada*/` when they were available.

## How to reproduce

1. Create the environment(s) listed under *Requirements*.
2. Download the data sources below and place them under `DATA_DIR` (see *Configuration*).
3. Run the scripts in the order of the table above, from the folder that contains each script (for example `cd analisis_extra && python script.py`). Random seeds are fixed inside the scripts; outputs are written next to the scripts (`salidas/`) and figures to `figuras/`.
4. Compare the outputs with the tables and JSON files distributed here.

## Data sources

Download each source from its provider and cite it:

- **Human Brain Cell Atlas v1.0 (single-nucleus RNA-seq), CZ CELLxGENE Discover** — https://cellxgene.cziscience.com. Siletti K, et al. Transcriptomic diversity of cell types across the adult human brain. Science. 2023;382:eadd7046. https://doi.org/10.1126/science.add7046. Terms: CC BY 4.0.
- **Hippocampus single-nucleus RNA-seq, GEO GSE160189** — https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160189. Ayhan F, et al. Resolving cellular and molecular diversity along the hippocampal anterior-to-posterior axis in humans. Neuron. 2021;109:2091–2105.e6. Terms: GEO public data; cite the source study.
- **Hippocampus and entorhinal single-nucleus RNA-seq, GEO GSE186538** — https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186538. Franjic D, et al. Transcriptomic taxonomy and neurogenic trajectories of adult human, macaque, and pig hippocampal and entorhinal cells. Neuron. 2022;110:452–469.e14. Terms: GEO public data; cite the source study.
- **Allen Human Brain Atlas (microarray)** — https://human.brain-map.org. Hawrylycz MJ, et al. An anatomically comprehensive atlas of the adult human brain transcriptome. Nature. 2012;489:391–399. https://doi.org/10.1038/nature11405. Terms: Allen Institute terms of use (non-commercial research use with citation).
- **abagen (AHBA processing)** — https://github.com/rmarkello/abagen. Markello RD, et al. Standardizing workflows in imaging transcriptomics with the abagen toolbox. eLife. 2021;10:e72129. https://doi.org/10.7554/eLife.72129. Terms: BSD-3-Clause (software).
- **ENIGMA Toolbox (case-control summary statistics, HCP connectivity matrices)** — https://github.com/MICA-MNI/ENIGMA. Larivière S, et al. The ENIGMA Toolbox: multiscale neural contextualization of multisite neuroimaging datasets. Nat Methods. 2021;18:698–700. https://doi.org/10.1038/s41592-021-01186-4. Terms: BSD-3-Clause (toolbox); cite the ENIGMA working-group papers of each map; HCP data under the HCP Open Access Data Use Terms.
- **ENIGMA MDD cortical maps (adult and adolescent)** — https://github.com/MICA-MNI/ENIGMA. Schmaal L, et al. Cortical abnormalities in adults and adolescents with major depression based on brain scans from 20 cohorts worldwide in the ENIGMA Major Depressive Disorder Working Group. Mol Psychiatry. 2017;22:900–909. https://doi.org/10.1038/mp.2016.60. Terms: distributed with the ENIGMA Toolbox; supplementary tables from the journal.
- **Sensorimotor–association (S-A) axis** — https://github.com/netneurolab/neuromaps. Sydnor VJ, et al. Neurodevelopment of the association cortices: patterns, mechanisms, and implications for psychopathology. Neuron. 2021;109:2820–2846. https://doi.org/10.1016/j.neuron.2021.06.016. Terms: as distributed (neuromaps).

## Licence

Code: MIT (`LICENSE`). Derived data and figures: see `LICENSE-DATA.md` (CC BY 4.0 unless a source requires otherwise).

## Citation

Please cite the article (reference to be added on publication) and this repository (`CITATION.cff`), together with the original data sources.
