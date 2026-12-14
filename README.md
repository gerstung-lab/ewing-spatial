# Spatial neighborhood organization shapes clinical heterogeneity in Ewing sarcoma

Analysis code for the Xenium spatial transcriptomics dataset of Ewing sarcoma (EwS) described in

> Luo H. *et al.* Spatial neighborhood organization shapes clinical heterogeneity in Ewing sarcoma. *medRxiv* (2026). [doi:10.64898/2026.10.24.26366384](https://doi.org/10.64898/2026.10.24.26366384)

For research use only. See [Disclaimer](#disclaimer) for terms and copyright.

The dataset covers 138 FFPE EwS samples on tissue microarrays (TMAs) and one whole section. All samples were profiled with a 480-gene Xenium panel, giving about 3.1 million segmented cells. Expression is counted from nucleus-assigned transcripts only ("nucleus only").

The code runs from raw per-slide count matrices to

1. cell-type annotation of tumor, immune, stromal and muscle cells,
2. tumor cell states defined by NMF meta-programs,
3. label transfer to every cell with scANVI,
4. eight spatial niches defined by each cell's neighbourhood composition,
5. niche-level co-localization statistics,
6. the association between tumor interferon response and nearby immune cells.

Patient stratification, survival modelling and transfer of the niches to bulk RNA-seq are not part of this repository.

---

## Pipeline at a glance

```mermaid
flowchart TD
    A[Per-slide Xenium AnnData<br/>WS, TMA1 to TMA7] --> S1[Step 1<br/>QC, merge, Leiden]
    S1 --> S2[Step 2<br/>General cell types]
    S2 --> S3[Step 3<br/>Split by compartment]
    S3 --> S5[Step 5.1 / 5.2<br/>Recluster immune and stroma<br/>into detailed cell types]
    S5 --> S6[Step 6<br/>Detailed immune and stromal types]
    S3 --> S7[Step 7<br/>cNMF per sample, tumor meta-programs]
    S6 --> S8[Step 8<br/>Merge back, assign tumor states]
    S7 --> S8
    S8 --> S9[Step 9<br/>scVI / scANVI reference, label transfer to all cells]
    S1 -. all post-QC cells as query .-> S9
    S9 --> S10[Step 10<br/>Delaunay spatial graph]
    S10 --> S11[Step 11<br/>Neighbourhood features, niche clustering]
    S11 --> S12[Step 12<br/>Niche annotation]
    S12 --> S13[Step 13<br/>Niche co-localization]
    S12 --> S14[Step 14<br/>Tumor IFN vs immune neighbours]
```

Step 4 was a notebook that checked the general cell-type assignment from Steps 2 and 3. It produces no output used downstream and is not included.

---

## Repository layout

| Path | Type | What it does |
|---|---|---|
| `Step1_Preprocess_QC_leiden.py` | script | Loads the 12 slides, assigns cores to samples, filters cells, merges, first Leiden clustering |
| `Step2_general_cell_type_annotation.ipynb` | notebook | Maps Leiden clusters to tumor / immune / stromal / muscle |
| `Step3_general_cell_type_object_split_u20.py` | script | Splits raw counts into one object per compartment |
| `Step5_1_Xenium_imm_object_leiden_nucleus_only_u20.py` | script | Reclusters immune cells to resolve detailed immune types |
| `Step5_2_Xenium_str_object_leiden_nucleus_only_u20.py` | script | Reclusters stromal cells to resolve detailed stromal types |
| `Step6_str_imm_detailed_annotation_u20.ipynb` | notebook | Detailed immune and stromal annotation |
| `Step7_NMF_MP_generation_tumor_cell_annotation/` | folder | cNMF per sample and meta-program (MP) discovery |
| `Step8_Xenium_mergeback_nucleus_only_all_u20.py` | script | Scores MPs, assigns tumor states, rebuilds the labelled reference |
| `Step9_GPU_Xenium_scANVI_high100ref_low100query_all_u20.py` | script (GPU) | Trains scVI/scANVI and transfers labels to all cells |
| `Step10_Xenium_neighborhood_graph_generation_with_scANVI_predicted_labels_all_u20.py` | script | Builds the Delaunay spatial graph |
| `Step11_GPU_Xenium3centers_nucleus_only_neighborhood_clustering_with_scANVI_predicted_labels_all_u20.py` | script (GPU) | Neighbourhood features and niche clustering |
| `Step12_Xenium_niche_annotation.ipynb` | notebook | Names the niche clusters |
| `Step13_edge_count_niche_level_colocalization_summary_v5p4_per_core_spatially_awared_merge_perm_poisson.ipynb` | notebook | Niche co-localization with a permutation null and Poisson rate ratios |
| `Step14_pooled_decile_ols_ifn.ipynb` | notebook | Tumor IFN response vs immune cell counts within 100 µm |
| `scanvi_model/` | model | Trained scANVI cell-type reference from Step 9 |
| `scvi_niche_model/`, `scanvi_niche_model/` | models | Trained niche models from Step 11 |

### Naming conventions in file names

| Tag | Meaning |
|---|---|
| `u20` | cells kept with more than 20 detected genes and more than 20 counts |
| `nucleus_only` | counts built from nucleus-assigned transcripts |
| `leiden1d3` | Leiden resolution 1.3 |
| `Xpca_rankgg_twl` | object contains PCA and marker rankings by t-test, Wilcoxon and logistic regression |
| `tumhigh100` | tumor cells with at least 100 counts, used for the reference |
| `sf15` | minimum blob size of 15 cells in Step 13 |

---

## Environment

The analysis was run in a conda environment with Python 3.9.16 (`cell2loc_env`) on the DKFZ LSF cluster. Steps 9 and 11 need a GPU. Step 14 records `scanpy 1.10.3`.

Main packages

```
scanpy  squidpy  anndata  scvi-tools  torch  scrublet
cnmf  h5py  pytables  openpyxl
numpy  pandas  scipy  statsmodels  matplotlib  seaborn
networkx  adjustText  tqdm  geopandas  shapely
```

A minimal setup

```bash
conda create -n ews-spatial python=3.9
conda activate ews-spatial
pip install scanpy squidpy scvi-tools scrublet cnmf h5py tables openpyxl \
            statsmodels networkx adjustText tqdm geopandas shapely
```

---

## Input data

Raw data are not included in this repository. See the Data availability section of the manuscript for access.

Step 1 expects these files in the working directory.

- One AnnData per slide with nucleus-only counts and the obs columns `nucleus_centroid_x` and `nucleus_centroid_y`:
  `adata_WS.h5ad`, `adata_TMA1.h5ad`, `adata_TMA2.h5ad`, `adata_TMA3.h5ad`, and `adata_TMA{4,5,6,7}_{1,2}.h5ad`.
- One folder per TMA slide, `EwS_TMA*_sub_selections/`, holding the core selections exported from Xenium Explorer as `<Selection_name>_cells_stats.csv`. Each file has two header lines followed by a `Cell ID` column. The selection name becomes the `sample` label of those cells.

All scripts read and write relative paths, so run every step from the same working directory.

---

## Step-by-step guide

### Step 1. QC, merge and first clustering

`Step1_Preprocess_QC_leiden.py`

- Sets `obsm["spatial"]` from the nucleus centroids and adds `cell_id`, `batch` (slide) and `sample` (core selection, or `Not assigned`).
- Computes QC metrics and stores raw counts in `layers["raw_counts"]`.
- Saves one `*_sample_assigned_pre_qc_filter.h5ad` per slide.
- Keeps cells with more than 20 genes and more than 20 counts, then concatenates all slides (`obs["dataset_name"]`).
- Normalises, log-transforms, runs PCA, UMAP and Leiden (resolution 1.3), and ranks marker genes per cluster.

Outputs

- `adata_merged_sample_assigned_post_qc_filter_u20.h5ad` (raw counts, reused in Steps 3 and 9)
- `adata_merged_sample_assigned_leiden1d3_with_Xpca_rankgg_twl_u20.h5ad`

### Step 2. General cell types

`Step2_general_cell_type_annotation.ipynb`

Inspects the 39 Leiden clusters with marker rankings and feature plots (for example `CD99`, `STEAP1` and `LINGO1` for tumor, `PTPRC` and `CD68` for immune, `COL6A2`, `DCN` and `VWF` for stroma, `ACTN2` for muscle). Each cluster is mapped to `General_celltype` (Tumor cell, Immune cell, Stromal cell, Muscle cell).

Output `..._u20_with_general_celltype_annotation.h5ad`

### Step 3. Split by compartment

`Step3_general_cell_type_object_split_u20.py`

Copies `General_celltype` onto the raw post-QC object and writes one raw-count object per compartment.

Output `adata_merged_sample_assigned_with_general_celltype_annotation_{tumor,immune,stromal,muscle}_u20.h5ad`

### Step 5. Recluster immune and stromal cells into detailed cell types

The general clusters from Step 1 are too coarse to separate immune and stromal subtypes. `Step5_1_...py` (immune) and `Step5_2_...py` (stroma) therefore recluster each compartment on its own, using the Step 1 recipe (normalise, log1p, PCA, UMAP, Leiden 1.3, marker ranking). The resulting clusters are annotated as detailed cell types in Step 6.

Output `adata_merged_sample_assigned_{immune,stromal}_leiden1d3_with_Xpca_rankgg_twl_u20.h5ad`

### Step 6. Detailed immune and stromal annotation

`Step6_str_imm_detailed_annotation_u20.ipynb`

Maps the 15 immune clusters to T cell, B cell, Plasma B cell, Macrophage(C1QC), Macrophage(SPP1), Monocyte(S100), Dendritic cell and Hypoxic immune cell, and the 15 stromal clusters to Fibroblast, Endothelial cell and Pericyte. Labels are stored in `obs["Detailed_celltype"]` and the Step 5 files are overwritten in place.

### Step 7. Tumor meta-programs

Folder `Step7_NMF_MP_generation_tumor_cell_annotation/`. This follows the meta-program framework of Gavish *et al.* (Nature, 2023), with the R code ported to Python.

| Script | What it does |
|---|---|
| `Step7_1_run_cnmf.py` | cNMF on one sample: k = 3 to 20, 50 iterations, seed 14, all 480 genes |
| `Step7_1_run_parallel_generating_NMF_programs_EwS_xenium_3centers.sh` | Submits Step 7.1 once per `.h5ad` in a folder with LSF `bsub` |
| `Step7_2_Generate_NMF_program_h5file_for_xenium_Gene_nmf_w_basis.py` | cNMF consensus per k (density threshold 0.1) and collects all spectra into `<sample>_merged.h5` |
| `Step7_2_run_parallel_generating_xenium3centers_NMF_spectra_matrix.sh` | Submits Step 7.2 per sample, skipping control, shifted and folded cores and the `_01` cores |
| `Step7_3_Generate_Genes_nmf_w_spectra_basis_xenium.py` | Combines every `*_merged.h5` into `Genes_nmf_w_spectra_basis_xenium33.h5` (one key per sample) |
| `Step7_4_EwS_meta_programs_end_to_end.ipynb` | Robust program selection, MP clustering and supplementary figures |
| `Genes_nmf_w_spectra_basis_xenium33.h5.zip` | The combined NMF basis (33 samples, 6,831 programs, 480 genes) |

Usage

```bash
# 7.1  input_dir holds one tumor-cell .h5ad (raw counts) per sample
bash Step7_1_run_parallel_generating_NMF_programs_EwS_xenium_3centers.sh <input_dir> <cnmf_output_dir> <celltype_abbr>
# 7.2
bash Step7_2_run_parallel_generating_xenium3centers_NMF_spectra_matrix.sh <cnmf_output_dir> <celltype_abbr>
# 7.3  run inside the NMF_programs_k3_21 folder written by 7.2
python Step7_3_Generate_Genes_nmf_w_spectra_basis_xenium.py
```

To reproduce the meta-programs without rerunning cNMF, unzip `Genes_nmf_w_spectra_basis_xenium33.h5.zip` next to the Step 7.4 notebook and run it top to bottom.

Step 7.4 uses the top 15 genes per program with `intra_min=10`, `intra_max=5`, `inter_min=5`, `min_intersect_initial=5`, `min_intersect_cluster=5` and `min_group_size=5`. This selects 328 robust programs and returns 12 MPs.

| MP | Label |
|---|---|
| MP_1 | MP1 Fusion activity |
| MP_2 | MP2.1 Cell cycle (G2M) |
| MP_3 | LQMP1 Myeloid adjacent |
| MP_4 | MP3.1 Stress |
| MP_5 | MP2.2 Cell cycle (G1S) |
| MP_6 | LQMP2 Endothelial adjacent |
| MP_7 | MP4 Protein regulation |
| MP_8 | MP3.2 Hypoxia |
| MP_9 | MP5 IFN/MHC-II |
| MP_10 to MP_12 | Residual programs 1 to 3 |

LQMP marks low-quality programs that reflect neighbouring non-tumor cells.

Outputs `final_python_based_mp_list15_iamin10_iamax5_iemin5_MII5_MIC5_MGZ5.{xlsx,csv,json}`, a program Jaccard heatmap and the top-N separability figure (`supp_topN_separability.pdf`).

### Step 8. Merge back and assign tumor states

`Step8_Xenium_mergeback_nucleus_only_all_u20.py`

- Removes control tissues, shifted or folded cores, the cores `TMA14_01`, `TMA15_01` and `TMA16_01`, and unassigned cells.
- Keeps tumor cells with at least 100 counts and more than 20 genes.
- Scores the nine MPs per sample with `sc.tl.score_genes` and assigns each tumor cell to its top-scoring tumor MP. The seven tumor MPs collapse into five states: Fusion activity, Cell cycle (G2M and G1S), Stress and hypoxia (Stress and Hypoxia), Protein regulation and IFN.
- Adds the Step 6 labels for immune and stromal cells and labels muscle cells `Muscle cell`.

Output `adata_merge_back_tumhigh100_u20_imm_str_mus_sample_assigned_with_detailed_or_per_sample_based_7MPs_annotation.h5ad` (the labelled reference)

### Step 9. scVI / scANVI reference and label transfer (GPU)

`Step9_GPU_Xenium_scANVI_high100ref_low100query_all_u20.py`

- Trains scVI on the reference with `sample` as batch (negative binomial, gene-batch dispersion, two layers, layer norm), then scANVI on `Detailed_celltype` (50 epochs, 500 cells per label).
- Maps the full post-QC object from Step 1 onto the reference by scArches-style query training (100 epochs). Cells left out of the reference, such as low-count tumor cells, receive a label this way.
- Stores hard labels in `obs["predictions_scanvi"]`, the latent space in `obsm["X_scANVI"]` and soft label probabilities in `Full_prediction_soft_scANVI.csv`.

Outputs `scvi_model/`, `scanvi_model/`, `scanvi_query_model/`, `adata_ref_scANVI_processed.h5ad`, `adata_scANVI_processed.h5ad`

### Step 10. Spatial graph

`Step10_Xenium_neighborhood_graph_generation_with_scANVI_predicted_labels_all_u20.py`

Removes excluded cores, offsets x coordinates per slide so that slides cannot overlap, builds a Delaunay graph with `squidpy.gr.spatial_neighbors` and drops edges longer than 100 µm. The graph is stored in `obsp["spatial_connectivities"]` and `obsp["spatial_distances"]`.

Output `adata_scANVI_processed_with_Delaunay.h5ad`

### Step 11. Niche clustering (GPU)

`Step11_GPU_Xenium3centers_nucleus_only_neighborhood_clustering_with_scANVI_predicted_labels_all_u20.py`

1. Predicts soft cell-type probabilities with `scanvi_model`.
2. For every cell, averages those probabilities over the cell and its direct Delaunay neighbours (first ring), and separately over the second ring (neighbours of neighbours, excluding the first ring and the cell itself). The two vectors are concatenated as the neighbourhood profile.
3. Samples up to 2,000 cells per sample, builds a cosine kNN graph on the profiles and runs Leiden (resolution 0.3) to give `leiden_nhood`.
4. Trains scVI (Poisson, 8 latent dimensions) on counts of hard-labelled neighbours in both rings, then scANVI with `leiden_nhood` as labels.
5. Predicts a niche cluster for every cell (`leiden_nhood_v2`, and `leiden_nhood_scanVI` with a `niche_` prefix).

The neighbour count matrix is padded to the gene dimension so it can be kept as `layers["counts_nhood"]`.

Outputs `scvi_niche_model/`, `scanvi_niche_model/`, `adata_scANVI_processed_with_niche_clusters.h5ad`

### Step 12. Niche annotation

`Step12_Xenium_niche_annotation.ipynb` maps the 15 niche clusters from Step 11 to eight niches and stores them in `obs["leiden_nhood_scanVI_annotation"]`.

#### Niche names in the code and in the paper

The niche names in the code are working names from before the preprint. The paper calls the niches "neighborhoods", and two of them have new names. The table maps every niche cluster ID to its name at each stage.

| Cluster ID (`leiden_nhood_v2`) | Step 12 label | Label in Steps 13 and 14 | Name in the paper |
|---|---|---|---|
| 6, 11, 12 | Fusion Active Tumor Niche | `Niche_Tumor_Fusion_activity` | Fusion Active Tumor Neighborhood |
| 1, 3, 7, 10 | Proliferative Tumor Niche | `Niche_Tumor_Proliferation` | Proliferative Tumor Neighborhood |
| 0, 13 | Hypoxic Tumor Niche | `Niche_Tumor_Hypoxia` | Hypoxic Tumor Neighborhood |
| 8 | Immune Reactive Tumor Niche | `Niche_Tumor_Immune_reaction` | Immune Reactive Tumor Neighborhood |
| 2 | Hypoxic TME Niche | `Niche_Hypoxic_TME` | **Necrosis/Sclerosis Neighborhood** |
| 5, 14 | Immune Active Niche | `Niche_Immune_active` | **Active Immune Neighborhood** |
| 9 | Stromal Niche | `Niche_Stroma` | Stromal Neighborhood |
| 4 | Perivascular Niche | `Niche_Perivascular` | Perivascular Neighborhood |

Bold marks the two niches whose names changed beyond Niche to Neighborhood. `leiden_nhood_scanVI` holds the same IDs with a `niche_` prefix (for example `niche_2`).

Output `adata_scANVI_processed_with_niche_clusters_annotated.h5ad`

### Step 13. Niche co-localization

`Step13_edge_count_niche_level_colocalization_summary_v5p4_per_core_spatially_awared_merge_perm_poisson.ipynb`

Works per TMA core and needs a per-core ID in `obs["detailed_cores"]`.

1. **QC.** Removes duplicated and low-quality cores. Fill in the `duplicates` and `lowQ` lists in the QC cell before running.
2. **Blobs.** Connected components of same-niche cells on the Delaunay graph. Blobs of at least 15 cells are kept.
3. **Observed edges.** An 8 × 8 matrix of blob-to-blob contacts per core.
4. **Null.** 10,000 permutations per core. Niche labels are shuffled across blobs, adjacent blobs that now share a label are merged, inter-blob edges are recounted and each permutation is rescaled to the observed total edge count. The mean gives the expected matrix.
5. **O/E.** Observed over expected edges per core.
6. **Poisson rate ratio.** For each niche pair, a Poisson GLM `O ~ 1 + offset(log E)` pooled over cores in which both niches occur. β is the log rate ratio. p-values are BH-adjusted.
7. **Figures.** Heatmaps, forest plots and spring-layout networks.

Create `Niche_level_colocalization_edge_count_merge_perm10000_sf15_poisson/` before running, since the figures are saved there. The permutation step takes about 20 minutes. Results are cached in `summary_poisson_rate_ratios.csv` and `summary_raw_oe_data.csv`, and the notebook reloads them when they exist.

### Step 14. Tumor interferon response and nearby immune cells

`Step14_pooled_decile_ols_ifn.ipynb`

Set the configuration cell first.

- `H5AD_PATH` to `adata_scANVI_processed_with_niche_clusters_annotated.h5ad`
- `COL_CORE = "detailed_cores"`, so that neighbours are counted within each core only

The notebook

1. normalises each cell to a percentage scale and scores type I IFN (the MP5 genes), type II IFN-γ (`CXCL9`, `IDO1`, `CIITA`) and a JAK-STAT set,
2. drops cores with fewer than 100 cells or fewer than 20 tumor cells,
3. counts C1QC macrophages, SPP1 macrophages, T cells, B cells and plasma B cells within 100 µm of each tumor cell, inside its own core,
4. within each sample (at least 300 tumor cells), z-scores the IFN score, bins tumor cells into deciles of the immune count and averages the z-scores per decile,
5. fits one OLS line through the pooled decile means. β is the change in IFN score (in within-sample SD) per decile step. Cluster-robust intervals by sample are also written to the CSVs.

Parts 1 to 4 draw forest plots and decile curves. Part 5 repeats the analysis with mean marker expression of the neighbouring immune cells (`IL7R`, `CD8A`, `GZMB/H/K`, `MS4A1`, `MZB1`, and `CD68`/`LYZ` as a myeloid reference). The last cell defines helpers for Voronoi maps of single cores. Outputs go to `outs_pooled_decile_ols/`.

---

## Key `obs` columns

| Column | Set in | Content |
|---|---|---|
| `batch` | Step 1 | Slide (WS, TMA1 to TMA7_2) |
| `sample` | Step 1 | Core selection name from Xenium Explorer |
| `General_celltype` | Step 2 | Tumor, immune, stromal or muscle |
| `Detailed_celltype` | Steps 6 and 8 | Detailed cell type and tumor state (reference cells only) |
| `predictions_scanvi` | Step 9 | Transferred cell type for every cell |
| `leiden_nhood` | Step 11 | Niche cluster on the subsampled cells |
| `leiden_nhood_v2`, `leiden_nhood_scanVI` | Step 11 | Niche cluster for every cell |
| `leiden_nhood_scanVI_annotation` | Step 12 | Niche name |
| `detailed_cores` | external | Per-core ID used in Steps 13 and 14 |

---

## Using the trained models

The models can be loaded with scvi-tools, provided the AnnData has the same 480 genes and the fields used at setup.

```python
import scvi
model = scvi.model.SCANVI.load("scanvi_model", adata=adata)
labels = model.predict(adata)                 # hard labels
probs = model.predict(adata, soft=True)       # label probabilities
```

To map new data onto the cell-type reference, follow the query part of Step 9 (`SCANVI.prepare_query_anndata` and `SCANVI.load_query_data`). `scvi_model/` and `scanvi_query_model/` are written by Step 9 but are not included here.

---

## Notes before running

- The per-sample tumor files used as input to Step 7.1 are not produced by any script in this repository. Split the Step 3 tumor object by `sample` into one `.h5ad` per sample to recreate them.
- The Step 7 shell scripts and `Step7_2_...py` contain absolute paths on the DKFZ cluster (`/omics/odcf/...`) and LSF settings (16 cores, 200 GB). Change them for your system.
- `detailed_cores` and the `Niche_*` labels used in Steps 13 and 14 are added outside the scripts here. The mapping is in the Step 12 table above.

## Disclaimer

This repository accompanies the medRxiv preprint cited above. The code, trained models and derived files are provided for research purposes only. They are not intended for clinical or diagnostic use.

The software is provided "as is", without warranty of any kind, express or implied, including but not limited to the warranties of merchantability, fitness for a particular purpose and noninfringement. In no event shall the authors or the copyright holder be liable for any claim, damages or other liability arising from, out of or in connection with the software or its use.

Copyright © 2026 Deutsches Krebsforschungszentrum (DKFZ), Heidelberg, Germany. All rights reserved.

## Contact

Heng Luo, Division of AI in Oncology, German Cancer Research Center (DKFZ), Heidelberg.
