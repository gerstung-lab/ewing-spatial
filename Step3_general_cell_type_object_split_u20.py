import os
import anndata as ad
import scanpy as sc
import pandas as pd

adata = sc.read_h5ad('adata_merged_sample_assigned_leiden1d3_with_Xpca_rankgg_twl_u20_with_general_celltype_annotation.h5ad')


adata_raw = sc.read_h5ad('adata_merged_sample_assigned_post_qc_filter_u20.h5ad')

adata_raw.obs['General_celltype'] = adata.obs['General_celltype']

# Step 1: Create main subsets
adata_stromal = adata_raw[adata_raw.obs['General_celltype'] == 'Stromal cell', :].copy()
adata_tumor = adata_raw[adata_raw.obs['General_celltype'] == 'Tumor cell', :].copy()
adata_immune = adata_raw[adata_raw.obs['General_celltype'] == 'Immune cell', :].copy()
adata_muscle = adata_raw[adata_raw.obs['General_celltype'] == 'Muscle cell', :].copy()

# # Step 2: Save main subsets
adata_stromal.write_h5ad('adata_merged_sample_assigned_with_general_celltype_annotation_stromal_u20.h5ad')
adata_tumor.write_h5ad('adata_merged_sample_assigned_with_general_celltype_annotation_tumor_u20.h5ad')
adata_immune.write_h5ad('adata_merged_sample_assigned_with_general_celltype_annotation_immune_u20.h5ad')
adata_muscle.write_h5ad('adata_merged_sample_assigned_with_general_celltype_annotation_muscle_u20.h5ad')
