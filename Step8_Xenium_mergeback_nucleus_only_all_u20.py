import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import anndata as ad
import scanpy as sc
import squidpy as sq

adata_tumor = sc.read_h5ad('adata_merged_sample_assigned_with_general_celltype_annotation_tumor.h5ad')


# Define the list of samples to exclude
samples_to_exclude = ['TMA14_01', 'TMA15_01', 'TMA16_01', 
                      'IIa_Kidney_ctrl', 'IIIa_Muscle_ctrl', 
                      'IVa_Breast_ctrl', 'Ia_E2_13327#10_folded',
                      'Not assigned','IIIa_Shifted','IVa_Shifted',
                      'IVa_Shifted_2',]

# Create a boolean mask for cells NOT in the exclusion list
retain_mask = ~adata_tumor.obs['sample'].isin(samples_to_exclude)

# Subset the AnnData object using the mask
adata_tumor = adata_tumor[retain_mask, :].copy()  # .copy() to avoid chain indexing issues

adata_tumor.raw = adata_tumor  # keep full dimension safe

adata_tumor = adata_tumor[adata_tumor.obs.total_counts >= 100].copy()
adata_tumor = adata_tumor[adata_tumor.obs.n_genes_by_counts > 20, :].copy()


adata_immune = sc.read_h5ad('adata_merged_sample_assigned_with_general_celltype_annotation_immune.h5ad')
adata_stroma = sc.read_h5ad('adata_merged_sample_assigned_with_general_celltype_annotation_stromal.h5ad')
adata_muscle = sc.read_h5ad('adata_merged_sample_assigned_with_general_celltype_annotation_muscle.h5ad')
adata_immune_annotated = sc.read_h5ad('adata_merged_sample_assigned_immune_leiden1d3_with_Xpca_rankgg_twl_u20.h5ad')
adata_stroma_annotated = sc.read_h5ad('adata_merged_sample_assigned_stromal_leiden1d3_with_Xpca_rankgg_twl_u20.h5ad')

metaprograms = pd.read_csv("final_python_based_mp_list15_iamin10_iamax5_iemin5_MII5_MIC5_MGZ5.csv")

# Rename metaprogram columns
new_columns = [
    "MP_1":  "MP1 Fusion activity",
    "MP_2":  "MP2.1 Cell cycle (G2M)",
    "MP_3":  "LQMP1 Myeloid adjacent",
    "MP_4":  "MP3.1 Stress",
    "MP_5":  "MP2.2 Cell cycle (G1S)",
    "MP_6":  "LQMP2 Endothelial adjacent",
    "MP_7":  "MP4 Protein regulation",
    "MP_8":  "MP3.2 Hypoxia",
    "MP_9":  "MP5 IFN",
    "MP_10": "Residual program 1",
    "MP_11": "Residual program 2",
    "MP_12": "Residual program 3",
]

metaprograms.columns = new_columns

# Define metaprogram gene lists
mp_gene_lists = {
    'MP1_Fusion_activity': metaprograms['MP1 Fusion activity'].tolist(),
    'MP2_1_Cell_cycle_G2M': metaprograms['MP2.1 Cell cycle (G2M)'].tolist(),
    'LQMP1_Myeloid(contamination)': metaprograms['LQMP1 Myeloid adjacent'].tolist(),
    'MP3_1_Stress': metaprograms['MP3.1 Stress'].tolist(),
    'MP2_2_Cell_cycle_G1S': metaprograms['MP2.2 Cell cycle (G1S)'].tolist(),
    'LQMP2_Endothelial(contamination)': metaprograms['LQMP2 Endothelial adjacent'].tolist(),
    'MP4_Protein_regulation': metaprograms['MP4 Protein regulation'].tolist(),
    'MP3_2_Hypoxia': metaprograms['MP3.2 Hypoxia'].tolist(),
    'MP5_IFN': metaprograms['MP5 IFN'].tolist()
}

# Define tumor-relevant metaprograms and their cell type mappings
tumor_meta_programs = {
    'MP1_Fusion_activity_score': 'EwS tumor cell(Fusion activity)',
    'MP2_1_Cell_cycle_G2M_score': 'EwS tumor cell(Cell cycle)',
    'MP3_1_Stress_score': 'EwS tumor cell(Stress,hypoxia)',
    'MP2_2_Cell_cycle_G1S_score': 'EwS tumor cell(Cell cycle)',
    'MP4_Protein_regulation_score': 'EwS tumor cell(Protein regulation)',
    'MP3_2_Hypoxia_score': 'EwS tumor cell(Stress,hypoxia)',
    'MP5_IFN_score': 'EwS tumor cell(IFN)'
}

# Initialize Detailed_celltype column
adata_tumor.obs['Detailed_celltype'] = adata_tumor.obs['General_celltype'].astype('category')

# Add new categories for tumor subtypes
new_categories = set(tumor_meta_programs.values())
adata_tumor.obs['Detailed_celltype'] = adata_tumor.obs['Detailed_celltype'].cat.add_categories(list(new_categories))

# Process each sample individually
for sample_id in adata_tumor.obs['sample'].unique():
    # Subset to current sample
    sample_mask = adata_tumor.obs['sample'] == sample_id
    adata_sample = adata_tumor[sample_mask].copy()
    
    # Calculate scores for all metaprograms in this sample
    for mp_name, gene_list in mp_gene_lists.items():
        score_name = f"{mp_name}_score"
        sc.tl.score_genes(adata_sample, gene_list=gene_list, score_name=score_name)
    
    # Identify tumor cells in this sample
    tumor_mask_sample = adata_sample.obs['General_celltype'] == 'Tumor cell'
    
    if tumor_mask_sample.sum() > 0:  # Only proceed if tumor cells exist
        # Get scores for tumor-relevant metaprograms
        ews_scores = adata_sample.obs.loc[tumor_mask_sample, tumor_meta_programs.keys()]
        
        # Determine highest scoring metaprogram per cell
        highest_mp = ews_scores.idxmax(axis=1)
        new_celltypes = highest_mp.map(tumor_meta_programs)
        
        # Update Detailed_celltype in original object
        cell_indices = new_celltypes.index
        adata_tumor.obs.loc[cell_indices, 'Detailed_celltype'] = new_celltypes.values

# Optional: Remove unused categories to clean up
adata_tumor.obs['Detailed_celltype'] = adata_tumor.obs['Detailed_celltype'].cat.remove_unused_categories()
adata_immune.obs['Detailed_celltype'] = adata_immune_annotated.obs['Detailed_celltype']
adata_stroma.obs['Detailed_celltype'] = adata_stroma_annotated.obs['Detailed_celltype']
adata_muscle.obs['Detailed_celltype'] = 'Muscle cell'

adata = {"tumor": adata_tumor, "immune": adata_immune, "stroma": adata_stroma, "muscle": adata_muscle}
adata = ad.concat(adata, label="dataset_names",  join="outer")

adata.write_h5ad('adata_merge_back_tumhigh100_u20_imm_str_mus_sample_assigned_with_detailed_or_per_sample_based_7MPs_annotation.h5ad')
