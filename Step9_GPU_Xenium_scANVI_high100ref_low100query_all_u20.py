import os

import anndata
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scrublet as scr
import scvi
import seaborn as sns
import torch

scvi.settings.seed = 0
print("Last run with scvi-tools version:", scvi.__version__)

sc.set_figure_params(figsize=(6, 6), frameon=False)
sns.set_theme()
torch.set_float32_matmul_precision("high")

adata_ref = sc.read_h5ad('adata_merge_back_tumhigh100_u20_imm_str_mus_sample_assigned_with_detailed_or_per_sample_based_7MPs_annotation.h5ad')

# adata_query = sc.read_h5ad('/omics/odcf/analysis/OE0606_projects/xenium_projects/2024_09_Ewing_Scarcoma_project_HL/objects/nucleus_only/integrated_analysis_2024summer/EwS_xenium_merge_WS191_TMA_14_15_16_nucleus_only_post_qc_filter_raw_tumor_only_no_tonsil_low_counts_100.h5ad')
#adata_query = adata_query[adata_query.obs.total_counts < 100].copy()


# adata_query.obs['General_celltype'] = 'unassgined'
# adata_query.obs['Detailed_celltype'] = 'unassgined'

# adata_ref.obs['count_quality'] = 'high'
# adata_query.obs['count_quality'] = 'low'



adata_ref.layers["counts"] = adata_ref.X.copy()

scvi.model.SCVI.setup_anndata(adata_ref, batch_key="sample", layer="counts")

scvi_model = scvi.model.SCVI(
    adata_ref,
    use_layer_norm="both",
    use_batch_norm="none",
    encode_covariates=True,
    dropout_rate=0.2,
    n_layers=2,
    dispersion ='gene-batch',
    gene_likelihood = 'nb'
)
scvi_model.train()
scvi_model.save('scvi_model', overwrite=True)

SCANVI_LABELS_KEY = "labels_scanvi"

adata_ref.obs[SCANVI_LABELS_KEY] = adata_ref.obs["Detailed_celltype"].values

scanvi_ref = scvi.model.SCANVI.from_scvi_model(
    scvi_model,
    unlabeled_category="Unknown",
    labels_key=SCANVI_LABELS_KEY,
)

scanvi_ref.train(max_epochs=50, n_samples_per_label=500)

scanvi_ref.save('scanvi_model', overwrite=True)

SCANVI_LATENT_KEY = "X_scANVI"

adata_ref.obsm[SCANVI_LATENT_KEY] = scanvi_ref.get_latent_representation()
sc.pp.neighbors(adata_ref, use_rep=SCANVI_LATENT_KEY)
sc.tl.umap(adata_ref)

adata_ref.write_h5ad('adata_ref_scANVI_processed.h5ad')



# scanvi_ref = scvi.model.SCANVI.load('/omics/odcf/analysis/OE0606_projects/xenium_projects/2024_09_Ewing_Scarcoma_project_HL/objects/nucleus_only/analysis_for_publication/Model_scANVI_EwS_xenium3centers_nucleus_only_7MPs_high100ref_nb_oldtumhigh100_noEWING2008_u20',adata=adata_ref)

adata_query = sc.read_h5ad('adata_merged_sample_assigned_post_qc_filter_u20.h5ad')
#adata_query = adata_query[adata_query.obs.total_counts < 100].copy()

adata_query.layers["counts"] = adata_query.X.copy()
adata_query = adata_query[:, adata_ref.var_names].copy()

scvi.model.SCANVI.prepare_query_anndata(adata_query, scanvi_ref)

scanvi_query = scvi.model.SCANVI.load_query_data(adata_query, scanvi_ref)

scanvi_query.train(
    max_epochs=100,
    plan_kwargs={"weight_decay": 0.0},
    check_val_every_n_epoch=10,
)

scanvi_query.save('scanvi_query_model', overwrite=True)


SCANVI_PREDICTIONS_KEY = "predictions_scanvi"

adata_query.obsm[SCANVI_LATENT_KEY] = scanvi_query.get_latent_representation()
adata_query.obs[SCANVI_PREDICTIONS_KEY] = scanvi_query.predict()

full_predictions = scanvi_query.predict(adata_query)

adata_query.obs[SCANVI_PREDICTIONS_KEY] = full_predictions

full_predictions_soft = scanvi_query.predict(adata_query, soft = True)
full_predictions_soft.to_csv('Full_prediction_soft_scANVI.csv')

sc.pp.neighbors(adata_query, use_rep=SCANVI_LATENT_KEY)
sc.tl.umap(adata_query)
adata_query.write_h5ad('adata_scANVI_processed.h5ad')
