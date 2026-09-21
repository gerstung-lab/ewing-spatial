import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
import seaborn as sns

import anndata as ad
import scanpy as sc
import squidpy as sq
import scipy.sparse as sp

adata= sc.read_h5ad('adata_merged_sample_assigned_with_general_celltype_annotation_stromal_u20.h5ad')


def get_leiden(adata, draw=False):
    adata1 = adata
    sc.pp.normalize_total(adata1)
    sc.pp.log1p(adata1)
    sc.pp.pca(adata1)
    # if not sp.issparse(adata1.X):
    #     adata1.obsm['X_sparse'] = sp.csr_matrix(adata1.X)

    sc.pp.neighbors(adata1)
    sc.tl.umap(adata1)
    # Perform Leiden clustering
    sc.tl.leiden(adata1, resolution=1.3)
    
    return adata1


adata1 = get_leiden(adata)

sc.tl.rank_genes_groups(adata1, 'leiden', key_added='t-test')
sc.tl.rank_genes_groups(adata1, 'leiden', method='wilcoxon',key_added='wilcoxon')
sc.tl.rank_genes_groups(adata1, 'leiden', method='logreg',key_added='logreg')

adata1.write_h5ad('adata_merged_sample_assigned_stromal_leiden1d3_with_Xpca_rankgg_twl_u20.h5ad')