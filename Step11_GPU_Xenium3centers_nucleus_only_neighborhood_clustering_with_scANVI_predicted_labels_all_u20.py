import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
import seaborn as sns

import scanpy as sc
import squidpy as sq

import matplotlib.colors as mcolors

adata_scanvi = sc.read_h5ad("adata_scANVI_processed_with_Delaunay.h5ad")


import torch
import scvi

# Load the SCANVI model
scanvi_model = scvi.model.SCANVI.load("scanvi_model",adata = adata_scanvi)

y_pred = scanvi_model.predict(adata_scanvi, soft=True)
y_ind = y_pred.values == y_pred.values.max(1)[:,np.newaxis] + 0

nhood = (adata_scanvi.obsp['spatial_connectivities'].dot(y_pred.values) + y_pred.values ) / (np.array(adata_scanvi.obsp['spatial_connectivities'].sum(1))+1)

import scipy.sparse

step2 = (adata_scanvi.obsp['spatial_connectivities'].dot(adata_scanvi.obsp['spatial_connectivities']) > 0) - adata_scanvi.obsp['spatial_connectivities'] - scipy.sparse.diags(np.repeat(1, adata_scanvi.shape[0]))
step2 = step2.maximum(0)

nhood2 = step2.dot(nhood) / np.array(step2.sum(1))

nhood2 = np.nan_to_num(nhood2)

idx = adata_scanvi[adata_scanvi.X.sum(1)>0].obs.groupby('sample').sample(2000, replace=True).index.unique()
idx = adata_scanvi.obs.index.isin(idx)
every=1

ndata = adata_scanvi[idx][::every,].copy()

ndata.obsm['X_nhood'] = np.concatenate([nhood[idx][::every], nhood2[idx][::every]], axis=1)

nhood = (adata_scanvi.obsp['spatial_connectivities'].dot(y_ind) + y_ind ).astype(np.uint) #/ (np.array(adata.obsp['spatial_connectivities'].sum(1))+1)

nhood2 = step2.dot(y_ind).astype(np.uint)

shood = scipy.sparse.csr_matrix(np.concatenate( [nhood, nhood2], axis=1),dtype = np.uint, shape=(nhood.shape[0], adata_scanvi.shape[1]) )

ndata.layers['counts_nhood'] = shood[idx][::every]

ndata

sc.pp.neighbors(ndata, use_rep="X_nhood",metric='cosine')
sc.tl.umap(ndata, min_dist=0.3)

sc.tl.leiden(ndata, key_added="leiden_nhood", resolution=0.3)

scvi.model.SCVI.setup_anndata(
    ndata,
    layer="counts_nhood",    
    labels_key = 'leiden_nhood'
)

nodel = scvi.model.SCVI(ndata, gene_likelihood='poisson', n_hidden=16, n_latent=8, n_layers=1)

nodel.train(max_epochs=250)

nodel.save('scvi_niche_model', overwrite=True)

latent = nodel.get_latent_representation()
ndata.obsm["X_scVI_nhood"] = latent

sc.pp.neighbors(ndata, use_rep="X_scVI_nhood")
sc.tl.umap(ndata, min_dist=0.3)

scanvi_nodel = scvi.model.SCANVI.from_scvi_model(nodel, "Unknown")

scanvi_nodel.train()

scanvi_nodel.save('scanvi_niche_model', overwrite=True)

adata_scanvi.obs['leiden_nhood'] = '0'

adata_scanvi.obs['leiden_nhood'] = pd.Categorical(adata_scanvi.obs['leiden_nhood'], categories=list(ndata.obs.leiden_nhood.cat.categories))

adata_scanvi.layers['counts_nhood'] = shood

adata_scanvi.layers

scvi.model.SCVI.setup_anndata(
    adata_scanvi,
    layer="counts_nhood",    
    labels_key = 'leiden_nhood'
)

n_pred = scanvi_nodel.predict(adata_scanvi, soft=True)

n_hat = scanvi_nodel.predict(adata_scanvi)

adata_scanvi.obs['leiden_nhood_scanVI'] = pd.Categorical(n_hat, categories=np.arange(n_hat.astype('int').max()+1).astype('str'))

adata_scanvi.obs['leiden_nhood_v2'] = pd.Categorical(n_hat, categories=np.arange(n_hat.astype('int').max()+1).astype('str'))

adata_scanvi.obs['leiden_nhood_scanVI'] = adata_scanvi.obs['leiden_nhood_scanVI'].cat.rename_categories( 'niche_' + adata_scanvi.obs['leiden_nhood_scanVI'].cat.categories)

adata_scanvi.write_h5ad('adata_scANVI_processed_with_niche_clusters.h5ad')

