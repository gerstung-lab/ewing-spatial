import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
import seaborn as sns

import scanpy as sc
import squidpy as sq

import matplotlib.colors as mcolors

adata = sc.read_h5ad("adata_scANVI_processed.h5ad")

# Define the forbidden substrings (case-insensitive)
forbidden_substrings = ['Shifted', 'shifted', 'folded', 'ctrl','Not assigned','TMA14_01','TMA15_01','TMA16_01']
pattern = '|'.join(forbidden_substrings)  # Combine into regex pattern: 'Shifted|shifted|folded|ctrl'

# Create a mask to keep rows NOT matching any forbidden substring
keep_mask = ~adata.obs['sample'].str.contains(pattern, case=False, na=False)

# Subset the AnnData object to retain only desired cells
adata_scanvi = adata[keep_mask].copy()  # Use .copy() to avoid modifying the original

adata_scanvi

adata_scanvi.obs.batch.unique()

adata_scanvi.obsm['X_spatial'] = adata_scanvi.obsm['spatial']
X_spatial = adata_scanvi.obsm['X_spatial']
adata_scanvi.obsm['X_spatial'][:,0] += adata_scanvi.obsm['X_spatial'][:,0].max() * adata_scanvi.obs.batch.cat.codes

adata_scanvi.obsm['X_spatial'][:,1].max()

sq.gr.spatial_neighbors(adata_scanvi, radius=100, spatial_key='X_spatial', delaunay=True, coord_type="generic")

mask = adata_scanvi.obsp['spatial_distances'] > 100
adata_scanvi.obsp['spatial_distances'][mask] = 0
adata_scanvi.obsp['spatial_distances'].eliminate_zeros()       
adata_scanvi.obsp['spatial_connectivities'][mask] = 0
adata_scanvi.obsp['spatial_connectivities'].eliminate_zeros()

adata_scanvi.obsm['X_spatial']

adata_scanvi.obsp['spatial_distances'][1000].data

np.quantile(adata_scanvi.obsp['spatial_distances'].data, np.arange(0,1.05,0.1))

adata_scanvi.obsp['spatial_distances'][0].data

adata_scanvi.obs['sample'].value_counts()

adata_scanvi

adata_scanvi.write_h5ad('adata_scANVI_processed_with_Delaunay.h5ad')