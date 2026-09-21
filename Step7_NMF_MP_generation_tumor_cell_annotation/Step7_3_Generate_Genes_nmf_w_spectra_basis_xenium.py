# combine_results.py
import pandas as pd
import glob

# Initialize combined data
Genes_nmf_w_basis = {}

# Load all dataset HDF5 files
for h5_file in glob.glob("*_merged.h5"):
    dataset_name = h5_file.replace("_merged.h5", "")
    print(dataset_name)
    matrix = pd.read_hdf(h5_file, key="programs")
    rds_name = f"{dataset_name}_rank3_30_nruns10.RDS"
    Genes_nmf_w_basis[rds_name] = matrix

print(Genes_nmf_w_basis.keys())
# Save to final HDF5
with pd.HDFStore("Genes_nmf_w_spectra_basis_xenium33.h5", mode="w") as store:
    for name, matrix in Genes_nmf_w_basis.items():
        store.put(name, matrix)
