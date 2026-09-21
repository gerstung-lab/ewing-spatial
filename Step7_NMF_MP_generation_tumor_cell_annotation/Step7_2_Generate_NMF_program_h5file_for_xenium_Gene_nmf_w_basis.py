# process_sample.py
import sys
import argparse
import pandas as pd
from cnmf import cNMF
import os
import numpy as np


parser = argparse.ArgumentParser()
parser.add_argument('--output_dir', type=str, required=True, help='CNMF output folder')
parser.add_argument('--dataset', type=str, required=True, help='dataset name')
parser.add_argument('--celltype', type=str, required=True, help='celltype abbreviation')
args = parser.parse_args()

celltype = args.celltype
# Accept dataset name as a command-line argument
dataset_name = args.dataset

output_dir = args.output_dir
all_k_programs = []

# K ranges from 3 to 20 (as in your code)
for k in range(3, 21):
        # Construct file path
            cnmf_obj = cNMF(output_dir=output_dir, name=dataset_name)
            cnmf_obj.consensus(
                k=k, 
                density_threshold=0.1, 
                show_clustering=False, 
                close_clustergram_fig=False
            )
            spectra_file = os.path.join(
                output_dir,
                f"{dataset_name}/{dataset_name}.spectra.k_{k}.dt_0_1.consensus.txt"
            )

            # Skip missing files
            if not os.path.exists(spectra_file):
                print(f"⚠️ File not found: {spectra_file}")
                continue

            # Load data
            gep_matrix = pd.read_csv(spectra_file, sep="\t", index_col=0)

            # Check for NaNs
            if gep_matrix.isna().sum().sum() > 0:
                print(f"⚠️ NaN values detected in K={k}. Skipping.")
                continue

            # Transpose if needed
            if gep_matrix.shape[0] == k:
                gep_matrix = gep_matrix.T

            # Rename columns
            program_cols = [f"{dataset_name}_rank3_30_nruns10.RDS.{k}.{p+1}" for p in range(k)]
            gep_matrix.columns = program_cols

            all_k_programs.append(gep_matrix)

            continue

# Save merged matrix for this dataset to HDF5
merged_matrix = pd.concat(all_k_programs, axis=1)
merged_matrix.to_hdf(f"/omics/odcf/analysis/OE0606_projects/xenium_projects/2024_09_Ewing_Scarcoma_project_HL/NMF/cNMF_EwS_kitz_basel_muenster_xenium_nucleus_only/{celltype}/NMF_programs_k3_21/{dataset_name}_merged.h5", key="programs")