import numpy as np
import pandas as pd

import matplotlib.pyplot as plt
import seaborn as sns

import anndata as ad
import scanpy as sc
import squidpy as sq
import scipy.sparse as sp


adata_WS = sc.read_h5ad('adata_WS.h5ad')

adata_TMA1 = sc.read_h5ad('adata_TMA1.h5ad')
adata_TMA2 = sc.read_h5ad('adata_TMA2.h5ad')
adata_TMA3 = sc.read_h5ad('adata_TMA3.h5ad')

adata_TMA4_1 = sc.read_h5ad('adata_TMA4_1.h5ad')
adata_TMA4_2 = sc.read_h5ad('adata_TMA4_2.h5ad')

adata_TMA5_1 = sc.read_h5ad('adata_TMA5_1.h5ad')
adata_TMA5_2 = sc.read_h5ad('adata_TMA5_2.h5ad')

adata_TMA6_1 = sc.read_h5ad('adata_TMA6_1.h5ad')
adata_TMA6_2 = sc.read_h5ad('adata_TMA6_2.h5ad')

adata_TMA7_1 = sc.read_h5ad('adata_TMA7_1.h5ad')
adata_TMA7_2 = sc.read_h5ad('adata_TMA7_2.h5ad')

adata_WS.obsm["spatial"] = adata_WS191.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()
adata_TMA1.obsm["spatial"] = adata_TMA1.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()
adata_TMA2.obsm["spatial"] = adata_TMA2.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()
adata_TMA3.obsm["spatial"] = adata_TMA3.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()
adata_TMA4_1.obsm["spatial"] = adata_TMA4_1.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()
adata_TMA4_2.obsm["spatial"] = adata_TMA4_2.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()
adata_TMA5_1.obsm["spatial"] = adata_TMA5_1.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()
adata_TMA5_2.obsm["spatial"] = adata_TMA5_2.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()
adata_TMA6_1.obsm["spatial"] = adata_TMA6_1.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()
adata_TMA6_2.obsm["spatial"] = adata_TMA6_2.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()
adata_TMA7_1.obsm["spatial"] = adata_TMA7_1.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()
adata_TMA7_2.obsm["spatial"] = adata_TMA7_2.obs[["nucleus_centroid_x", "nucleus_centroid_y"]].copy().to_numpy()

adata_WS.obs['cell_id'] = adata_WS.obs_names
adata_TMA1.obs['cell_id'] = adata_TMA1.obs_names
adata_TMA2.obs['cell_id'] = adata_TMA2.obs_names
adata_TMA3.obs['cell_id'] = adata_TMA3.obs_names
adata_TMA4_1.obs['cell_id'] = adata_TMA4_1.obs_names
adata_TMA4_2.obs['cell_id'] = adata_TMA4_2.obs_names
adata_TMA5_1.obs['cell_id'] = adata_TMA5_1.obs_names
adata_TMA5_2.obs['cell_id'] = adata_TMA5_2.obs_names
adata_TMA6_1.obs['cell_id'] = adata_TMA6_1.obs_names
adata_TMA6_2.obs['cell_id'] = adata_TMA6_2.obs_names
adata_TMA7_1.obs['cell_id'] = adata_TMA7_1.obs_names
adata_TMA7_2.obs['cell_id'] = adata_TMA7_2.obs_names

adata_WS.obs['batch'] = 'WS'
adata_TMA1.obs['batch'] = 'TMA1'
adata_TMA2.obs['batch'] = 'TMA2'
adata_TMA3.obs['batch'] = 'TMA3'
adata_TMA4_1.obs['batch'] = 'TMA4_1'
adata_TMA4_2.obs['batch'] = 'TMA4_2'
adata_TMA5_1.obs['batch'] = 'TMA5_1'
adata_TMA5_2.obs['batch'] = 'TMA5_2'
adata_TMA6_1.obs['batch'] = 'TMA6_1'
adata_TMA6_2.obs['batch'] = 'TMA6_2'
adata_TMA7_1.obs['batch'] = 'TMA7_1'
adata_TMA7_2.obs['batch'] = 'TMA7_2'

sc.pp.calculate_qc_metrics(adata_WS, percent_top=(10, 20, 50, 150), inplace=True)
sc.pp.calculate_qc_metrics(adata_TMA1, percent_top=(10, 20, 50, 150), inplace=True)
sc.pp.calculate_qc_metrics(adata_TMA2, percent_top=(10, 20, 50, 150), inplace=True)
sc.pp.calculate_qc_metrics(adata_TMA3, percent_top=(10, 20, 50, 150), inplace=True)
sc.pp.calculate_qc_metrics(adata_TMA4_1, percent_top=(10, 20, 50, 150), inplace=True)
sc.pp.calculate_qc_metrics(adata_TMA4_2, percent_top=(10, 20, 50, 150), inplace=True)
sc.pp.calculate_qc_metrics(adata_TMA5_1, percent_top=(10, 20, 50, 150), inplace=True)
sc.pp.calculate_qc_metrics(adata_TMA5_2, percent_top=(10, 20, 50, 150), inplace=True)
sc.pp.calculate_qc_metrics(adata_TMA6_1, percent_top=(10, 20, 50, 150), inplace=True)
sc.pp.calculate_qc_metrics(adata_TMA6_2, percent_top=(10, 20, 50, 150), inplace=True)
sc.pp.calculate_qc_metrics(adata_TMA7_1, percent_top=(10, 20, 50, 150), inplace=True)
sc.pp.calculate_qc_metrics(adata_TMA7_2, percent_top=(10, 20, 50, 150), inplace=True)

adata_WS.layers['raw_counts'] = adata_WS.X
adata_TMA1.layers['raw_counts'] = adata_TMA1.X
adata_TMA2.layers['raw_counts'] = adata_TMA2.X
adata_TMA3.layers['raw_counts'] = adata_TMA3.X
adata_TMA4_1.layers['raw_counts'] = adata_TMA4_1.X
adata_TMA4_2.layers['raw_counts'] = adata_TMA4_2.X
adata_TMA5_1.layers['raw_counts'] = adata_TMA5_1.X
adata_TMA5_2.layers['raw_counts'] = adata_TMA5_2.X
adata_TMA6_1.layers['raw_counts'] = adata_TMA6_1.X
adata_TMA6_2.layers['raw_counts'] = adata_TMA6_2.X
adata_TMA7_1.layers['raw_counts'] = adata_TMA7_1.X
adata_TMA7_2.layers['raw_counts'] = adata_TMA7_2.X

adata_WS.obs['sample'] = 'WS'


import os

# Define the folder path
folder_path = 'EwS_TMA1_sub_selections/'

# Iterate over all CSV files in the folder
for filename in os.listdir(folder_path):
    if filename.endswith('_cells_stats.csv'):
        # Extract the selection name from the filename
        selection_name = filename.replace('_cells_stats.csv', '')

        # Read the CSV file with error handling, skipping the first two rows
        file_path = os.path.join(folder_path, filename)
        try:
            # Attempt to read the CSV file, skipping the first two rows
            cell_of_interest_df = pd.read_csv(file_path, skiprows=2)

            # Check if the required column 'cell_id' exists
            if 'Cell ID' not in cell_of_interest_df.columns:
                print(f"Column 'Cell ID' not found in {filename}. Skipping this file.")
                continue

            # Extract the cell IDs
            cells_of_interest = cell_of_interest_df['Cell ID'].tolist()

            # Create a boolean mask for the cells in adata1
            mask = adata_TMA1.obs.index.isin(cells_of_interest)

            # Add this mask as a new column in adata1.obs
            column_name = f'cells_of_interest_{selection_name}'
            adata_TMA1.obs[column_name] = mask

        except pd.errors.ParserError as e:
            print(f"Error reading {filename}: {e}")
        except Exception as e:
            print(f"Unexpected error with {filename}: {e}")

adata_TMA1.obs['sample'] = pd.NA

# Step 2: Iterate through the mask columns and assign the region
for column in adata_TMA1.obs.columns:
    if column.startswith('cells_of_interest_Selection_'):
        # Extract the selection identifier (e.g., 'TC5')
        region = column.replace('cells_of_interest_Selection_', '')
        # Assign this region to the 'anatomical_region' column where the mask is True
        adata_TMA1.obs.loc[adata_TMA1.obs[column], 'sample'] = region

# Step 3: Assign 'not selected' to cells without anatomical region information
adata_TMA1.obs['sample'].fillna('Not assigned', inplace=True)

# Optionally, remove the individual mask columns
adata_TMA1.obs.drop(columns=[col for col in adata_TMA1.obs.columns if col.startswith('cells_of_interest_Selection_')], inplace=True)
####################################################################
# Define the folder path
folder_path = 'EwS_TMA2_sub_selections/'

# Iterate over all CSV files in the folder
for filename in os.listdir(folder_path):
    if filename.endswith('_cells_stats.csv'):
        # Extract the selection name from the filename
        selection_name = filename.replace('_cells_stats.csv', '')

        # Read the CSV file with error handling, skipping the first two rows
        file_path = os.path.join(folder_path, filename)
        try:
            # Attempt to read the CSV file, skipping the first two rows
            cell_of_interest_df = pd.read_csv(file_path, skiprows=2)

            # Check if the required column 'cell_id' exists
            if 'Cell ID' not in cell_of_interest_df.columns:
                print(f"Column 'Cell ID' not found in {filename}. Skipping this file.")
                continue

            # Extract the cell IDs
            cells_of_interest = cell_of_interest_df['Cell ID'].tolist()

            # Create a boolean mask for the cells in adata1
            mask = adata_TMA2.obs.index.isin(cells_of_interest)

            # Add this mask as a new column in adata1.obs
            column_name = f'cells_of_interest_{selection_name}'
            adata_TMA2.obs[column_name] = mask

        except pd.errors.ParserError as e:
            print(f"Error reading {filename}: {e}")
        except Exception as e:
            print(f"Unexpected error with {filename}: {e}")

adata_TMA2.obs['sample'] = pd.NA

# Step 2: Iterate through the mask columns and assign the region
for column in adata_TMA2.obs.columns:
    if column.startswith('cells_of_interest_Selection_'):
        # Extract the selection identifier (e.g., 'TC5')
        region = column.replace('cells_of_interest_Selection_', '')
        # Assign this region to the 'anatomical_region' column where the mask is True
        adata_TMA2.obs.loc[adata_TMA2.obs[column], 'sample'] = region

# Step 3: Assign 'not selected' to cells without anatomical region information
adata_TMA2.obs['sample'].fillna('Not assigned', inplace=True)

# Optionally, remove the individual mask columns
adata_TMA2.obs.drop(columns=[col for col in adata_TMA2.obs.columns if col.startswith('cells_of_interest_Selection_')], inplace=True)
####################################################################
# Define the folder path
folder_path = 'EwS_TMA3_sub_selections/'

# Iterate over all CSV files in the folder
for filename in os.listdir(folder_path):
    if filename.endswith('_cells_stats.csv'):
        # Extract the selection name from the filename
        selection_name = filename.replace('_cells_stats.csv', '')

        # Read the CSV file with error handling, skipping the first two rows
        file_path = os.path.join(folder_path, filename)
        try:
            # Attempt to read the CSV file, skipping the first two rows
            cell_of_interest_df = pd.read_csv(file_path, skiprows=2)

            # Check if the required column 'cell_id' exists
            if 'Cell ID' not in cell_of_interest_df.columns:
                print(f"Column 'Cell ID' not found in {filename}. Skipping this file.")
                continue

            # Extract the cell IDs
            cells_of_interest = cell_of_interest_df['Cell ID'].tolist()

            # Create a boolean mask for the cells in adata1
            mask = adata_TMA3.obs.index.isin(cells_of_interest)

            # Add this mask as a new column in adata1.obs
            column_name = f'cells_of_interest_{selection_name}'
            adata_TMA3.obs[column_name] = mask

        except pd.errors.ParserError as e:
            print(f"Error reading {filename}: {e}")
        except Exception as e:
            print(f"Unexpected error with {filename}: {e}")

adata_TMA3.obs['sample'] = pd.NA

# Step 2: Iterate through the mask columns and assign the region
for column in adata_TMA3.obs.columns:
    if column.startswith('cells_of_interest_Selection_'):
        # Extract the selection identifier (e.g., 'TC5')
        region = column.replace('cells_of_interest_Selection_', '')
        # Assign this region to the 'anatomical_region' column where the mask is True
        adata_TMA3.obs.loc[adata_TMA3.obs[column], 'sample'] = region

# Step 3: Assign 'not selected' to cells without anatomical region information
adata_TMA3.obs['sample'].fillna('Not assigned', inplace=True)

# Optionally, remove the individual mask columns
adata_TMA3.obs.drop(columns=[col for col in adata_TMA3.obs.columns if col.startswith('cells_of_interest_Selection_')], inplace=True)

####################################################################
# Define the folder path
folder_path = 'EwS_TMA4_1_sub_selections/'

# Iterate over all CSV files in the folder
for filename in os.listdir(folder_path):
    if filename.endswith('_cells_stats.csv'):
        # Extract the selection name from the filename
        selection_name = filename.replace('_cells_stats.csv', '')

        # Read the CSV file with error handling, skipping the first two rows
        file_path = os.path.join(folder_path, filename)
        try:
            # Attempt to read the CSV file, skipping the first two rows
            cell_of_interest_df = pd.read_csv(file_path, skiprows=2)

            # Check if the required column 'cell_id' exists
            if 'Cell ID' not in cell_of_interest_df.columns:
                print(f"Column 'Cell ID' not found in {filename}. Skipping this file.")
                continue

            # Extract the cell IDs
            cells_of_interest = cell_of_interest_df['Cell ID'].tolist()

            # Create a boolean mask for the cells in adata1
            mask = adata_TMA4_1.obs.index.isin(cells_of_interest)

            # Add this mask as a new column in adata1.obs
            column_name = f'cells_of_interest_{selection_name}'
            adata_TMA4_1.obs[column_name] = mask

        except pd.errors.ParserError as e:
            print(f"Error reading {filename}: {e}")
        except Exception as e:
            print(f"Unexpected error with {filename}: {e}")

adata_TMA4_1.obs['sample'] = pd.NA

# Step 2: Iterate through the mask columns and assign the region
for column in adata_TMA4_1.obs.columns:
    if column.startswith('cells_of_interest_Selection_'):
        # Extract the selection identifier (e.g., 'TC5')
        region = column.replace('cells_of_interest_Selection_', '')
        # Assign this region to the 'anatomical_region' column where the mask is True
        adata_TMA4_1.obs.loc[adata_TMA4_1.obs[column], 'sample'] = region

# Step 3: Assign 'not selected' to cells without anatomical region information
adata_TMA4_1.obs['sample'].fillna('Not assigned', inplace=True)

# Optionally, remove the individual mask columns
adata_TMA4_1.obs.drop(columns=[col for col in adata_TMA4_1.obs.columns if col.startswith('cells_of_interest_Selection_')], inplace=True)

####################################################################
# Define the folder path
folder_path = 'EwS_TMA4_2_sub_selections/'

# Iterate over all CSV files in the folder
for filename in os.listdir(folder_path):
    if filename.endswith('_cells_stats.csv'):
        # Extract the selection name from the filename
        selection_name = filename.replace('_cells_stats.csv', '')

        # Read the CSV file with error handling, skipping the first two rows
        file_path = os.path.join(folder_path, filename)
        try:
            # Attempt to read the CSV file, skipping the first two rows
            cell_of_interest_df = pd.read_csv(file_path, skiprows=2)

            # Check if the required column 'cell_id' exists
            if 'Cell ID' not in cell_of_interest_df.columns:
                print(f"Column 'Cell ID' not found in {filename}. Skipping this file.")
                continue

            # Extract the cell IDs
            cells_of_interest = cell_of_interest_df['Cell ID'].tolist()

            # Create a boolean mask for the cells in adata1
            mask = adata_TMA4_2.obs.index.isin(cells_of_interest)

            # Add this mask as a new column in adata1.obs
            column_name = f'cells_of_interest_{selection_name}'
            adata_TMA4_2.obs[column_name] = mask

        except pd.errors.ParserError as e:
            print(f"Error reading {filename}: {e}")
        except Exception as e:
            print(f"Unexpected error with {filename}: {e}")

adata_TMA4_2.obs['sample'] = pd.NA

# Step 2: Iterate through the mask columns and assign the region
for column in adata_TMA4_2.obs.columns:
    if column.startswith('cells_of_interest_Selection_'):
        # Extract the selection identifier (e.g., 'TC5')
        region = column.replace('cells_of_interest_Selection_', '')
        # Assign this region to the 'anatomical_region' column where the mask is True
        adata_TMA4_2.obs.loc[adata_TMA4_2.obs[column], 'sample'] = region

# Step 3: Assign 'not selected' to cells without anatomical region information
adata_TMA4_2.obs['sample'].fillna('Not assigned', inplace=True)

# Optionally, remove the individual mask columns
adata_TMA4_2.obs.drop(columns=[col for col in adata_TMA4_2.obs.columns if col.startswith('cells_of_interest_Selection_')], inplace=True)

####################################################################
# Define the folder path
folder_path = 'EwS_TMA5_1_sub_selections/'

# Iterate over all CSV files in the folder
for filename in os.listdir(folder_path):
    if filename.endswith('_cells_stats.csv'):
        # Extract the selection name from the filename
        selection_name = filename.replace('_cells_stats.csv', '')

        # Read the CSV file with error handling, skipping the first two rows
        file_path = os.path.join(folder_path, filename)
        try:
            # Attempt to read the CSV file, skipping the first two rows
            cell_of_interest_df = pd.read_csv(file_path, skiprows=2)

            # Check if the required column 'cell_id' exists
            if 'Cell ID' not in cell_of_interest_df.columns:
                print(f"Column 'Cell ID' not found in {filename}. Skipping this file.")
                continue

            # Extract the cell IDs
            cells_of_interest = cell_of_interest_df['Cell ID'].tolist()

            # Create a boolean mask for the cells in adata1
            mask = adata_TMA5_1.obs.index.isin(cells_of_interest)

            # Add this mask as a new column in adata1.obs
            column_name = f'cells_of_interest_{selection_name}'
            adata_TMA5_1.obs[column_name] = mask

        except pd.errors.ParserError as e:
            print(f"Error reading {filename}: {e}")
        except Exception as e:
            print(f"Unexpected error with {filename}: {e}")

adata_TMA5_1.obs['sample'] = pd.NA

# Step 2: Iterate through the mask columns and assign the region
for column in adata_TMA5_1.obs.columns:
    if column.startswith('cells_of_interest_Selection_'):
        # Extract the selection identifier (e.g., 'TC5')
        region = column.replace('cells_of_interest_Selection_', '')
        # Assign this region to the 'anatomical_region' column where the mask is True
        adata_TMA5_1.obs.loc[adata_TMA5_1.obs[column], 'sample'] = region

# Step 3: Assign 'not selected' to cells without anatomical region information
adata_TMA5_1.obs['sample'].fillna('Not assigned', inplace=True)

# Optionally, remove the individual mask columns
adata_TMA5_1.obs.drop(columns=[col for col in adata_TMA5_1.obs.columns if col.startswith('cells_of_interest_Selection_')], inplace=True)

####################################################################
# Define the folder path
folder_path = 'EwS_TMA5_2_sub_selections/'

# Iterate over all CSV files in the folder
for filename in os.listdir(folder_path):
    if filename.endswith('_cells_stats.csv'):
        # Extract the selection name from the filename
        selection_name = filename.replace('_cells_stats.csv', '')

        # Read the CSV file with error handling, skipping the first two rows
        file_path = os.path.join(folder_path, filename)
        try:
            # Attempt to read the CSV file, skipping the first two rows
            cell_of_interest_df = pd.read_csv(file_path, skiprows=2)

            # Check if the required column 'cell_id' exists
            if 'Cell ID' not in cell_of_interest_df.columns:
                print(f"Column 'Cell ID' not found in {filename}. Skipping this file.")
                continue

            # Extract the cell IDs
            cells_of_interest = cell_of_interest_df['Cell ID'].tolist()

            # Create a boolean mask for the cells in adata1
            mask = adata_TMA5_2.obs.index.isin(cells_of_interest)

            # Add this mask as a new column in adata1.obs
            column_name = f'cells_of_interest_{selection_name}'
            adata_TMA5_2.obs[column_name] = mask

        except pd.errors.ParserError as e:
            print(f"Error reading {filename}: {e}")
        except Exception as e:
            print(f"Unexpected error with {filename}: {e}")

adata_TMA5_2.obs['sample'] = pd.NA

# Step 2: Iterate through the mask columns and assign the region
for column in adata_TMA5_2.obs.columns:
    if column.startswith('cells_of_interest_Selection_'):
        # Extract the selection identifier (e.g., 'TC5')
        region = column.replace('cells_of_interest_Selection_', '')
        # Assign this region to the 'anatomical_region' column where the mask is True
        adata_TMA5_2.obs.loc[adata_TMA5_2.obs[column], 'sample'] = region

# Step 3: Assign 'not selected' to cells without anatomical region information
adata_TMA5_2.obs['sample'].fillna('Not assigned', inplace=True)

# Optionally, remove the individual mask columns
adata_TMA5_2.obs.drop(columns=[col for col in adata_TMA5_2.obs.columns if col.startswith('cells_of_interest_Selection_')], inplace=True)

####################################################################
# Define the folder path
folder_path = 'EwS_TMA6_1_sub_selections/'

# Iterate over all CSV files in the folder
for filename in os.listdir(folder_path):
    if filename.endswith('_cells_stats.csv'):
        # Extract the selection name from the filename
        selection_name = filename.replace('_cells_stats.csv', '')

        # Read the CSV file with error handling, skipping the first two rows
        file_path = os.path.join(folder_path, filename)
        try:
            # Attempt to read the CSV file, skipping the first two rows
            cell_of_interest_df = pd.read_csv(file_path, skiprows=2)

            # Check if the required column 'cell_id' exists
            if 'Cell ID' not in cell_of_interest_df.columns:
                print(f"Column 'Cell ID' not found in {filename}. Skipping this file.")
                continue

            # Extract the cell IDs
            cells_of_interest = cell_of_interest_df['Cell ID'].tolist()

            # Create a boolean mask for the cells in adata1
            mask = adata_TMA6_1.obs.index.isin(cells_of_interest)

            # Add this mask as a new column in adata1.obs
            column_name = f'cells_of_interest_{selection_name}'
            adata_TMA6_1.obs[column_name] = mask

        except pd.errors.ParserError as e:
            print(f"Error reading {filename}: {e}")
        except Exception as e:
            print(f"Unexpected error with {filename}: {e}")

adata_TMA6_1.obs['sample'] = pd.NA

# Step 2: Iterate through the mask columns and assign the region
for column in adata_TMA6_1.obs.columns:
    if column.startswith('cells_of_interest_Selection_'):
        # Extract the selection identifier (e.g., 'TC5')
        region = column.replace('cells_of_interest_Selection_', '')
        # Assign this region to the 'anatomical_region' column where the mask is True
        adata_TMA6_1.obs.loc[adata_TMA6_1.obs[column], 'sample'] = region

# Step 3: Assign 'not selected' to cells without anatomical region information
adata_TMA6_1.obs['sample'].fillna('Not assigned', inplace=True)

# Optionally, remove the individual mask columns
adata_TMA6_1.obs.drop(columns=[col for col in adata_TMA6_1.obs.columns if col.startswith('cells_of_interest_Selection_')], inplace=True)

####################################################################
# Define the folder path
folder_path = 'EwS_TMA6_2_sub_selections/'

# Iterate over all CSV files in the folder
for filename in os.listdir(folder_path):
    if filename.endswith('_cells_stats.csv'):
        # Extract the selection name from the filename
        selection_name = filename.replace('_cells_stats.csv', '')

        # Read the CSV file with error handling, skipping the first two rows
        file_path = os.path.join(folder_path, filename)
        try:
            # Attempt to read the CSV file, skipping the first two rows
            cell_of_interest_df = pd.read_csv(file_path, skiprows=2)

            # Check if the required column 'cell_id' exists
            if 'Cell ID' not in cell_of_interest_df.columns:
                print(f"Column 'Cell ID' not found in {filename}. Skipping this file.")
                continue

            # Extract the cell IDs
            cells_of_interest = cell_of_interest_df['Cell ID'].tolist()

            # Create a boolean mask for the cells in adata1
            mask = adata_TMA6_2.obs.index.isin(cells_of_interest)

            # Add this mask as a new column in adata1.obs
            column_name = f'cells_of_interest_{selection_name}'
            adata_TMA6_2.obs[column_name] = mask

        except pd.errors.ParserError as e:
            print(f"Error reading {filename}: {e}")
        except Exception as e:
            print(f"Unexpected error with {filename}: {e}")

adata_TMA6_2.obs['sample'] = pd.NA

# Step 2: Iterate through the mask columns and assign the region
for column in adata_TMA6_2.obs.columns:
    if column.startswith('cells_of_interest_Selection_'):
        # Extract the selection identifier (e.g., 'TC5')
        region = column.replace('cells_of_interest_Selection_', '')
        # Assign this region to the 'anatomical_region' column where the mask is True
        adata_TMA6_2.obs.loc[adata_TMA6_2.obs[column], 'sample'] = region

# Step 3: Assign 'not selected' to cells without anatomical region information
adata_TMA6_2.obs['sample'].fillna('Not assigned', inplace=True)

# Optionally, remove the individual mask columns
adata_TMA6_2.obs.drop(columns=[col for col in adata_TMA6_2.obs.columns if col.startswith('cells_of_interest_Selection_')], inplace=True)

####################################################################
# Define the folder path
folder_path = 'EwS_TMA7_1_sub_selections/'

# Iterate over all CSV files in the folder
for filename in os.listdir(folder_path):
    if filename.endswith('_cells_stats.csv'):
        # Extract the selection name from the filename
        selection_name = filename.replace('_cells_stats.csv', '')

        # Read the CSV file with error handling, skipping the first two rows
        file_path = os.path.join(folder_path, filename)
        try:
            # Attempt to read the CSV file, skipping the first two rows
            cell_of_interest_df = pd.read_csv(file_path, skiprows=2)

            # Check if the required column 'cell_id' exists
            if 'Cell ID' not in cell_of_interest_df.columns:
                print(f"Column 'Cell ID' not found in {filename}. Skipping this file.")
                continue

            # Extract the cell IDs
            cells_of_interest = cell_of_interest_df['Cell ID'].tolist()

            # Create a boolean mask for the cells in adata1
            mask = adata_TMA7_1.obs.index.isin(cells_of_interest)

            # Add this mask as a new column in adata1.obs
            column_name = f'cells_of_interest_{selection_name}'
            adata_TMA7_1.obs[column_name] = mask

        except pd.errors.ParserError as e:
            print(f"Error reading {filename}: {e}")
        except Exception as e:
            print(f"Unexpected error with {filename}: {e}")

adata_TMA7_1.obs['sample'] = pd.NA

# Step 2: Iterate through the mask columns and assign the region
for column in adata_TMA7_1.obs.columns:
    if column.startswith('cells_of_interest_Selection_'):
        # Extract the selection identifier (e.g., 'TC5')
        region = column.replace('cells_of_interest_Selection_', '')
        # Assign this region to the 'anatomical_region' column where the mask is True
        adata_TMA7_1.obs.loc[adata_TMA7_1.obs[column], 'sample'] = region

# Step 3: Assign 'not selected' to cells without anatomical region information
adata_TMA7_1.obs['sample'].fillna('Not assigned', inplace=True)

# Optionally, remove the individual mask columns
adata_TMA7_1.obs.drop(columns=[col for col in adata_TMA7_1.obs.columns if col.startswith('cells_of_interest_Selection_')], inplace=True)

####################################################################
# Define the folder path
folder_path = 'EwS_TMA7_2_sub_selections/'

# Iterate over all CSV files in the folder
for filename in os.listdir(folder_path):
    if filename.endswith('_cells_stats.csv'):
        # Extract the selection name from the filename
        selection_name = filename.replace('_cells_stats.csv', '')

        # Read the CSV file with error handling, skipping the first two rows
        file_path = os.path.join(folder_path, filename)
        try:
            # Attempt to read the CSV file, skipping the first two rows
            cell_of_interest_df = pd.read_csv(file_path, skiprows=2)

            # Check if the required column 'cell_id' exists
            if 'Cell ID' not in cell_of_interest_df.columns:
                print(f"Column 'Cell ID' not found in {filename}. Skipping this file.")
                continue

            # Extract the cell IDs
            cells_of_interest = cell_of_interest_df['Cell ID'].tolist()

            # Create a boolean mask for the cells in adata1
            mask = adata_TMA7_2.obs.index.isin(cells_of_interest)

            # Add this mask as a new column in adata1.obs
            column_name = f'cells_of_interest_{selection_name}'
            adata_TMA7_2.obs[column_name] = mask

        except pd.errors.ParserError as e:
            print(f"Error reading {filename}: {e}")
        except Exception as e:
            print(f"Unexpected error with {filename}: {e}")

adata_TMA7_2.obs['sample'] = pd.NA

# Step 2: Iterate through the mask columns and assign the region
for column in adata_TMA7_2.obs.columns:
    if column.startswith('cells_of_interest_Selection_'):
        # Extract the selection identifier (e.g., 'TC5')
        region = column.replace('cells_of_interest_Selection_', '')
        # Assign this region to the 'anatomical_region' column where the mask is True
        adata_TMA7_2.obs.loc[adata_TMA7_2.obs[column], 'sample'] = region

# Step 3: Assign 'not selected' to cells without anatomical region information
adata_TMA7_2.obs['sample'].fillna('Not assigned', inplace=True)

# Optionally, remove the individual mask columns
adata_TMA7_2.obs.drop(columns=[col for col in adata_TMA7_2.obs.columns if col.startswith('cells_of_interest_Selection_')], inplace=True)


adata_WS.write_h5ad('adata_WS_sample_assigned_pre_qc_filter.h5ad')
adata_TMA1.write_h5ad('adata_TMA1_sample_assigned_pre_qc_filter.h5ad')
adata_TMA2.write_h5ad('adata_TMA2_sample_assigned_pre_qc_filter.h5ad')
adata_TMA3.write_h5ad('adata_TMA3_sample_assigned_pre_qc_filter.h5ad')

adata_TMA4_1.write_h5ad('adata_TMA4_1_sample_assigned_pre_qc_filter.h5ad')
adata_TMA4_2.write_h5ad('adata_TMA4_2_sample_assigned_pre_qc_filter.h5ad')

adata_TMA5_1.write_h5ad('adata_TMA5_1_sample_assigned_pre_qc_filter.h5ad')
adata_TMA5_2.write_h5ad('adata_TMA5_2_sample_assigned_pre_qc_filter.h5ad')

adata_TMA6_1.write_h5ad('adata_TMA6_1_sample_assigned_pre_qc_filter.h5ad')
adata_TMA6_2.write_h5ad('adata_TMA6_2_sample_assigned_pre_qc_filter.h5ad')

adata_TMA7_1.write_h5ad('adata_TMA7_1_sample_assigned_pre_qc_filter.h5ad')
adata_TMA7_2.write_h5ad('adata_TMA7_2_sample_assigned_pre_qc_filter.h5ad')

adata_WS = adata_WS[adata_WS.obs.n_genes_by_counts > 20, :]
adata_WS = adata_WS[adata_WS.obs.total_counts > 20, :]

adata_TMA1 = adata_TMA1[adata_TMA1.obs.n_genes_by_counts > 20, :]
adata_TMA1 = adata_TMA1[adata_TMA1.obs.total_counts > 20, :]

adata_TMA2 = adata_TMA2[adata_TMA2.obs.n_genes_by_counts > 20, :]
adata_TMA2 = adata_TMA2[adata_TMA2.obs.total_counts > 20, :]

adata_TMA3 = adata_TMA3[adata_TMA3.obs.n_genes_by_counts > 20, :]
adata_TMA3 = adata_TMA3[adata_TMA3.obs.total_counts > 20, :]

adata_TMA4_1 = adata_TMA4_1[adata_TMA4_1.obs.n_genes_by_counts > 20, :]
adata_TMA4_1 = adata_TMA4_1[adata_TMA4_1.obs.total_counts > 20, :]

adata_TMA4_2 = adata_TMA4_2[adata_TMA4_2.obs.n_genes_by_counts > 20, :]
adata_TMA4_2 = adata_TMA4_2[adata_TMA4_2.obs.total_counts > 20, :]

adata_TMA5_1 = adata_TMA5_1[adata_TMA5_1.obs.n_genes_by_counts > 20, :]
adata_TMA5_1 = adata_TMA5_1[adata_TMA5_1.obs.total_counts > 20, :]

adata_TMA5_2 = adata_TMA5_2[adata_TMA5_2.obs.n_genes_by_counts > 20, :]
adata_TMA5_2 = adata_TMA5_2[adata_TMA5_2.obs.total_counts > 20, :]

adata_TMA6_1 = adata_TMA6_1[adata_TMA6_1.obs.n_genes_by_counts > 20, :]
adata_TMA6_1 = adata_TMA6_1[adata_TMA6_1.obs.total_counts > 20, :]

adata_TMA6_2 = adata_TMA6_2[adata_TMA6_2.obs.n_genes_by_counts > 20, :]
adata_TMA6_2 = adata_TMA6_2[adata_TMA6_2.obs.total_counts > 20, :]

adata_TMA7_1 = adata_TMA7_1[adata_TMA7_1.obs.n_genes_by_counts > 20, :]
adata_TMA7_1 = adata_TMA7_1[adata_TMA7_1.obs.total_counts > 20, :]

adata_TMA7_2 = adata_TMA7_2[adata_TMA7_2.obs.n_genes_by_counts > 20, :]
adata_TMA7_2 = adata_TMA7_2[adata_TMA7_2.obs.total_counts > 20, :]

adata = {"WS": adata_WS, "TMA1": adata_TMA1, "TMA2": adata_TMA2, "TMA3": adata_TMA3,
         "adata_TMA4_1": adata_TMA4_1, "adata_TMA4_2": adata_TMA4_1, "adata_TMA5_1": adata_TMA5_1, "adata_TMA5_2": adata_TMA5_2,
         "adata_TMA6_1": adata_TMA6_1, "adata_TMA6_2": adata_TMA6_2, "adata_TMA7_1": adata_TMA7_1, "adata_TMA7_2": adata_TMA7_2}
adata = ad.concat(adata, label="dataset_name",  join="outer")
adata.obs_names_make_unique()

adata.write_h5ad('adata_merged_sample_assigned_post_qc_filter_u20.h5ad')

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

adata1.write_h5ad('adata_merged_sample_assigned_leiden1d3_with_Xpca_rankgg_twl_u20.h5ad')