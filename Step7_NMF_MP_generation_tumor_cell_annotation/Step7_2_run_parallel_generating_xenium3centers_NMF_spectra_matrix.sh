#!/bin/bash
# usage: ./Step2_run_parallel_generating_xenium3centers_NMF_spectra_matrix output_dir celltype

output_dir="$1"
celltype="$2"

# Define exclusion patterns
exclude_patterns=('NMF_programs_k3_21' 'shifted' 'Shifted' 'folded' 'ctrl_tum' 'assigned','_01_tum')

# Submit jobs for each dataset
for cnmf_folder in "${output_dir}/${celltype}"/*; do
    # Skip if not a directory
    [ ! -d "$cnmf_folder" ] && continue
    
    folder_name=$(basename "${cnmf_folder}")
    
    # Check for exclusion patterns
    skip=false
    for pattern in "${exclude_patterns[@]}"; do
        if [[ "$folder_name" == *"$pattern"* ]]; then
            echo "Skipping excluded folder: $folder_name"
            skip=true
            break
        fi
    done
    
    # Skip this folder if it matches exclusion patterns
    $skip && continue
    
    echo "Submitting job for dataset: $folder_name"
    bsub -n 16 -R "rusage[mem=200GB]" -M 200GB -q verylong-debian \
        "source ~/.bashrc; conda activate cell2loc_env; \
        python3 /omics/odcf/analysis/OE0606_projects/xenium_projects/2024_09_Ewing_Scarcoma_project_HL/NMF/Step7_2_Generate_NMF_program_h5file_for_xenium_Gene_nmf_w_basis.py \
        --output_dir ${output_dir}/${celltype} \
        --dataset $folder_name \
        --celltype ${celltype}" &
done

# Wait for all jobs to finish
wait
echo "All datasets processed!"