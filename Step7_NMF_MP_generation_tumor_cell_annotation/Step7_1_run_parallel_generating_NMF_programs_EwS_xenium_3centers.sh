#!/bin/bash
# Usage: ./submit_cnmf.sh <input_dir> <CNMF_OUTPUT_DIR> <CELL_TYPE_ABBR>

input_dir="$1"
CNMF_OUTPUT_DIR="$2"
CT_ABBR="$3"

# Submit jobs for each sample and k-value
for h5ad_file in "${input_dir}"/*.h5ad; do
    sample="$h5ad_file"

    bsub -n 16 -R "rusage[mem=200GB]" -M 200GB -q verylong-debian \
        "source ~/.bashrc; conda activate cell2loc_env; \
        python3 /omics/odcf/analysis/OE0606_projects/xenium_projects/2024_09_Ewing_Scarcoma_project_HL/NMF/Step7_1_run_cnmf.py --input $sample --output_dir ${CNMF_OUTPUT_DIR}/${CT_ABBR}"
done

# Wait for all jobs to finish
wait
echo "All datasets processed!"
