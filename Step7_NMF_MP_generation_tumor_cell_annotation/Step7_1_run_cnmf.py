#!/usr/bin/env python
import argparse
import anndata as ad
from cnmf import cNMF
import os
import numpy as np

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=str, required=True, help='Input h5ad file')
    parser.add_argument('--output_dir', type=str, required=True, help='Output directory')
    #parser.add_argument('--k', type=int, required=True, help='Number of factors')
    #parser.add_argument('--n_iter', type=int, default=50, help='Iterations per run')
    #parser.add_argument('--n_jobs', type=int, default=10, help='Parallel jobs for factorization')
    #parser.add_argument('--seed', type=int, default=14, help='Random seed')
    args = parser.parse_args()

    # Create output directory
    sample_name = os.path.splitext(os.path.basename(args.input))[0]
    run_name = f"{sample_name}_k3_21"
    #os.makedirs(os.path.join(args.output_dir, run_name), exist_ok=True)

    # Load data
    adata = ad.read_h5ad(args.input)
    
    # Run cNMF
    cnmf_obj = cNMF(output_dir=args.output_dir, name=run_name)
    
    # Prepare and factorize
    cnmf_obj.prepare(counts_fn=args.input, components=np.arange(3,21), n_iter=50, seed=14, num_highvar_genes=480)
    cnmf_obj.factorize(worker_i=0,total_workers=1)  # Single worker mode
    
    # Combine results
    cnmf_obj.combine()

if __name__ == '__main__':
    main()

