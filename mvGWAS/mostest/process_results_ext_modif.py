import pandas as pd
import numpy as np
import scipy.io as sio
import matplotlib.pyplot as plt
import scipy.stats as stats
import h5py
import sys

if __name__ == '__main__':
    if len(sys.argv) <= 3:
        print('Usage: process_results_ext.py <bim> <fname> [<out>], where')
        print(' bim   - path to bim file (reference set of SNPs')
        print(' fname - prefix of .mat files output by mostest.m, ie. fname should be the same as "out" argument of the mostest.m')
        print(' out   - optional suffix for output files, by defautl fname will be used')
        sys.exit()
        
    pheno = sys.argv[1]
    bim_file = sys.argv[2] #'UKB26502_QCed_230519_maf0p005_chr21.bim'
    fname = sys.argv[3]    # 'all_chr21'
    out = sys.argv[4] if (len(sys.argv) > 4) else sys.argv[3]
    
    # read .bim file (reference set of SNPs)
    print('Load {}...'.format(bim_file))
    bim = pd.read_csv(bim_file, sep='\t', header=None, names='CHR SNP GP BP A1 A2'.split())
    del bim['GP']
    
    mat = sio.loadmat(fname + '.mat')
    bim['N'] = mat['nvec']

    # save matrix of z scores for SNPs passing 5e-08 threshold
    print('Generate {}_***.zmat.csv files...'.format(out))
    with h5py.File(fname + '_zmat.mat', 'r') as h5file:
        measures = pd.read_csv(pheno, sep='\t').columns  # Extract phenotype names
        zmat_orig = np.array(h5file['zmat_orig'])  # Load Z-scores
        beta_orig = np.array(h5file['beta_orig'])  # Load effect sizes
        se_orig = np.divide(beta_orig, zmat_orig)  # Compute standard errors
        pval_orig = stats.norm.sf(np.abs(zmat_orig)) * 2  # Compute two-sided p-values

        for test in ['minp_log10pval_orig', 'most_log10pval_orig']:
            pval = np.power(10, -mat[test].flatten())  # Convert log10 p-values to normal p-values
            mask = pval < 5e-08  # Select SNPs passing the threshold

            snps_filtered = bim.SNP.values[mask]  # SNPs that passed the filter
            z_filtered = zmat_orig[:, mask]  # Z-scores for those SNPs
            beta_filtered = beta_orig[:, mask]  # Beta values
            se_filtered = se_orig[:, mask]  # Standard errors
            pval_filtered = pval_orig[:, mask]  # P-values

            # Create a DataFrame where each row corresponds to a phenotype-SNP pair
            rows = []
            for i, pheno_name in enumerate(measures):  # Loop over phenotypes
                for j, snp in enumerate(snps_filtered):  # Loop over filtered SNPs
                    rows.append([
                        snp, pheno_name, z_filtered[i, j], beta_filtered[i, j],
                        se_filtered[i, j], pval_filtered[i, j]
                    ])

            df_results = pd.DataFrame(rows, columns=['SNP', 'Phenotype', 'Z', 'BETA', 'SE', 'PVAL'])
            df_results.to_csv(out + "_" + test.replace('_log10pval', '') + '.zmat.csv', index=False, sep='\t')

print('Filtering complete. Each row corresponds to a phenotype-SNP pair with statistics.')


