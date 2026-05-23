import pandas as pd
import numpy as np
import scipy.io as sio
import scipy.stats as stats
import h5py
import sys

if __name__ == '__main__':
    if len(sys.argv) <= 3:
        print('Usage: process_univariate.py <phenofile> <bim> <fname> [<out>], where')
        print(' phenofile - file containing list of phenotype names (header line)')
        print(' bim       - path to bim file (reference set of SNPs)')
        print(' fname     - prefix of .mat files output by mostest.m (same as "out" argument to mostest.m)')
        print(' out       - optional suffix for output files, by default fname will be used')
        sys.exit()
        
    pheno_file = sys.argv[1]
    bim_file   = sys.argv[2]
    fname      = sys.argv[3]
    out        = sys.argv[4] if (len(sys.argv) > 4) else sys.argv[3]

    # Load reference SNP set
    print(f'Load {bim_file}...')
    bim = pd.read_csv(bim_file, sep='\t', header=None,
                      names='CHR SNP GP BP A1 A2'.split())
    del bim['GP']

    # Load global info from main .mat file (nvec etc.)
    mat = sio.loadmat(fname + '.mat')
    bim['N'] = mat['nvec']

    # Open zmat file
    with h5py.File(fname + '_zmat.mat', 'r') as h5file:
        # phenotype list
        measures = pd.read_csv(pheno_file, sep='\t').columns.tolist()

        # extract Z, Beta, SE, P for univariate GWAS
        if 'freqvec' not in h5file:
            raise ValueError("zmat file does not contain univariate results (freqvec missing)")

        print('Extracting univariate results...')

        bim['FRQ'] = np.transpose(np.array(h5file['freqvec']))

        zmat_orig  = np.array(h5file['zmat_orig'])
        beta_orig  = np.array(h5file['beta_orig'])
        se_orig    = np.divide(beta_orig, zmat_orig)
        pval_orig  = stats.norm.sf(np.abs(zmat_orig)) * 2.0

        # Save results per phenotype
        for measure_index, measure in enumerate(measures):
            fname_out = f'{out}.{measure}.orig.sumstats.gz'
            print(f'Generate {fname_out}...')
            # ---- Build GSMR-compatible columns
            bim_out = pd.DataFrame({
                'SNP':  bim['SNP'],
                'A1':   bim['A1'],
                'A2':   bim['A2'],
                'freq': bim['FRQ'],
                'b':    np.transpose(beta_orig[measure_index, :]),
                'se':   np.transpose(se_orig[measure_index, :]),
                'p':    np.transpose(pval_orig[measure_index, :]),
                'N':    bim['N'].astype(int)  # ensure integer
            })

            bim_out.to_csv(fname_out, compression='gzip', sep='\t', index=False)

    print('Done.')