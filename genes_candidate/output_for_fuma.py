import os
import yaml
import configparser
import glob
import pandas as pd
import numpy as np
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_fc_config, get_cohort_name

def compute_effect_size(row,n):
    z = row['Z_FAKE']
    p = row['N']/n
    beta = z / np.sqrt(2*p*(1 - p)*(n + z**2))
    se = 1 / np.sqrt(2*p*(1 - p)*(n + z**2))

    return beta, se

if __name__ == '__main__':

    # Get analysis configuration parameters
    with open('config_parameters.yml', 'r') as file :
        config_parameters = yaml.safe_load(file)
        config_mvGWAS = config_parameters['mvGWAS']
        config_snp_filtration = yaml.safe_load(file)['SNP_filtration']

    # Get configuration paths
    config_paths = configparser.ConfigParser() 
    config_paths.read('config_paths.ini')

    # Get cohort_name
    cohort_name = get_cohort_name(config_parameters)

    n_subjects = pd.read_csv(os.path.join(config_paths['USER_DATA']['DATA'],'IDs', cohort_name, 'ids_kept.tsv'), sep='\t').shape[0]

    imputed = config_snp_filtration['imputed']

    # Get FC config
    fc_config = get_fc_config(config_parameters)
    
    chr_list = glob.glob(os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest_genes_candidates', fc_config) + '/*/' )
   
    sumstats_all_chr = []
    for chromosome in chr_list :
        chromo = chromosome[:-1].split('_')[-1]
        print('process chromosome : ', chromo)
        mostest_output_path = os.path.join(chromosome, f'mostest_chr_{chromo}.{config_mvGWAS['stat']}.sumstats')
        mostest_output = pd.read_csv(mostest_output_path, sep='\t')
        #mostest_output[['beta','SE']] = mostest_output.apply(compute_effect_size, n=n_subjects)
        sumstats_all_chr.append(mostest_output)
    
    sumstats_all_chr_df = pd.concat(sumstats_all_chr)

    sumstats_all_chr_df.to_csv(os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest_genes_candidates', fc_config, f'mostest_all_chr.{config_mvGWAS['stat']}.sumstats'), index=False)
    