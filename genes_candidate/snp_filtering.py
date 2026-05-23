import pandas as pd
import numpy as np
import os
import glob
import time
import configparser
import yaml
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_fc_config, get_corr_fc_config

"""
Compute the mostest results with filtered non-imputed snp 

inputs: - mostest results
        - genes summaries
        - autosomes
"""


if __name__ == '__main__':
    
    start_time = time.time() 

    # Get config log
    parser = argparse.ArgumentParser(description='Config log id')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')
    parser.add_argument('--correlated', type=str, required=True, help="are the FCs previously associated with a phenotype ?")
    args = parser.parse_args()

    if args.correlated == 'True':
        correlated = True
    elif args.correlated == 'False':
        correlated = False

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)
        config_snp_filtration = yaml.safe_load(file)["SNP_filtration"]

    # Get FC config
    if correlated:
        fc_config = get_corr_fc_config(config_parameters)
    else:
        fc_config = get_fc_config(config_parameters)

    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']

    # open genes_summaries file
    mostest_filtered_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest_genes_candidates', fc_config)
    genes_summaries = pd.read_csv(os.path.join(mostest_filtered_path, 'genes_summaries.tsv'), sep='\t')
    genes_summaries[['chromosome', 'start_1Mbase', 'end_1Mbase']] = genes_summaries[['chromosome', 'start_1Mbase', 'end_1Mbase']].apply(pd.to_numeric)

    # open non_imputed snp file
    if not config_snp_filtration['imputed'] : 
        autosomes_snp_path = os.path.join(config_paths['USER_DATA']['DATA'], 'autosomes_selected', cohort_name, 'autosomes_rsfmri.bim')
        autosomes_snp = pd.read_csv(autosomes_snp_path, sep='\t', header=None)

    # loop on all chromosomes corresponding to selected genes
    for chromosome in list(set(genes_summaries['chromosome'])) :

        # start(s) and stop(s) for all of this chomosome's genes
        genes_locations = genes_summaries[genes_summaries['chromosome'] == chromosome][['start_1Mbase', 'end_1Mbase']]

        # mostest .sumstats files for this chromosome
        mostest_res_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest', fc_config, f'chromosome_{chromosome}')
        mostest_res_paths = glob.glob(mostest_res_dir + '/*.sumstats') + glob.glob(mostest_res_dir + '/*.sumstats.gz')

        # non imputed snp for this chromosome
        if not config_snp_filtration['imputed'] : 
            non_imputed_snp = pd.DataFrame({'BP' : autosomes_snp[autosomes_snp[0]==1][3]})

        # for looping on all genes associated to this chromosome
        genes_locs = range(len(genes_locations))

        # test if folder exist and create if not
        dir_name = os.path.join(mostest_filtered_path, f'chromosome_{chromosome}' )
        if not os.path.exists(dir_name) :
            os.mkdir(dir_name)

        # loop on all mosest sumstats files of this chromosome
        for mostest_path in mostest_res_paths :
            mostest_file = pd.read_csv(mostest_path, sep='\t')

            # positions of all snps used on mostest
            positions = mostest_file['BP']

            # Computation of intersection between mostest snps and selected genes' related snps
            snp_filter = []
            for k in genes_locs : 
                locations = list(genes_locations.iloc[k])
                snp_filter = list(set(snp_filter + list(positions[(min(locations) < np.array(positions)) & (np.array(positions) < max(locations))])))
            snp_filter = pd.DataFrame({'BP' : snp_filter})
            
            if config_snp_filtration['imputed'] :
                mostest_filtered = pd.merge(mostest_file, snp_filter, on = 'BP')
                # save file
                mostest_filtered.to_csv(os.path.join(mostest_filtered_path, f'chromosome_{chromosome}', os.path.basename(mostest_path)), sep='\t', index=False)
            else :
                snp_imputed_filtered = pd.merge(snp_filter, non_imputed_snp)
                mostest_filtered = pd.merge(mostest_file, snp_imputed_filtered, on = 'BP')
                # save file
                mostest_filtered.to_csv(os.path.join(mostest_filtered_path, f'chromosome_{chromosome}', 'non_imputed_' + os.path.basename(mostest_path)), sep='\t', index=False)
            
    print('fin -- time --- %s seconds ---' % (time.time() - start_time))  