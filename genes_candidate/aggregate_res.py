import os
import pandas as pd
import glob
import configparser
import yaml
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_fc_config

if __name__ == '__main__':   
    # Get config log
    parser = argparse.ArgumentParser(description='Config log id')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')

    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)
        config_mvGWAS = yaml.safe_load(file)['mvGWAS']
    
    # Get FC config
    fc_config = get_fc_config(config_parameters)

    # inputs paths
    mostest_res_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest_genes_candidates', fc_config)
    chromosomes_files = glob.glob(mostest_res_dir + '/*/')
    mostest_genes_file = os.path.join(mostest_res_dir, 'genes_summaries.tsv')

    # parameter stat
    stat = config_mvGWAS['stat']

    # input genes
    mostest_gene = pd.read_csv(mostest_genes_file, sep='\t')

    # output initialization
    all_snps = pd.DataFrame(columns = ['CHR', 'SNP', 'BP', 'A1', 'A2', 'PVAL', 'Z_FAKE', 'N', 'gene'])
    all_non_imputed_snps = pd.DataFrame(columns = ['CHR', 'SNP', 'BP', 'A1', 'A2', 'PVAL', 'Z_FAKE', 'N', 'gene'])

    for file_name in chromosomes_files :
        chromosome = file_name.split('_')[-1][:-1]
        genes_chr = mostest_gene[mostest_gene['chromosome']==int(chromosome)]

        # open imputed file
        imputed_file_name = os.path.join(file_name, 'mostest_chr_' + file_name.split('_')[-1][:-1] + '.' + stat + '.sumstats')
        imputed_file = pd.read_csv(imputed_file_name, sep='\t')
        imputed_file['gene']=''

        # open non_imputed file
        non_imputed_file_name = os.path.join(file_name, 'non_imputed_mostest_chr_' + chromosome + '.' + stat + '.sumstats')
        non_imputed_file = pd.read_csv(non_imputed_file_name, sep='\t')
        non_imputed_file['gene'] = ''

        # add gene names
        for gene_loc in genes_chr.index :
            imputed_file['gene'][(imputed_file['BP'] < max(genes_chr['start_1Mbase'][gene_loc], genes_chr['end_1Mbase'][gene_loc])) & (imputed_file['BP'] > min(genes_chr['start_1Mbase'][gene_loc], genes_chr['end_1Mbase'][gene_loc]))] += genes_chr['gene'][gene_loc] + '  '
            non_imputed_file['gene'][(non_imputed_file['BP'] < max(genes_chr['start_1Mbase'][gene_loc], genes_chr['end_1Mbase'][gene_loc])) & (non_imputed_file['BP'] > min(genes_chr['start_1Mbase'][gene_loc], genes_chr['end_1Mbase'][gene_loc]))] += genes_chr['gene'][gene_loc] + '  '
        
        # append chr res to all_chr lists
        all_snps = pd.concat([all_snps, imputed_file])
        all_non_imputed_snps = pd.concat([all_non_imputed_snps, non_imputed_file])

    # save files
    all_snps.to_csv(os.path.join(mostest_res_dir, 'all_gene_candidate_snps.tsv'), sep='\t', index=False)
    all_non_imputed_snps.to_csv(os.path.join(mostest_res_dir, 'all_non_imputed_gene_candidate_snps.tsv'), sep='\t', index=False)