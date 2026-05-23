import pandas as pd
import os
from pandas_plink import read_plink
import yaml
import configparser
import argparse
import sys
sys.path.append('.')


# test for the selected imputed data to have the right ids

if __name__ == '__main__':
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config log to load')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')

    args = parser.parse_args()

    # Load config paths log
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters log
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file :
        config_parameters = yaml.safe_load(file)
        config_genetic_extraction = config_parameters['Genetic_extraction']

    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']

    path_ids = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv')
    ids = list(pd.read_csv(path_ids, dtype=str, header=None, sep='\t')[0])

    imputed_path = os.path.join(config_paths['USER_DATA']['DATA'], 'plink_extracted', cohort_name)

    for chr in config_genetic_extraction['chromosomes']:
        (bim, fam, bed) = read_plink(os.path.join(imputed_path, 'chr'+str(chr)+'_imp'))

        # test that the iids are the right ones
        assert set(fam['iid']) == set(ids), f"selected imputed file for chromosome {chr} doesn't have the right ids"
        
    print('No issue to report')