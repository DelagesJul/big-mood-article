import numpy as np
import pandas as pd
import os
import yaml
import configparser
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_fc_config, get_corr_fc_config

# test for the residualized FCs to be the right ones with the right size and right sorting (they need to have the same id order as the plink imputed chr files)


if __name__ == '__main__':
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config log to load')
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
        config_residualization = config_parameters['Residualization']

    # inputs
    fc_config = get_fc_config(config_parameters)
    path_sub_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'FC', fc_config)

    if correlated:
        fc_config = get_corr_fc_config(config_parameters)

    config_corr_variables = config_parameters['Questionnaire_data']['matrix_corr_fc_phenotypes']
    for corr_var in config_corr_variables:
        if config_residualization['heritability'] :
            heritability_fc_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'heritability', fc_config, f'association_fc_{corr_var}')
            paths_FCs = pd.read_csv(os.path.join(heritability_fc_path, 'heritable_FCs.tsv'), header=None, sep='\t')[0].to_list()
        else :
            paths_FCs = [FC_name.split('.phe')[0] for FC_name in os.listdir(path_sub_dir)]

        # Get cohort_name
        cohort_name = config_parameters['IDs_selection']['cohort_name']
        path_ids = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv')

        residualized_id = pd.read_csv(os.path.join(config_paths['USER_DATA']['RESULTS'], 'residualization', fc_config, 'residualized_index.txt'), dtype=str, sep='\t')['IID']
        residualized_data = pd.read_csv(os.path.join(config_paths['USER_DATA']['RESULTS'], 'residualization', fc_config, 'residualized_phenotypes.txt'), dtype=float, sep='\t')

        # test that the ids all have the same order
        IDs = pd.read_csv(path_ids, header=None, dtype=str, sep='\t')[0]
        assert len(IDs) == len(residualized_id), f"IDs file doesn't have the same ids as the residualized FCs (not the same number of ids)"
        assert (np.sort(IDs) == np.sort(residualized_id)).all(), f"IDs file doesn't have the same ids as the residualized FCs"
        assert (IDs == residualized_id).all(), f"IDs file doesn't have the same ids order as the residualized FCs"

        # test that the FCs are the right ones
        assert all([path + '_connectivity' for path in paths_FCs] == residualized_data.columns), "FCs are not the right ones or don't have the right order"

        print('Done. All tests passed')
