import pandas as pd
import glob
import os
import configparser
import yaml
import argparse
import statsmodels.stats.multitest as smt
import sys
sys.path.append('.')

from config.config_utils import get_fc_config, get_corr_fc_config

"""
inputs: - heritability results
output: - list of heritablity for each FC
        - list of heritable FCs

steps:  - compute the list of heritable FCs from the heritability results
"""

def get_all_heritabilities(heritabilities_paths):
    all_heritabilities = {}
    for path in heritabilities_paths :
        summary = pd.read_csv(path, sep='\t', index_col='Source')
        all_heritabilities[os.path.basename(path).split('.')[0]] = summary.Variance

    return pd.concat(all_heritabilities, axis=1, keys=all_heritabilities.keys()).T

def filter_heritabilities(all_heritabilities, lim, correct_mode):
    if correct_mode == 'bonf':
        all_heritabilities['pval_bonf'] = all_heritabilities['Pval'] * all_heritabilities.shape[0]
        all_heritabilities['pval_bonf'] = all_heritabilities['pval_bonf'].clip(upper=1)
        heritable_FCs = all_heritabilities.index[all_heritabilities['pval_bonf'] < lim]
    elif correct_mode == 'fdr':
        all_heritabilities['pval_fdr'] = smt.fdrcorrection(all_heritabilities['Pval'])[1]
        heritable_FCs = all_heritabilities.index[all_heritabilities['pval_fdr'] < lim]
    return heritable_FCs

def main():
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config log to load')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')
    parser.add_argument('--correlated', type=str, required=True, help="are the FCs previously associated with a phenotype ?")
    parser.add_argument('--correct_mode', type=str, required=True, help="Bonferoni correction or FDR")
    args = parser.parse_args()

    if args.correct_mode not in ['fdr', 'bonf']:
        raise ValueError("The exec_type argument is neither 'fdr' nor 'bonf', chose one of the two solutions")
    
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
        config_heritability = config_parameters['Heritability']

    # p_value threshold
    lim = config_heritability['lim']

    if correlated:
        # Get the cohort x corr fc config
        fc_config = get_corr_fc_config(config_parameters)
    else:
        # Get the cohort x fc config
        fc_config = get_fc_config(config_parameters)
    
    # input paths
    heritability_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'heritability', fc_config)
    
    config_corr_variables = config_parameters['Questionnaire_data']['matrix_corr_fc_phenotypes']
    for corr_var in config_corr_variables:
        heritability_fc_path = os.path.join(heritability_path, f'association_fc_{corr_var}')
        heritabilities_paths = glob.glob(os.path.join(heritability_fc_path, '*.hsq'))

        all_heritabilities = get_all_heritabilities(heritabilities_paths)

        heritable_FCs = filter_heritabilities(all_heritabilities, lim, args.correct_mode)

        assert len(heritable_FCs) != 0 , f'No significatively heritable FC for {corr_var}'
        print(f'{len(heritable_FCs)} heritable FC found for {corr_var}')

        heritable_FCs = pd.DataFrame(heritable_FCs)
        heritable_FCs.to_csv(os.path.join(heritability_fc_path, 'heritable_FCs.tsv'), sep='\t', header=None, index=None)

        all_heritabilities.to_csv(os.path.join(heritability_fc_path, 'all_heritabilities.tsv'), sep='\t')


if __name__ == '__main__' :
    main()

## Dans les diapos

# mettre les heritabilités, et de manière générale les résultats pour toutes les étapes. Extrait du haut du tableau si résultat trop grand
# présenter la question