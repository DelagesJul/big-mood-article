import pandas as pd
import os
import numpy as np
import glob
from tqdm import tqdm
import matplotlib.pyplot as plt
import configparser
import yaml
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_corr_fc_config, get_corr_morpho_config

"""
inputs: - assocation endophenotypes and score result
output: - list of associated endophenotypes

steps:  - compute the list of heritable endophenotypes from the heritability results
"""

def filter_pval(df_corr_var, endophenotype_name, correct_mode):
    if correct_mode == 'fdr':
        associated_endophenotype = df_corr_var[df_corr_var['pval_fdr'] <= 0.05].iloc[:,0]
    elif correct_mode == 'bonf':
        associated_endophenotype = df_corr_var[df_corr_var['pval_bonf'] <= 0.05].iloc[:,0]
    return associated_endophenotype.to_frame(name=f'Associated_{endophenotype_name}')

def filter_threshold(config_corr_variables, endophenotype_name, asssociations_folder_path, correct_mode):    
    for corr_var in config_corr_variables:
        df_corr_var = pd.read_csv(os.path.join(asssociations_folder_path, f'association_{endophenotype_name}_{corr_var}', 
                                               f'association_by_{endophenotype_name}', f'association_by_{endophenotype_name}_summary_statistics.tsv'), sep='\t')
        
        associated_endophenotype = filter_pval(df_corr_var, correct_mode)
        print(f'{len(associated_endophenotype )} associated endophenotypes found for {corr_var}')
        associated_endophenotype.to_csv(os.path.join(asssociations_folder_path, f'association_{endophenotype_name}_{corr_var}', 
                                           f'association_by_{endophenotype_name}', f'associated_{endophenotype_name}_{correct_mode}.tsv'), 
                              sep='\t')

def filter_bootstrap(bootstrap_concat):
    medians = bootstrap_concat.median(axis=1)
    sorted_indices = medians.abs().sort_values(ascending=False).index
    sorted_bootstrap_concat = bootstrap_concat.loc[sorted_indices]
    low_bound = sorted_bootstrap_concat.min(axis=1)
    up_bound = sorted_bootstrap_concat.max(axis=1)
    significant_phenotypes = sorted_bootstrap_concat[~((low_bound < 0) & (up_bound > 0))]
    return significant_phenotypes

def plot_bootstrap_std(significant_endophenotypes, outdir, nb_endophenotype):
    significant_endophenotypes = significant_endophenotypes.iloc[:nb_endophenotype]
    data_to_plot = [significant_endophenotypes.iloc[i].values for i in range(len(significant_endophenotypes))]
    positions = range(len(data_to_plot), 0, -1)  # Positions in descending order
    plt.figure(figsize=(25, 25))
    # Create a box plot with horizontal orientation
    plt.boxplot(data_to_plot, vert=False, positions=positions, widths=0.6)
    plt.title(f'Box Plots of the Distribution of Betas for top {nb_endophenotype} endophenotypes')
    plt.xlabel('Beta Coeffs')
    plt.ylabel('Endophenotypes')
    plt.yticks(ticks=positions, labels=significant_endophenotypes.index)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, f'box_plot_bootstrap_{nb_endophenotype}'))

def bootstrap_summary(config_corr_variables, endophenotype_name, asssociations_folder_path, build_plot = True, nb_endophenotype = 100):
    file_pattern = 'bootstrap_*.tsv'
    for corr_var in config_corr_variables:
        df_path = os.path.join(asssociations_folder_path, f'association_{endophenotype_name}_{corr_var}', f'association_by_{endophenotype_name}')
        
        if not os.path.exists(df_path):
            print('No summaries at', df_path)
            continue
        else:
            bootstrap_summaries = glob.glob(os.path.join(df_path, file_pattern))
            if bootstrap_summaries == []:
                print('No bootstrap summaries at', df_path)
                continue
            bootstrap_concat = pd.concat((pd.read_csv(f, sep='\t', index_col='Endophenotype', usecols=['Endophenotype','coeff']) for f in tqdm(bootstrap_summaries)), axis=1)
            significant_endophenotypes = filter_bootstrap(bootstrap_concat)
            #TODO delete knockout measures
            print(f'{len(significant_endophenotypes)} significantly associated endophenotype found for {corr_var} after bootstrap')
            pd.DataFrame(significant_endophenotypes.index).to_csv(os.path.join(asssociations_folder_path, f'association_{endophenotype_name}_{corr_var}', f'bootstrap_{endophenotype_name}.tsv'), index=None)
            if build_plot:
                if not nb_endophenotype:
                    raise Exception('Specify the number of endophenotypes to plot')
                elif len(significant_endophenotypes)==0:
                    print(f'No significant endophenotypes found for {corr_var} after bootstrap')
                    continue
                else:
                    plot_bootstrap_std(significant_endophenotypes, asssociations_folder_path, nb_endophenotype)

def filter_permutation_test(observed_summary, permutation_concat_summaries):
    filtered_observed_summary = observed_summary[observed_summary.index.isin(permutation_concat_summaries.index)]
    # Bonferroni correction of p-values
    p_values = np.mean(permutation_concat_summaries.values >= abs(filtered_observed_summary.values), axis=1)* filtered_observed_summary.shape[0]
    significant_phenotypes = filtered_observed_summary[p_values <= 0.05]
    return significant_phenotypes

def permutation_test_summary(config_corr_variables, endophenotype_name, asssociations_folder_path):
    file_pattern = 'permutation_*.tsv'
    for corr_var in config_corr_variables:
        permutation_summaries_path = os.path.join(asssociations_folder_path, f'association_{endophenotype_name}_{corr_var}', f'association_by_{endophenotype_name}')
        if not os.path.exists(permutation_summaries_path) or not os.path.exists(os.path.join(permutation_summaries_path, 'summary.tsv')):
            print('You need to perform permutation test and compute the observed coeffs first')
            continue
        else:
            permutation_test_summaries = glob.glob(os.path.join(permutation_summaries_path, file_pattern))
            if permutation_test_summaries == []:
                print('No bootstrap summaries at', permutation_summaries_path)
                continue
            permutation_concat = pd.concat((pd.read_csv(f, sep='\t', index_col='Endophenotype', usecols=['Endophenotype','coeff']) 
                                            for f in tqdm(permutation_test_summaries)), axis=1)
            observed_summary = pd.read_csv(os.path.join(permutation_summaries_path, 'summary.tsv'), sep='\t', index_col='Endophenotype', usecols=['Endophenotype','coeff'])
            significant_endophenotypes = filter_permutation_test(observed_summary, permutation_concat)
            print(f'{len(significant_endophenotypes)} significantly associated endophenotype found for {corr_var} after permutation test & bootstrap')
            pd.DataFrame(significant_endophenotypes.index).to_csv(
                os.path.join(asssociations_folder_path, f'association_{endophenotype_name}_{corr_var}', f'permutation_test_{endophenotype_name}.tsv'), index=None)

if __name__ == '__main__' :
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description="Config log to load")
    parser.add_argument('--config_log', type=str, required=True, help="config log id to run")
    parser.add_argument('--filter_type', type=str, required=True, help="bootstrap or permutation test")
    parser.add_argument('--correct_mode', type=str, required=False, help="bonferoni correction or FDR")
    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)

    endophenotype_name = config_parameters['IDs_selection']['endophenotype']

    if endophenotype_name == 'fc':
        # Get the cohort x fc config
        corr_config = get_corr_fc_config(config_parameters)
        asssociations_folder_paths = [os.path.join(config_paths['USER_DATA']['RESULTS'], 'associations_FC', corr_config)]

    elif endophenotype_name == 'morpho':
        morpho_measures = config_parameters['Morphometry']['measures']  # This is a list
        asssociations_folder_paths = []

        for measure in morpho_measures:
            corr_config = get_corr_morpho_config(config_parameters, measure)
            folder_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'associations_morpho', corr_config)
            asssociations_folder_paths.append((measure, folder_path))  # Pair measure with path

    # Get the list of corr_variables that we previously correlate with FC
    config_corr_variables = config_parameters['Questionnaire_data']['matrix_assoc_endophenotypes']

    # Correction method
    if args.correct_mode:
        if args.correct_mode not in ['fdr', 'bonf']:
            raise ValueError("The correct_mode argument must be 'fdr' or 'bonf'")
        else:
            filter_threshold(config_corr_variables, endophenotype_name, args.correct_mode)

    # Bootstrap
    if args.filter_type == 'bootstrap':
        if endophenotype_name == 'fc':
            bootstrap_summary(config_corr_variables, endophenotype_name, asssociations_folder_paths[0])
        elif endophenotype_name == 'morpho':
            for measure, path in asssociations_folder_paths:
                print(measure)
                bootstrap_summary(config_corr_variables, endophenotype_name, path)
    
    # Permutation test
    elif args.filter_type == 'permutation':
        if endophenotype_name == 'fc':
            permutation_test_summary(config_corr_variables, endophenotype_name, asssociations_folder_paths[0])
        elif endophenotype_name == 'morpho':
            for measure, path in asssociations_folder_paths:
                permutation_test_summary(config_corr_variables, endophenotype_name, path)
