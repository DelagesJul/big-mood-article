import os
import subprocess
import glob
import configparser
import yaml
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_corr_fc_config, get_fc_config, get_corr_morpho_config

# convert matlab mostest results to python readable results and graphs

import os
import glob
import subprocess

def process_mostest_results(config_parameters, config_paths, corr_config, process_multi=True, ext_univ=False):
    """
    Processes Mostest results and univariate GWAS outputs for each chromosome and correlation variable.

    Parameters:
        config_parameters (dict): Configuration parameters including cohort name and correlation variables.
        config_paths (dict): Dictionary of directory paths including CODE_ROOT, RESULTS, and DATA.
        corr_config (str): Correlation configuration name.

    This function:
        - Runs a script to process Mostest multivariate results.
        - Runs a script to process univariate GWAS results for each correlation variable and chromosome.
    """
    cohort_name = config_parameters['IDs_selection']['cohort_name']
    config_corr_variables = config_parameters['Questionnaire_data']['matrix_assoc_endophenotypes']

    for corr_var in config_corr_variables:
        if not ext_univ :
            print(f"Processing significant univariate results...")
            pheno = os.path.join(config_paths['USER_DATA']['RESULTS'], 'residualization', corr_config, corr_var, 'residualized_phenotypes.txt')
            code_ext_path = os.path.join(config_paths['USER_DATA']['CODE_ROOT'], 'mvGWAS', 'mostest', 'process_results_ext_modif.py')
        elif ext_univ:
            pheno = os.path.join(config_paths['USER_DATA']['RESULTS'], 'gsmr', corr_config, corr_var, 'selected_univ_phenotypes.txt')
            code_ext_path = os.path.join(config_paths['USER_DATA']['CODE_ROOT'], 'mvGWAS', 'mostest', 'process_results_univ_sumstats.py')

        if not os.path.isfile(pheno):
            print(f"Phenotype file not found: {pheno}. Skipping {corr_var}.")
            continue

        for chromosome in config_parameters['mvGWAS']['chromosomes']:
            print(f"Processing chromosome {chromosome} for {corr_var}...")
            # Paths
            plink_imputed_dir = os.path.join(config_paths['USER_DATA']['DATA'], 'plink_extracted', cohort_name,
                                             f'chr{chromosome}_imputed_rsfmri_')
            try:
                plink_imputed_path = glob.glob(plink_imputed_dir + '*.bim')[0]
            except IndexError:
                print(f"No .bim file found for {plink_imputed_dir}, skipping.")
                continue
            mostest_res = os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest', corr_config, corr_var,
                                       f'chromosome_{chromosome}', f'mostest_chr_{chromosome}')   
                     
            if process_multi:
                print("Processing multivariate Mostest results...")
                code_path = os.path.join(config_paths['USER_DATA']['CODE_ROOT'], 'mvGWAS', 'mostest', 'process_results.py')
                # Run mostest multivariate processing script
                cmd = f'python3 {code_path} {plink_imputed_path} {mostest_res}'
                try:
                    subprocess.check_call(cmd, shell=True)
                except subprocess.CalledProcessError as e:
                    print(f"Error running multivariate Mostest script for {chromosome}: {e}")
                    continue
            
            print("Prepare and run univariate GWAS processing script.")
            mostest_res_uni = f'{mostest_res}_univariate'
            os.makedirs(mostest_res_uni, exist_ok=True)

            cmd_ext = [
                'python3', code_ext_path,
                pheno, plink_imputed_path, mostest_res,
                os.path.join(mostest_res_uni, f'mostest_uni_chr_{chromosome}')
            ]
            try:
                subprocess.check_call(cmd_ext, shell=False)
            except subprocess.CalledProcessError as e:
                print(f"Error running univariate Mostest script for {chromosome}: {e}")


if __name__ == '__main__':
    # Get config log
    parser = argparse.ArgumentParser(description='Config log id')
    parser.add_argument('--config_log', type=str, required=True, help="Config log id to run")
    parser.add_argument('--process_multi', type=str, required=False, default='True', help="Process the multivariate results ?")
    parser.add_argument('--ext_univ', type=str, required=True, help="Extract the full univariate sumstats for a list of sub group of phenotypes ?")
    parser.add_argument('--association', type=str, required=False, help="Are the FCs previously associated with a phenotype ?")
    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)

    endophenotype_name = config_parameters['IDs_selection']['endophenotype']

    if args.process_multi == 'True':
        process_multi = True
    elif args.process_multi == 'False':
        process_multi = False
    else:
        raise ValueError("process_multi must be 'True' or 'False'.")

    if args.ext_univ == 'True':
        ext_univ = True
    elif args.ext_univ == 'False':
        ext_univ = False
    else:
        raise ValueError("ext_univ must be 'True' or 'False'.")

    if endophenotype_name == 'fc':
        if args.association == 'True':
            corr_config = get_corr_fc_config(config_parameters)
            process_mostest_results(config_parameters, config_paths, corr_config, process_multi, ext_univ)
        else:
            corr_config = get_fc_config(config_parameters)
            process_mostest_results(config_parameters, config_paths, corr_config, process_multi, ext_univ)
    elif endophenotype_name == 'morpho':
        morpho_measures = config_parameters['Morphometry']['measures']
        for measure in morpho_measures:
            corr_config = get_corr_morpho_config(config_parameters, measure)
            process_mostest_results(config_parameters, config_paths, corr_config, process_multi, ext_univ)