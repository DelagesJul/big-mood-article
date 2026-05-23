import os
import yaml
import configparser
import pandas as pd
import numpy as np
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_corr_fc_config, get_fc_config, get_corr_morpho_config

def concat_mostest_sumstats(config_parameters, config_paths, corr_config, config_corr_variable, process_multi=True, ext_univ=False):
    """
    Combines per-chromosome MOSTest summary statistics into a single file.

    Parameters:
        config_parameters (dict): Contains mvGWAS configuration including chromosomes and stat.
        config_paths (dict): Contains USER_DATA with RESULTS directory.
        corr_config (str): Correlation configuration name (e.g., 'config1').
        config_corr_variable (str): The variable name used in the config (e.g., 'cognitive_score').
        process_multi (bool): Whether to process multivariate results.
        ext_univ (bool): Whether to extract univariate summary statistics.

    Returns:
        str or None: Path to the output file if successful, None if no files were found.
    """

    if process_multi:
        sumstats_all_chr = []
        for chromosome in config_parameters['mvGWAS']['chromosomes']:
            print(f'Processing chromosome: {chromosome}')
            mostest_output_path = os.path.join(
                config_paths['USER_DATA']['RESULTS'], 'mostest', corr_config,
                config_corr_variable, f'chromosome_{chromosome}',
                f"mostest_chr_{chromosome}.{config_parameters['mvGWAS']['stat']}.sumstats"
            )
            if not os.path.isfile(mostest_output_path):
                print(f"File not found: {mostest_output_path}, skipping...")
                continue

            mostest_output = pd.read_csv(mostest_output_path, sep='\t')
            sumstats_all_chr.append(mostest_output)

        sumstats_all_chr_df = pd.concat(sumstats_all_chr, ignore_index=True)
        out_path = os.path.join(
                config_paths['USER_DATA']['RESULTS'], 'mostest', corr_config,
                config_corr_variable,
                f"mostest_all_chr.{config_parameters['mvGWAS']['stat']}.sumstats.gz"
            )
        sumstats_all_chr_df.to_csv(out_path, index=False, compression='gzip', sep='\t')
        print(f"Saved combined summary stats to {out_path}")
    else:
        if not ext_univ:
            print("Univariate extraction not selected. Skipping.")
        elif ext_univ:
            os.makedirs(os.path.join(
                config_paths['USER_DATA']['RESULTS'], 'mostest', corr_config,
                config_corr_variable, 'univariate'
            ), exist_ok=True)
            pheno_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'gsmr', 'selected_univ_phenotypes.txt')
            if not os.path.isfile(pheno_path):
                print(f"Phenotype file not found: {pheno_path}. Skipping.")
            
            else:                  
                measures = pd.read_csv(pheno_path, sep='\t').columns.tolist()
                for measure in measures:
                    print(f'Processing measure: {measure}')
                    sumstats_all_chr = []
                    for chromosome in config_parameters['mvGWAS']['chromosomes']:
                        print(f'Processing chromosome: {chromosome}')
                        mostest_output_path = os.path.join(
                            config_paths['USER_DATA']['RESULTS'], 'mostest', corr_config,
                            config_corr_variable, f'chromosome_{chromosome}', f'mostest_chr_{chromosome}_univariate',
                            f"mostest_uni_chr_{chromosome}.{measure}.orig.sumstats.gz"
                        )
                        if not os.path.isfile(mostest_output_path):
                            print(f"File not found: {mostest_output_path}, skipping...")
                            continue

                        mostest_output = pd.read_csv(mostest_output_path, sep='\t', compression='gzip')
                        sumstats_all_chr.append(mostest_output)
                        
                    sumstats_all_chr_df = pd.concat(sumstats_all_chr, ignore_index=True)
                    out_path = os.path.join(
                            config_paths['USER_DATA']['RESULTS'], 'mostest', corr_config,
                            config_corr_variable, 'univariate',
                            f"mostest_all_chr.{measure}.orig.sumstats.gz"
                        )
                    sumstats_all_chr_df = sumstats_all_chr_df.drop_duplicates(subset="SNP")
                    sumstats_all_chr_df.to_csv(out_path, index=False, compression='gzip', sep='\t')
                    print(f"Saved combined summary stats to {out_path}")

if __name__ == '__main__':
    # Get config log
    parser = argparse.ArgumentParser(description='Config log id')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')
    parser.add_argument('--process_multi', type=str, required=False, default='True', help="Process the multivariate results ?")
    parser.add_argument('--ext_univ', type=str, required=True, help="Extract the full univariate sumstats for a list of sub group of phenotypes ?")
    parser.add_argument('--association', type=str, required=False, help="are the FCs previously associated with a phenotype ?")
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
            config_corr_variables = config_parameters['Questionnaire_data']['matrix_assoc_endophenotypes']
            for config_corr_variable in config_corr_variables:
                concat_mostest_sumstats(config_parameters, config_paths, corr_config, config_corr_variable, process_multi, ext_univ)
        else:
            corr_config = get_fc_config(config_parameters)
            config_corr_variable = 'no_association'
            concat_mostest_sumstats(config_parameters, config_paths, corr_config, config_corr_variable, process_multi, ext_univ)
    elif endophenotype_name == 'morpho':
        morpho_measures = config_parameters['Morphometry']['measures']
        for measure in morpho_measures:
            corr_config = get_corr_morpho_config(config_parameters, measure)
            if args.association == 'True':
                config_corr_variables = config_parameters['Questionnaire_data']['matrix_assoc_endophenotypes']
                for config_corr_variable in config_corr_variables:
                    concat_mostest_sumstats(config_parameters, config_paths, corr_config, config_corr_variable, process_multi, ext_univ)
            elif args.association == 'False':
                # If no association, use a placeholder variable
                config_corr_variable = 'no_association'
                concat_mostest_sumstats(config_parameters, config_paths, corr_config, config_corr_variable, process_multi, ext_univ)
