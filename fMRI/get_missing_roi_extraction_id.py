import os
import pandas as pd
import yaml
import argparse
import configparser
import sys
sys.path.append('.')

from config.config_utils import get_time_series_config

if __name__ == '__main__':
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config log to load')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')

    args = parser.parse_args()
    
    # Load config path file
    config_paths = configparser.ConfigParser() 
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)

    # Get time series config
    time_series_config = get_time_series_config(config_parameters)
    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']

    # Inputs path/load
    subjects_id = pd.read_csv(os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv'), header=None, sep='\t')[0]
    time_series_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'time_series', time_series_config)

    ids_time_series = [int(el.split('sub-')[1].split('.npy')[0]) for el in os.listdir(time_series_path)]

    diff = subjects_id[subjects_id['IID'].isin(ids_time_series) == False]

    diff_path = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'missing_ids_kept.tsv')
    diff.to_csv(diff_path, sep='\t')

