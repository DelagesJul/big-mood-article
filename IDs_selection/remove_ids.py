import os
import configparser
import argparse
import pandas as pd
import yaml
import sys
sys.path.append('.')

"""
Remove given ids from `data/ids_kept.tsv` ids list.

Arguments:
    - to_remove : list of ids to remove

Outputs:
    - NaN

Steps:
    - import `data/ids_kept.tsv` as a dataframe
    - remove 'to_remove' ids
    - overwrite `data/ids_kept.tsv` with the cleared list

@author : ulysse boureau

"""

def remove_ids(ids_to_remove,ids_file_path):
    ids = pd.read_csv(ids_file_path, header=None, sep='\t')
    ids = ids[ids[0].isin(ids_to_remove)==False]
    ids.to_csv(ids_file_path, sep='\t', header=None, index=False)

def main():
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config Log to load')
    parser.add_argument('--to-remove', nargs='*', type=int, required=True, help='list of ids to remove from ids_kept.tsv')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')

    args = parser.parse_args()

    # Import config path
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Import config parameters
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file :
        config_parameters = yaml.safe_load(file)

    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']

    ids_file_path = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv')

    remove_ids(args.to_remove, ids_file_path)


if __name__ == '__main__':
    main()
