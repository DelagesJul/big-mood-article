import numpy as np
import pandas as pd
import os
from pandas_plink import read_plink
import configparser
import yaml
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_cohort_name

# test for the selected autosomes to have the right ids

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

    # Get cohort_name
    cohort_name = get_cohort_name(config_parameters)
    # ids
    path_ids = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name,'ids_kept.tsv')
    ids = list(pd.read_csv(path_ids, dtype=str, header=None, sep='\t')[0])

    autosomes = os.path.join(config_paths['USER_DATA']['DATA'], 'autosomes_selected', cohort_name, 'autosomes_rsfmri')

    (bim, fam, bed) = read_plink(autosomes)

    # test that the iids are the right ones
    assert all(np.sort(fam['iid']) == np.sort(ids)), "selected autosome file doesn't have the right ids"
