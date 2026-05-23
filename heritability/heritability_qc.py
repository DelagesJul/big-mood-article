import numpy as np
import os
import glob
import configparser
import argparse
import yaml
import sys
sys.path.append('.')

from config.config_utils import get_fc_config

"""
Test for the files corresponding to every FC to exist and have the right size 
"""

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

    # Get the cohort x fc config
    fc_config = get_fc_config(config_parameters)

    # inputs
    path_FCs = os.path.join(config_paths['USER_DATA']['RESULTS'], 'FC', fc_config)
    paths_FCs = glob.glob(os.path.join(path_FCs, '*.phe'))
    paths_FCs = list(map(lambda x : os.path.basename(x).split('.')[0], paths_FCs))

    # TODO: prendre la liste des fcs corrélées plutôt que la liste des fichiers contenus dans FC

    path_heritability = os.path.join(config_paths['USER_DATA']['RESULTS'], 'heritability', fc_config)
    paths_heritability = glob.glob(os.path.join(path_heritability, '*.hsq'))
    paths_heritability = list(map(lambda x : os.path.basename(x).split('.')[0], paths_heritability))

    missing_FCs_a = [x for x in paths_heritability if x not in paths_FCs]
    missing_FCs_b = [x for x in paths_FCs if x not in paths_heritability]
    # test that all the FCs heritabilities have been computed
    assert len(paths_FCs)!=0, 'not the right FCs path'
    assert len(paths_heritability)!=0, 'not the right heritability path'
    assert len(paths_FCs) == len(paths_heritability), f'Not all FCs have heritability computed on\n' + \
        f'The following FCs does not have their heritability computed : {missing_FCs_a + missing_FCs_b} '
    assert all(np.sort(paths_FCs) == np.sort(paths_heritability)), 'heritabilities not computed on right FCs'
