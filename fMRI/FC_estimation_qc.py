import numpy as np
import pandas as pd
import os
import glob
import configparser
import yaml
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_fc_config

# test for the files corresponding to every FC to exist and have the right size 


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

    # Get FC config
    fc_config = get_fc_config(config_parameters)
    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']

    # Inputs path/load
    subjects_id = pd.read_csv(os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv'), header=None, sep="\t")[0]

    path_sub_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'FC', fc_config)
    paths_FCs = glob.glob(os.path.join(path_sub_dir, '*.phe'))
    atlas_name = config_parameters['fMRI']['atlas_name']
    paths_ROIs = glob.glob(os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', atlas_name + '/*'))

    # Asserts len equals 
    n_rois = len(paths_ROIs)
    n_fc = n_rois*(n_rois - 1)/2
    assert n_fc == len(paths_FCs), 'every connectivity between each 2 roi files must exist (and no other files too)' # there exists n*(n-1)/2 connectivities for n rois
        
    k = 0
    for roi_a in paths_ROIs :
        for roi_b in paths_ROIs[k+1:] :
            path_fc = os.path.join(path_sub_dir, os.path.basename(roi_a).split('.')[0] + '_' + os.path.basename(roi_b).split('.')[0] + '.phe')
            size_fc = len(pd.read_csv(path_fc, sep='\t')) # return error if file doesn't exist
            assert size_fc == len(subjects_id), f'not the same number of subjects; {len(subjects_id)} subjects and {size_fc} ids in fc file'
        k += 1
