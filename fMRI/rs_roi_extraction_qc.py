import numpy as np
import pandas as pd
import os
import yaml
import glob
import configparser
import argparse
from tqdm import tqdm
import sys
sys.path.append('.')

from config.config_utils import get_time_series_config

# test for all the files corresponding to all the ids to exist and have a correct shape 

if __name__ == '__main__':
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description="Config log to load")
    parser.add_argument('--config_log', type=str, required=True, help="config log id to run")

    args = parser.parse_args()
    
    # Load config path file
    config_paths = configparser.ConfigParser() 
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)

    # Get cohort name
    cohort_name = config_parameters['IDs_selection']['cohort_name']
    # Inputs path/load
    subjects_id = pd.read_csv(os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv'), header=None, sep="\t")[0]

    atlas_name = config_parameters['fMRI']['atlas_name']
    
    # Get time series config
    time_series_config = get_time_series_config(config_parameters)

    path_sub_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'time_series', time_series_config)
    paths_sub = glob.glob(os.path.join(path_sub_dir, '*.npy'))
    paths_ROIs = glob.glob(os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', 'resampled_ROIs', atlas_name + '/*'))

    # Check that there are no duplicate time_series
    assert len(paths_sub) == len(set(paths_sub))

    # Check that all ids_kept have a time_series

    ## Extracting the ids from the file paths
    def extract_id(cell):
        return cell.split('sub-')[1].split('.npy')[0]   

    ids_sub = pd.Series(paths_sub).apply(extract_id).astype(int)

    #assert len(paths_sub) == len(ids), "every id's file must exist (and no other files too) here len(path_sub)=%d and len(ids)=%d" % (len(paths_sub), len(ids))
    assert subjects_id.isin(ids_sub).all(), f"every id kept must have a time series, subjects {subjects_id[subjects_id.isin(ids_sub) == False].tolist()} don't have a time series"

    # Reference sizes
    size = config_parameters['fMRI']['number_of_repetitions']
    n_rois = len(paths_ROIs)

    bad_subjects = []
    for i in tqdm(range(len(subjects_id))):
        sub_id = subjects_id[i]
        sub_img = np.load(os.path.join(path_sub_dir, f"sub-{sub_id}.npy"), allow_pickle=True) # print classic error if a file don't exist
        sub_size = sub_img.shape
        assert sub_size[1] == n_rois, "not the same number of ROIs {sub_size[1]} dimensions, but {n_rois} ROIs"
        assert size <= sub_size[0], f"subject {sub_id} time series have {sub_size[0]} repetitions but all subjects time_series must have at least {size} repetitions" # may be false if different durations of experiences for different people
        if len(np.unique(sub_img)) <= 1:
            bad_subjects.append(sub_id)
    
    assert len(bad_subjects) == 0, f"subject {bad_subjects} time series are full of zeros"
