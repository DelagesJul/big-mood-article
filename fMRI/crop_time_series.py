import numpy as np
import os
from nilearn import maskers
import argparse
import configparser
import yaml
from tqdm import tqdm
import sys
import sys
sys.path.append('.')

from config.config_utils import get_fc_config

"""
inputs: - time series
output: - time series reshaped to the same number of time steps

steps:  - for each subject :
            - check size
            - reshape if necessary
            - return an error if size inferior to reference size

@author : ulysse boureau
"""

def crop_time_series(path, outdir, shape):
    """
    extract ROIs time series for a subject and save it as .npy file
    """
    time_series = np.load(path)
    if time_series.shape[0] > shape:
        np.save(outdir, time_series[:shape])
    elif time_series.shape[0] == shape:
        np.save(outdir, time_series)
    else:
        raise ValueError(f'{path} time series shape inferior to number of repetition')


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

    repetition_number = config_parameters['fMRI']['number_of_repetitions']
    # Get time series config
    time_series_config = get_fc_config(config_parameters)

    # Get paths
    time_series_folder = os.path.join(config_paths['USER_DATA']['RESULTS'], 'time_series_backup', time_series_config)
    output_folder = os.path.join(config_paths['USER_DATA']['RESULTS'], 'time_series', time_series_config)

    # Crop and save time series
    sub_list = os.listdir(time_series_folder)
    for i in tqdm(range(len(sub_list))):
        ts = sub_list[i]
        crop_time_series(os.path.join(time_series_folder,ts), os.path.join(output_folder,ts), repetition_number)

