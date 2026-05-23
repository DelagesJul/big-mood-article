import os
import argparse
import configparser
import yaml
import numpy as np
#TODO check if input_data instead of maskers is better
from nilearn import maskers
import sys
import glob
sys.path.append('.')

from config.config_utils import get_time_series_config

"""
inputs: - ROIs with one file per ROI
        - preprocessed rsfmri of a subject
output: - time series

steps:  - compute activity time series of each ROI

Make sure `results/time_series` exists, else it will throw an error
"""

def extract_time_series_of_subject(subject_id, masker, link, par_confounds, outdir):
    """
    Extract ROIs time series for a subject and save it as .npy file
    """
    time_series = masker.fit_transform(link, confounds=par_confounds) # compute transformation of rois
    # TODO:*** ValueError: Confound signal has an incorrect lengthSignal length: 490; confound length: 15.
    np.save(os.path.join(outdir, f"sub-{subject_id}"), time_series)

def main():
    # Parse argument
    parser = argparse.ArgumentParser(description="Process a chunk of images")
    parser.add_argument('--id', type=str, required=True, help="subject id of image to process")
    parser.add_argument('--config_log', type=str, required=True, help="config log id to run")

    args = parser.parse_args()

    # Get subject id
    subject_id = args.id

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)

    # Get image path
    link_rfmri = config_paths['UKB']['RSFMRI_ROOT']
    link_rfmri_b = config_paths['UKB']['RSFMRIB_PATH']
    link = os.path.join(link_rfmri,'sub-' + subject_id, 'ses-2', link_rfmri_b)

    # Get confounds path
    par_confounds_selected = config_parameters['fMRI']['par_confounds']
    if par_confounds_selected:
        link_rfmri_confounds = config_paths['UKB']['RSFMRIB_CONFOUNDS_PATH']
        par_confounds = os.path.join(link_rfmri,'sub-' + subject_id, 'ses-2', link_rfmri_confounds)
    else:
        par_confounds = None

    # Get local ROIs
    atlas_name = config_parameters['fMRI']['atlas_name']
    roi_folder = os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', 'resampled_ROIs', atlas_name)
    if not os.path.exists(roi_folder):
        raise FileNotFoundError(f"The atlas {atlas_name} has not been resampled.")
    
    atlas = glob.glob(os.path.join(roi_folder, '*.nii.gz'))

    allow_overlap = config_parameters['fMRI']['allow_overlap']
    sampling_period = config_parameters['fMRI']['sampling_period']
    high_var_confounds = config_parameters['fMRI']['high_variance_confounds']
    detrend = config_parameters['fMRI']['detrend']
    low_pass = config_parameters['fMRI']['low_pass']
    high_pass = config_parameters['fMRI']['high_pass']

    # Initialize mask
    masker = maskers.NiftiMapsMasker(
        maps_img = atlas,
        allow_overlap = allow_overlap, # error for resampling sometimes if False
        standardize = True,
        t_r = sampling_period,
        high_variance_confounds = high_var_confounds,
        detrend = detrend, # remove linear trend inside signal
        low_pass = low_pass, # cut of filter in Hertz, removes what is above Low-pass filtering improves specificity.
        high_pass = high_pass,
        memory_level = 0,
        verbose = 0)

    # Build a dir for the results of time series
    time_series_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'time_series')
    os.makedirs(time_series_dir, exist_ok=True)

    # Build a dir for the results of the time series config
    time_series_config = get_time_series_config(config_parameters)
    outdir = os.path.join(time_series_dir, time_series_config)
    os.makedirs(outdir, exist_ok=True)

    # Perform extraction
    extract_time_series_of_subject(subject_id, masker, link, par_confounds, outdir)

if __name__ == '__main__':
    main()
