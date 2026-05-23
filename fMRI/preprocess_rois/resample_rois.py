#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on 25 Aug 2023

@author: ulysse boureau

This script can be used to resample ROIs to the same shape as the rsfMRI images.
For instance if your ROIs have a (128,128,64) shape and you images are (64,64,32) you
will need to reshape your ROIs to (64,64,32).
Note that this is performed automatically when you extract time series with nilean.maskers.NiftiMapsMasker
but it is computationnaly expensive for large databases (resampling performed for each image).

You should change  `input_roi_path` and `resampled_roi_path` according to your ROIs location
"""

import os
import yaml
import configparser
import argparse
from nilearn.image import resample_to_img, load_img


if __name__ == '__main__':
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description="Config log to load")
    parser.add_argument('--atlas_name', type=str, required=True, help="atlas to split")
    parser.add_argument('--config_log', type=str, required=True, help="config log id to run")
    
    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)

    atlas_name = args.atlas_name

    input_roi_path = os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', 'splitted_ROIs', atlas_name)
    
    resampled_roi_dir = os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', 'resampled_ROIs')
    os.makedirs(resampled_roi_dir, exist_ok=True)
    outdir = os.path.join(resampled_roi_dir, atlas_name)
    os.makedirs(outdir, exist_ok=True)

    rois_to_resample = os.listdir(input_roi_path)

    link_rfmri = config_paths['UKB']['RSFMRI_ROOT']
    link_rfmri_b = config_paths['UKB']['RSFMRIB_PATH']

    # Find a template subject
    template_img = None
    for subject in os.listdir(link_rfmri):
        img_path = os.path.join(link_rfmri, subject, config_parameters['IDs_selection']['session'], link_rfmri_b)
        if os.path.exists(img_path):
            template_img = img_path
            print("target image shape : ", load_img(template_img).shape)
            break

    print('original ROI shape : ', load_img(os.path.join(input_roi_path, rois_to_resample[0])).shape)
    for roi in rois_to_resample:
        print(roi)
        roi_img = load_img(os.path.join(input_roi_path, roi))
        resampled_roi = resample_to_img(roi_img, template_img, interpolation='nearest') #you can also choose interpolation='linear' but that will make your interpolated mask non binary
        resampled_roi.to_filename(os.path.join(outdir, roi))
