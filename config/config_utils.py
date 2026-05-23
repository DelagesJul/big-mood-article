import os
import numpy as np
import yaml
import configparser
import argparse

"""
Utils function to get config name of FC, time series extraction and morphometris measures based on the config_parameters of the analysis in question.

@author Julien Delages
"""

def get_time_series_config(config_parameters):
    # Get all the time series extraction parameters
    atlas_name = config_parameters['fMRI']['atlas_name']    
    allow_overlap = config_parameters['fMRI']['allow_overlap']
    sampling_period = config_parameters['fMRI']['sampling_period']
    high_var_confounds = config_parameters['fMRI']['high_variance_confounds']
    par_confounds = config_parameters['fMRI']['par_confounds']
    detrend = config_parameters['fMRI']['detrend']
    low_pass = config_parameters['fMRI']['low_pass']
    high_pass = config_parameters['fMRI']['high_pass']

    # Get the name of the cohort
    cohort_name = config_parameters['IDs_selection']['cohort_name']

    # Build a string with all the parameters that will differentiate time series extraction configs
    time_series_config = '_'.join([cohort_name, str(atlas_name), 'ovlp', str(allow_overlap)[0], 'tr', str(sampling_period), 
                                   'hvc', str(high_var_confounds)[0], 'con', str(par_confounds)[0],
                                   'det', str(detrend)[0], 'l', str(low_pass), 'h', str(high_pass)])
    return time_series_config.replace(' ', '_')

def get_fc_config(config_parameters):
    # Get the connectivity measure
    connectivity_measure = config_parameters['fMRI']['connectivity_measure']
    truncate_conn_measure = '_'.join(word[:4] for word in connectivity_measure.split())
    # Get the time series extraction config name
    time_series_config = get_time_series_config(config_parameters)
    # Build a string with all the parameters that will differentiate FC computation configs
    fc_config = '_'.join([time_series_config, truncate_conn_measure])
    return fc_config.replace(' ', '_')

def get_corr_fc_config(config_parameters):
    # Get the corr_fc_config, change as you want the name based on the confounds you want to change
    if "Mean rfMRI head motion, averaged across space and time points" in config_parameters['fMRI']['confounds']:
            corr_fc_config = '_'.join([get_fc_config(config_parameters), 'covars_plus'])
    else:
        corr_fc_config = get_fc_config(config_parameters)

    do_neurocombat = config_parameters['Residualization']['do_neurocombat']
    corr_fc_config = '_'.join([corr_fc_config,'ncb',str(do_neurocombat)[0]])
    return corr_fc_config

def get_corr_morpho_config(config_parameters, morpho_measure):
    do_neurocombat = config_parameters['Residualization']['do_neurocombat']
    corr_morpho_config = '_'.join([morpho_measure,'ncb',str(do_neurocombat)[0]])
    return corr_morpho_config