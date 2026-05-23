import numpy as np
import pandas as pd
import os
import yaml
import configparser
import argparse
import sys
sys.path.append('.')

"""
Test for the covars to have the right columns and ids
"""

if __name__ == '__main__':
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config log to load')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')

    args = parser.parse_args()

    #import path fime
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # inputs from config files
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file :
        config_parameters = yaml.safe_load(file)
        config_covariates = config_parameters['Covariates']
    
    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']
    
    path_ids = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv')
    ids = pd.read_csv(path_ids, header=None, sep='\t')

    path_covars = os.path.join(config_paths['USER_DATA']['DATA'], 'covariates', cohort_name, 'covars.cov')
    path_qcovars = os.path.join(config_paths['USER_DATA']['DATA'], 'covariates', cohort_name, 'qcovars.cov')
    covars = pd.read_csv(path_covars, sep='\t')
    qcovars = pd.read_csv(path_qcovars, sep='\t')
    covars_kept = covars.columns.values
    qcovars_kept = qcovars.columns.values

    covars_list = ['FID', 'IID']
    qcovars_list = ['FID', 'IID']

    assert all(covars_kept[0:2] == ['FID', 'IID']), 'First 2 columns of covars must be FID and IID'
    assert all(qcovars_kept[0:2] == ['FID', 'IID']), 'First 2 columns of qcovars must be FID and IID'

    if config_covariates['genetic_sex'] :
        assert 'Sex' in covars_kept, "Genetic sex 'Sex' missing in covars file"
        covars_list.append('Sex')
    
    if config_covariates['age_ses2'] :
        assert 'Age' in qcovars_kept, "Age at ses2 'Age' missing in qcovars file"
        qcovars_list.append('Age')
    
    if config_covariates['assessment_center'] :
        assert 'Assessment_center' in covars_kept, 'No assessment center in covars file'
        covars_list.append('Assessement_center')

    if config_covariates['array'] :
        assert 'Array' in covars_kept, 'Array missing in covars file'
        covars_list.append('Array')
        
    if config_covariates['10_first_pcs_ukb'] :
        PCs = ['PC1', 'PC2', 'PC3', 'PC4', 'PC5', 'PC6', 'PC7', 'PC8', 'PC9', 'PC10']
        assert len(np.intersect1d(PCs, qcovars_kept))==10, '10 PCS missing or not all present in qcovars file'
        qcovars_list += PCs

    if len(covars_list) != len(covars_kept) : print('Warning : more covars than those selected from config file')
    if len(qcovars_list) != len(qcovars_kept) : print('Warning : more qcovars than those selected from config file')
   
    # tests on ids
    assert all(np.sort(covars['IID']) == np.sort(ids[0])), "covars doesn't have the right ids"
    assert all(np.sort(qcovars['IID']) == np.sort(ids[0])), "qcovars doesn't have the right ids"

    print('Done. All tests passed')
