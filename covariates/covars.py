import pandas as pd
import os
import time
import yaml
import configparser
import argparse
import sys
sys.path.append('.')

"""
inputs: - covars (a bit everywhere)
output: - covars (2 files)

steps:  - select clean and save the covariate files
"""

if __name__ == '__main__':    
    start_time = time.time()
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config log to load')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')

    args = parser.parse_args()

    # Load config paths log
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters log
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file :
        config_parameters = yaml.safe_load(file)
        config_covariates = config_parameters['Covariates']

    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']
    
    ids_path = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv')
    covar_sex = config_paths['UKB']['COVAR_SEX_PATH'] # path to genetic sex
    covar_array = config_paths['UKB']['COVAR_ARRAY_PATH']
    covar_age_centre = config_paths['UKB']['COVAR_AGE_CENTER_PATH'] # path to age at assessment its center (they are all ses-2 here)
    covar_pcs = config_paths['UKB']['COVAR_PCS']

    # Output path
    covar_cohort_dir = os.path.join(config_paths['USER_DATA']['DATA'], 'covariates', cohort_name)
    os.makedirs(covar_cohort_dir, exist_ok=True)

    covars_path = os.path.join(covar_cohort_dir, 'covars.cov')
    qcovars_path = os.path.join(covar_cohort_dir, 'qcovars.cov')
    
    assert len(config_covariates)!=0, 'No covariates'
    assert any(config_covariates.values()), 'No covariates selected'

    # Extraction of covariates
    covars_list = ['FID', 'IID']
    qcovars_list = ['FID', 'IID']
    covars_df = pd.read_csv(ids_path, dtype=int, header=None, sep='\t', names=['FID', 'IID'])

    # Age at session 2
    if config_covariates['age_ses2'] : 
        covar_age_df = pd.read_csv(covar_age_centre, sep='\t')[['participant_id', '21003']] # ID and age
        covar_age_df.columns = ['IID', 'Age']
        covars_df = pd.merge(covars_df, covar_age_df, on=['IID'])
        qcovars_list.append('Age')
    
    # Genetic sex
    if config_covariates['genetic_sex'] : 
        covar_sex_df = pd.read_csv(covar_sex, sep='\t')[['participant_id', '22001']] # ID and genetic sex
        covar_sex_df.columns = ['IID', 'Sex']
        covar_sex_df = covar_sex_df[~covar_sex_df.Sex.isnull()] # suppress null value (we imply that null value = no genetic data)
        covar_sex_df.Sex = covar_sex_df.Sex.astype(int)
        covars_df = pd.merge(covars_df, covar_sex_df, on=['IID'])
        covars_list.append('Sex')
    
    # Genotyping array
    if config_covariates['array'] :         
        covar_array_df = pd.read_csv(covar_array, sep=' ')
        covar_array_df.rename(columns = {'genotyping.array':'Array'}, inplace = True)
        covars_df = pd.merge(covars_df, covar_array_df[['IID', 'Array']], on=['IID'])
        covars_list.append('Array')
    
    
    # 10 first PCS computed by UKB
    if config_covariates['10_first_pcs_ukb'] : 
        covar_pcs_df = pd.read_csv(covar_pcs, sep=' ')[['IID', 'PC1', 'PC2', 'PC3', 'PC4', 'PC5', 'PC6', 'PC7', 'PC8', 'PC9', 'PC10']] # 10 first PCS
        covars_df = pd.merge(covars_df, covar_pcs_df, on=['IID'])
        qcovars_list += ['PC1', 'PC2', 'PC3', 'PC4', 'PC5', 'PC6', 'PC7', 'PC8', 'PC9', 'PC10']
    
    # Assessment center
    if config_covariates['assessment_center'] : 
        center_covar_df = pd.read_csv(covar_age_centre, sep='\t')[['participant_id', '54']] # ID and assessment center
        center_covar_df = center_covar_df[center_covar_df['participant_id'].isin(covars_df['IID'])]
        center_covar_df.rename(columns={'participant_id' : 'IID', '54' : 'Assessment_center'}, inplace=True) # only newcastle and cheadle for this data
        #  inside column assessment_center, each value corresponds to one center:
        #   11025.0 : Centre_Cheadle
        #   11026.0 : Centre_Reading
        #   11027.0 : Centre_Newcastle
        #   11028.0 : Centre_Bristol
        covars_df = pd.merge(covars_df, center_covar_df, on=['IID'])
        covars_list.append('Assessment_center')

    # Group and save file
    covars_df[covars_list].to_csv(covars_path, index=None, sep='\t')
    covars_df[qcovars_list].to_csv(qcovars_path, index=None, sep='\t')

    print('fin -- time --- %s seconds ---' % (time.time() - start_time))       
