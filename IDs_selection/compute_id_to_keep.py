import numpy as np
import pandas as pd
import random
import os
import yaml
import argparse
import configparser
import matplotlib.pyplot as plt
import sys
sys.path.append('.')

"""
inputs: - british subjects
        - list of files in ukb_ica
        - list of files in genetic data
output: - selection of subjects (depending on choosen criteria)

steps:  - compute subjects registered to mni
        - select n random british subjects among them

@author : Bastien Cogneau
"""

def find_common_subject(list1, list2, diff=False):
    # Convert lists to sets for faster search
    set1 = set(list1)
    set2 = set(list2)

    # Find common str with set intersections
    common_str = set1.intersection(set2)

    # Find str in list1 but not in list2
    if diff :
        diff_str = set1.difference(set2)
        return list(common_str), list(diff_str)

    return list(common_str)

def get_patients_with_fMRI_in_MNI(config_paths, config_ids_select):
    path_rsfmri = config_paths['UKB']['RSFMRI_ROOT']
    path_rsfmri_b = os.path.join(config_ids_select['session'], config_paths['UKB']['RSFMRIB_PATH'])

    subjects_with_fmri = os.listdir(config_paths['UKB']['RSFMRI_ROOT'])
    subjects_in_mni = []
    for sub in subjects_with_fmri :
        mni_path = os.path.join(path_rsfmri, sub, path_rsfmri_b)
        if os.path.exists(mni_path):
            subjects_in_mni.append(int(sub.split('-')[1]))
    
    return subjects_in_mni

def get_patients_with_morpho_measures(config_paths):
    morpho_measure_path = os.path.join(config_paths['UKB']['FREESURFER_ROOT'], 'aparc2009s_stats_rh_area.csv')

    morpho_measure_df = pd.read_csv(morpho_measure_path, sep=',')

    morpho_measure_df['rh.aparc.a2009s.area'] = morpho_measure_df['rh.aparc.a2009s.area'].str.replace('sub-','').str.replace('_ses-2','').str.replace('_ses-3','')
    morpho_measure_df['rh.aparc.a2009s.area'] = morpho_measure_df['rh.aparc.a2009s.area'].astype(int)
    
    subjects_with_morpho = morpho_measure_df['rh.aparc.a2009s.area'].tolist()
    return subjects_with_morpho

def get_british_status(config_paths):
    return np.loadtxt(config_paths['UKB']['BRITISH_PATH'], delimiter=' ', skiprows=1, dtype=int)

def get_patients_with_requested_ancestry(british_status, config_ids_select):
    to_include = np.full(british_status[:, 2].shape, False) # array full of False
    if config_ids_select['include_british']:
        to_include = to_include + (british_status[:, 2]==1)
    if config_ids_select['include_non_british']:
        to_include = to_include + (british_status[:, 2]==0)

    return british_status[to_include, 1]#.astype(str)

def get_patients_with_autosome_file(config_paths):
    return pd.read_csv(os.path.join(config_paths['UKB']['AUTOSOMES_ROOT'], 'autosomes.fam'), sep='\t', header=None)[0]

def get_patients_with_imputed_data(config_paths, config_ids_select):
    imputed_ids = pd.read_csv(os.path.join(config_paths['UKB']['IMPUTED_ROOT'], f'ukb_imp_chr{config_ids_select["chromosomes"][0]}_v3_s487395.sample'), sep=' ')['ID_1'][1:]
    for chr in config_ids_select['chromosomes'][1:] :
        imputed_ids = find_common_subject(imputed_ids, pd.read_csv(os.path.join(config_paths['UKB']['IMPUTED_ROOT'], f'ukb_imp_chr{chr}_v3_s487395.sample'), sep=' ')['ID_1'][1:]) # line 0 NULL
    return imputed_ids

def get_patients_with_covariate_data(config_paths, config_covariates):
    # genetic_sex
    if config_covariates['genetic_sex'] :   
        covar_sex = config_paths['UKB']['COVAR_SEX_PATH'] # path to genetic sex
        covar_sex_df = pd.read_csv(covar_sex, sep='\t')[['participant_id', '22001']] # ID and genetic sex
        covar_sex_df = covar_sex_df[~covar_sex_df['22001'].isnull()] # suppress null value (we imply that null value = no genetic data)
        list_subjects = covar_sex_df['participant_id']
    
    # array
    if config_covariates['array'] :
        covar_array = config_paths['UKB']['COVAR_ARRAY_PATH']
        covar_array_df = pd.read_csv(covar_array, sep=' ')['FID']
        list_subjects = find_common_subject(list_subjects, covar_array_df)
    
    # sex and center
    if config_covariates['age_ses2'] or config_covariates['assesment_centre'] :
        covar_age_center = config_paths['UKB']['COVAR_AGE_CENTER_PATH']
        covar_age_center_df = pd.read_csv(covar_age_center, sep='\t')['participant_id']
        list_subjects = find_common_subject(list_subjects, covar_age_center_df)
    
    # PCS
    if config_covariates['10_first_pcs_ukb'] :
        covar_pcs = config_paths['UKB']['COVAR_PCS']
        covar_pcs_df = pd.read_csv(covar_pcs, sep=' ')['FID']
        list_subjects = find_common_subject(list_subjects, covar_pcs_df)
    
    return list_subjects

def get_patients_with_mental_health_questionnaire(config_paths):
    # may be useless
    random_questionnaire_file_path = os.path.join(config_paths['UKB']['PHENOTYPE_ROOT'], 'ses-0' ,'anxiety-mental-health-online-follow-up.tsv')
    return pd.read_table(
            random_questionnaire_file_path, 
            index_col='participant_id'
        ).dropna(how='all').index.map(int).tolist()

def compute_summary_statistics(config_paths, list_subjects, outdir):
    covar_sex_df = pd.read_csv(config_paths['UKB']['COVAR_SEX_PATH'], sep='\t')[['participant_id', '22001']] # ID and genetic sex
    covar_sex_subjects = covar_sex_df[covar_sex_df['participant_id'].isin(list_subjects)]
    nb_female = np.sum(covar_sex_subjects['22001'] == 0)

    print(f'Genetic sex : {nb_female} females and {len(list_subjects) - nb_female} males')

    ## statistics on age
    covar_age_center_df = pd.read_csv(config_paths['UKB']['COVAR_AGE_CENTER_PATH'], sep='\t')[['participant_id', '21003']]
    covar_age_subjects = covar_age_center_df[covar_age_center_df['participant_id'].isin(list_subjects)]['21003']
    stats_age = [np.mean(covar_age_subjects), np.std(covar_age_subjects), np.min(covar_age_subjects), np.max(covar_age_subjects)] # mean, std, min, max

    print(f'Age statistics : mean = {stats_age[0]}, std = {stats_age[1]}, min = {stats_age[2]}, max = {stats_age[3]}')

    ## compute age distribution histogram
    plt.xlabel('Age (year)')
    plt.ylabel('Counts')
    plt.title('Age distribution inside the cohort')
    plt.hist(covar_age_subjects)
    plt.savefig(os.path.join(outdir, 'age_distribution.png'))

def main():
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config Log to load')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')
    parser.add_argument('--endophenotype', type=str, required=True, help='do we want to select subjects with fmri data ?')
    args = parser.parse_args()

    if args.endophenotype == 'True':
        endophenotype = True
        print('Endophenotype data is required')
    elif args.endophenotype == 'False':
        endophenotype = False
        print('No endophenotype data is required')
    
    # Import config path
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Import config parameters
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file :
        config_parameters = yaml.safe_load(file)

    config_ids_select = config_parameters['IDs_selection']
    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']

    outdir = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name)
    os.makedirs(outdir, exist_ok=True)

    # Check for questionnaire data
    if config_ids_select['questionnaire_data']:
        list_subjects = get_patients_with_mental_health_questionnaire(config_paths)
        print('number of subjects that have questionnaire data : ', len(list_subjects))
    
    if endophenotype:
        endophenotype_name = config_parameters['IDs_selection']['endophenotype']
        if endophenotype_name == 'fc':
            # subjects whose rsfMRI images has been registred to MNI space
            list_subjects = find_common_subject(list_subjects, get_patients_with_fMRI_in_MNI(config_paths, config_ids_select))
            print('subjects registred in MNI with questionnaire data:', len(list_subjects))
        if endophenotype_name == 'morpho':
            # subjects whose morphometrics measures are available
            list_subjects = find_common_subject(list_subjects, get_patients_with_morpho_measures(config_paths))
            print('subjects with morphometric measures available:', len(list_subjects))
        else:
            raise ValueError("The endophenotype name is not well selected in config_parameters.yml")

    # filtration for british ancestry
    british_status = get_british_status(config_paths)
    print('Subjects that have a known british status : ', len(find_common_subject(list_subjects, british_status[:,1], diff=False)))

    subjects_filtered_by_ancestry = get_patients_with_requested_ancestry(british_status, config_ids_select)
    list_subjects = find_common_subject(list_subjects, subjects_filtered_by_ancestry, diff=False)
    print('number of subjects after filtration by ancestry  :', len(list_subjects))

    # check for all the autosomes files to exists (needed if heritablility computation)
    if config_ids_select['heritability'] :
        id_autosomes = get_patients_with_autosome_file(config_paths)
        list_subjects = find_common_subject(list_subjects, id_autosomes)
        print('number of subjects with autosome file :', len(list_subjects))

    # check if all ids exists for every wanted chromosome
    id_imputed = get_patients_with_imputed_data(config_paths, config_ids_select)
    list_subjects = find_common_subject(list_subjects, id_imputed)
    print('number of subjects with genetic information for each chromosome : ',len(list_subjects))
    
    # Check for covariates to exists for every ids
    if config_ids_select['covariates'] :
        id_covars = get_patients_with_covariate_data(config_paths, config_parameters['Covariates'])
        list_subjects = find_common_subject(list_subjects, id_covars)
        print('number of subjects that have inforations on all covariates : ', len(list_subjects))        

    # random selection if wanted
    if config_ids_select['random_selection']: 
        random.seed(config_ids_select['random_seed'])
        list_subjects = random.sample(list_subjects, config_ids_select['random_files_number']) # list of subject ID 
    
    # compute summary statistics
    ## statistics on sex
    compute_summary_statistics(config_paths, list_subjects, outdir)

    # reindex ids and standard output with IID and FID columns
    list_subjects = pd.DataFrame({'IID' : list_subjects, 'FID' : list_subjects})
    id_imputed = pd.DataFrame({'IID' : id_imputed}) # to ensure the right id order
    ids_tsv = pd.merge(id_imputed, list_subjects) # use key from left frame (id_imputed) to get right order

    # save as csv
    print('Number of subjects kept : ', ids_tsv.shape[0])
    ids_tsv.to_csv(os.path.join(outdir, 'ids_kept.tsv'), sep='\t', header=None, index=False)

if __name__ == '__main__':
    main()
