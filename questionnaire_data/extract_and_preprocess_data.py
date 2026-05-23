import os
import sys
import yaml
import configparser
import argparse
import pandas as pd
import numpy as np

sys.path.append('.')

from questionnaire_data.extraction_functions import extract_raw_data, get_items_id, get_patients_with_mental_health_questionnaire
from questionnaire_data.preprocess_functions import preprocess_data, clean_answer_df

def main():
    print('Get paths, metadata, participants and question ids for the analysis')

    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config log to load')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')
    # parser.add_argument('--data_type', type=str, required=True, help='[all, answers, diagnostics]')

    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)
        config_questions = config_parameters['Questionnaire_data']
        config_confounds = config_parameters['fMRI']['confounds']

    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']

    # Create output dir if not exists for questionnaire_data, for a given cohort
    questionnaire_data_outdir = os.path.join(config_paths['USER_DATA']['DATA'], 'questionnaire_data')
    os.makedirs(questionnaire_data_outdir, exist_ok=True)

    # Create output dir if not exists for covars, for a given cohort
    covars_data_path = os.path.join(config_paths['USER_DATA']['DATA'], 'covariates')
    os.makedirs(covars_data_path, exist_ok=True)
    
    covars_data_outdir = os.path.join(covars_data_path, cohort_name)
    os.makedirs(covars_data_outdir, exist_ok=True)

    # Get questions metadata
    metadata_dir = os.path.join(config_paths['USER_DATA']['CODE_ROOT'], 'questionnaire_data', 'metadata')
    
    data_dict_df = pd.read_csv(
        os.path.join(metadata_dir,'Data_Dictionary_Showcase.tsv'),
        sep = '\t',
        dtype = {'FieldID': str}
    )

    codings_df = pd.read_csv(os.path.join(metadata_dir, 'Codings.tsv'), index_col = 'Coding', sep='\t')

    drug_codes_df = pd.read_csv(os.path.join(metadata_dir, 'medications.tsv'), sep='\t')
    
    # Get all participants that answered mental health questionnaire, even if they don't have imaging data
    random_questionnaire_file_path = os.path.join(config_paths['UKB']['PHENOTYPE_ROOT'], 'ses-0' ,'anxiety-mental-health-online-follow-up.tsv')
    participants_list = get_patients_with_mental_health_questionnaire(random_questionnaire_file_path)
    
    # Get studied question list
    questionnaires = config_questions['questionnaire_cols']
    question_list = sum(list(questionnaires.values()), [])

    questions_df = get_items_id(question_list, data_dict_df)
    ## add diagnostic sources
    questions_df.loc['41270'] = 'Diagnoses - ICD10'
    questions_df.loc['20002'] = 'Non-cancer illness code, self-reported'
    questions_df.loc['20003'] = 'Treatment/medication code'
    questions_df.loc['20544'] = 'Mental health problems ever diagnosed by a professional'
    questions_df.loc['2090'] = 'Seen doctor (GP) for nerves, anxiety, tension or depression'

    # Get confounds
    confounds_items_df = get_items_id(config_confounds, data_dict_df)

    print('Extract raw data')
    raw_items_df = extract_raw_data(config_paths['UKB']['PHENOTYPE_ROOT'], participants_list, pd.concat([confounds_items_df, questions_df], axis=0))
    raw_answers_df = raw_items_df[np.unique(questions_df)]
    confounds_df = raw_items_df[np.unique(confounds_items_df)]

    raw_answers_df.to_csv(os.path.join(questionnaire_data_outdir, 'raw_answers.tsv'), sep='\t')
    confounds_df.to_csv(os.path.join(covars_data_path, 'confounds.tsv'), sep='\t')

    diagnostic_cols = config_questions['diagnostic_cols']
    #raw_answers_df = pd.read_csv(os.path.join(questionnaire_data_outdir, 'raw_answers.csv'), index_col='participant_id')
    print('Preprocess data')
    splitted_answers_df = preprocess_data(raw_answers_df, diagnostic_cols, codings_df, data_dict_df, drug_codes_df=drug_codes_df)
    splitted_answers_df.to_csv(os.path.join(questionnaire_data_outdir, 'preprocessed_data.tsv'), sep='\t')
    
    # remove diagnosis columns
    splitted_answers_df.drop(diagnostic_cols, axis=1, inplace=True)
    # remove subjects with no answer
    preprocessed_answers = splitted_answers_df.dropna(how='all')
    preprocessed_answers.to_csv(os.path.join(questionnaire_data_outdir, 'questionnaires_answers.tsv'), sep='\t')

    # clean preprocessed_answers
    preprocessed_answers_cleaned = clean_answer_df(preprocessed_answers, questionnaires, data_dict_df, codings_df)
    preprocessed_answers_cleaned.to_csv(os.path.join(questionnaire_data_outdir, 'questionnaires_answers_cleaned.tsv'), sep='\t')

if __name__ == '__main__':
    main()
