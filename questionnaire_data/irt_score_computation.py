import os
import sys
import yaml
import configparser
import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import pickle
from girth.unidimensional.polytomous.grm_mml import grm_mml

sys.path.append('.')

from questionnaire_data.preprocess_functions import get_categorical_column_subnames


def extract_labels(medical_diagnostic_df):
    X = medical_diagnostic_df.copy()
    online_bipolar_status = X.pop('Online follow-up bipolar status')
    self_bipolar_status = X.pop('Self-reported manic or bipolar disorder status')
    medical_bipolar_status = X.pop('Medical record bipolar disorder status')
    drug_bipolar_status = X.pop('Medication associated with bipolar disorder status')
    all_bipolar_status = pd.concat([online_bipolar_status,self_bipolar_status,medical_bipolar_status,drug_bipolar_status],axis=1)

    online_manic_status = X.pop('Online follow-up manic status')
    medical_manic_status = X.pop('Medical record manic disorder status')
    all_manic_status = pd.concat([online_manic_status,self_bipolar_status,medical_manic_status],axis=1)

    online_depressive_status = X.pop('Online follow-up depressive status')
    self_depressive_status = X.pop('Self-reported depressive disorder status')
    medical_depressive_status = X.pop('Medical record depressive disorder status')
    drug_depressive_status = X.pop('Medication associated with depressive disorder status')
    all_depressive_status = pd.concat([online_depressive_status,self_depressive_status,medical_depressive_status,drug_depressive_status],axis=1)

    return all_manic_status, all_depressive_status, all_bipolar_status

def normalize_data(data, min=None, max=None):
    if min == None:
        min = np.min(data)
    if max == None:
        max = np.max(data)
    return (data - np.min(data)) / (np.max(data) - np.min(data))

def filter_other_diseases(X):
    def search_code(row, code):
        return code in row.split(',')

    X = X[(X['Mental health problems ever diagnosed by a professional'].apply(lambda x: search_code(x,'2'))==False)]
    X = X[(X['Diagnoses - ICD10'].str.contains('F1.5')==False) + (X['Diagnoses - ICD10'].str.contains('F2')==False)]
    return X

def build_and_save_irt_model(answers_df, irt_model_path):
    # Build the IRT model
    irt_model = grm_mml(answers_df.T.to_numpy())
    # Save the IRT model to a .json file
    with open(irt_model_path, 'wb') as f:
        pickle.dump(irt_model, f)

def irt_model_summary(answers_df, irt_model_path):
    # Load the IRT model dictionnary
    with open(irt_model_path, 'rb') as f:
        irt_model = pickle.load(f)
    
    scores = pd.DataFrame(
        normalize_data(irt_model['Ability']),
        columns = ['irt_score'],
        index = answers_df.index
    )
    item_parameters = pd.DataFrame(
        {
        'diff': irt_model['Difficulty'][:,0].round(2),
        'disc': irt_model['Discrimination'].round(2),
        },
        index = answers_df.columns
    )
    return  scores, item_parameters

def compute_sum_score(answers_df) -> pd.DataFrame:
    result = pd.DataFrame(answers_df.sum(axis=1))
    result.columns = ['sum_score']
    result['sum_score'] = result['sum_score']/result['sum_score'].max()
    return result

def main():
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
        config_questionnaire_data = config_parameters['Questionnaire_data']

    questionnaire_data_path = os.path.join(config_paths['USER_DATA']['DATA'],'questionnaire_data')
    metadata_dir = os.path.join(config_paths['USER_DATA']['CODE_ROOT'], 'questionnaire_data','metadata')

    # Build a dir for the results of symptom scores
    symptom_scores_dir = os.path.join(config_paths['USER_DATA']['RESULTS'],'symptom_scores')
    os.makedirs(symptom_scores_dir, exist_ok=True)

    # Build a dir for the results of IRT models
    irt_models_dir = os.path.join(symptom_scores_dir, 'irt_models')
    os.makedirs(irt_models_dir, exist_ok=True)
    
    # Get metadata files
    data_dict_df = pd.read_csv(
        os.path.join(metadata_dir,'Data_Dictionary_Showcase.tsv'),
        sep = "\t",
        dtype = {"FieldID": str}
    )

    codings_df = pd.read_csv(os.path.join(metadata_dir, "Codings.tsv"), index_col = "Coding", sep='\t')

    questionnaires = config_questionnaire_data['questionnaire_cols']
    # Get symptom column names
    depression_symptoms_col = get_categorical_column_subnames(questionnaires['CIDI-SF'], data_dict_df, codings_df)
    mania_symptoms_col = get_categorical_column_subnames(questionnaires['Bespoke'], data_dict_df, codings_df)
    mania_symptoms_col.remove("Manifestations of mania or irritability - Prefer not to answer")
    bipolar_symptoms_col = depression_symptoms_col + mania_symptoms_col

    # Load the clean answers df
    answers_cleaned = pd.read_csv(os.path.join(questionnaire_data_path,'questionnaires_answers_cleaned.tsv'), sep='\t', index_col='participant_id')

    # Compute sum scores
    ## Compute sum scores for bipolar symptoms
    print('Compute sum scores for bipolar symptoms')
    patients_scores_bip = compute_sum_score(answers_cleaned[bipolar_symptoms_col])
    patients_scores_bip = patients_scores_bip.add_prefix("bipolar_")
    patients_scores_bip.to_csv(os.path.join(symptom_scores_dir, "sum_scores_bipolar.tsv"), sep='\t')

    ## Compute IRT scores for depression symptoms
    print('Compute sum scores for depression symptoms')
    patients_scores_dep = compute_sum_score(answers_cleaned[depression_symptoms_col])
    patients_scores_dep = patients_scores_dep.add_prefix("depression_")
    patients_scores_dep.to_csv(os.path.join(symptom_scores_dir, "sum_scores_depression.tsv"), sep='\t')

    ## Compute IRT scores for mania symptoms
    print('Compute sum scores for mania symptoms')
    patients_scores_man = compute_sum_score(answers_cleaned[mania_symptoms_col])
    patients_scores_man = patients_scores_man.add_prefix("mania_")
    patients_scores_man.to_csv(os.path.join(symptom_scores_dir, "sum_scores_mania.tsv"), sep='\t')

    # Compute IRT scores
    ## Compute IRT scores for bipolar symptoms
    print('Compute IRT scores for bipolar symptoms')
    irt_scores_bipolar_path = os.path.join(irt_models_dir, 'irt_scores_bipolar.pkl')
    build_and_save_irt_model(answers_cleaned[bipolar_symptoms_col], irt_scores_bipolar_path)
    patients_scores_bip, question_scores_bip = irt_model_summary(answers_cleaned[bipolar_symptoms_col], irt_scores_bipolar_path)
    patients_scores_bip = patients_scores_bip.add_prefix("bipolar_")
    patients_scores_bip.to_csv(os.path.join(symptom_scores_dir, "irt_scores_bipolar.tsv"), sep='\t')

    ## Compute IRT scores for depression symptoms
    print('Compute IRT scores for depression symptoms')
    irt_scores_depression_path = os.path.join(irt_models_dir, 'irt_scores_depression.pkl')
    build_and_save_irt_model(answers_cleaned[depression_symptoms_col], irt_scores_depression_path)
    patients_scores_dep, question_scores_dep = irt_model_summary(answers_cleaned[depression_symptoms_col], irt_scores_depression_path)
    patients_scores_dep = patients_scores_dep.add_prefix("depression_")
    patients_scores_dep.to_csv(os.path.join(symptom_scores_dir, "irt_scores_depression.tsv"), sep='\t')

    ## Compute IRT scores for mania symptoms
    print('Compute IRT scores for mania symptoms')
    irt_scores_mania_path = os.path.join(irt_models_dir, 'irt_scores_mania.pkl')
    build_and_save_irt_model(answers_cleaned[mania_symptoms_col], irt_scores_mania_path)
    patients_scores_man, question_scores_man = irt_model_summary(answers_cleaned[mania_symptoms_col], irt_scores_mania_path)
    patients_scores_man = patients_scores_man.add_prefix("mania_")
    patients_scores_man.to_csv(os.path.join(symptom_scores_dir, "irt_scores_mania.tsv"), sep='\t')    

    ## Output result parameters for each question
    print("Export item scores")
    results_questions = pd.DataFrame(
        [],
        columns=[
            'diff_bp', 'disc_bp',
            'diff_dep', 'disc_dep',
            'diff_man', 'disc_man',
            ],
        index=bipolar_symptoms_col
    )

    results_questions[['diff_bp','disc_bp']] = question_scores_bip[['diff','disc']]
    results_questions[['diff_dep','disc_dep']] = question_scores_dep[['diff','disc']]
    results_questions[['diff_man','disc_man']] = question_scores_man[['diff','disc']]

    results_questions.to_csv(os.path.join(symptom_scores_dir, 'results_questions.tsv'), sep='\t')


if __name__ == '__main__':
    main()
