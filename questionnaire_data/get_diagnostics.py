import os
import yaml
import configparser
import argparse
import pandas as pd
import sys
sys.path.append('.')

from questionnaire_data.preprocess_functions import get_diagnostics


if __name__ == '__main__':
# Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config log to load')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')

    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)
        config_questions = config_parameters['Questionnaire_data']

    # Create output dir if not exists for questionnaire_data, for a given cohort
    questionnaire_data_outdir = os.path.join(config_paths['USER_DATA']['DATA'], 'questionnaire_data')
    os.makedirs(questionnaire_data_outdir, exist_ok=True)

    preprocessed_data = pd.read_csv(os.path.join(questionnaire_data_outdir, 'preprocessed_data.tsv'), sep='\t')

    # Extract diagnosis
    mental_health_diagnostics = get_diagnostics(preprocessed_data, config_parameters)
    mental_health_diagnostics.to_csv(os.path.join(questionnaire_data_outdir, 'diagnostics.tsv'), sep='\t', index=False)