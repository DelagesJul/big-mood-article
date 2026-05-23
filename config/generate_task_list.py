import os
import yaml
import configparser
import argparse
from generate_config_log import generate_config_tasks

"""
This scripts is usefull if the generation of tasks.txt has been modified in generate_config_log.py.
It regenerates the updated tasks.txt file for a given config_log
"""

if __name__ == '__main__':
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config Log to load')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')

    args = parser.parse_args()

    # Load config paths file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_id = args.config_log

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], config_id)

    # Load config parameters files to dupplicate
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file :
        config_parameters = yaml.safe_load(file)

    # Give the analysis_name as the config_name
    config_name = config_parameters['Analysis_name']
    config_output = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], config_name)

    # Generate the bash scripts to msub on the TGCC with the given config_name
    generate_config_tasks(config_parameters, config_name, config_output)
    print(f'Successfully updated tasks.txt for config_log {config_id}')