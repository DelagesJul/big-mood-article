import os
import yaml
import configparser
import argparse
from generate_config_log import generate_tgcc_scripts

"""
This scripts is usefull if a config_log doesn't have submit tgccc scripts.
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

    # TGCC scripts location
    tgcc_scripts_dir = config_paths['TGCC']['ANALYSIS_NAME']
    
    # Generate the bash scripts to msub on the TGCC with the given config_name
    generate_tgcc_scripts(config_id, tgcc_scripts_dir, config_parameters)
    print(f'Successfully generated a copy of TGCC scripts for config_log {config_id}')