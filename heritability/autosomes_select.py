import os
import subprocess
import configparser
import argparse
import yaml
import sys
sys.path.append('.')

from config.config_utils import get_cohort_name
"""
inputs: - autosomes
        - subjects to keep
output: - autosome filtrated on subjects

steps:  - extract common fid/iid from autosomes 500k & id to keep
        - create file with the common fid/iid to keep
        - use plink to the extract the autosomes from autosomes 500k
"""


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

    # Get cohort_name
    cohort_name = get_cohort_name(config_parameters)
    # select subjects to keep and save file
    geno = os.path.join(config_paths['UKB']['AUTOSOMES_ROOT'], 'autosomes')
    keep = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv')

    autosomes_selected_dir = os.path.join(config_paths['USER_DATA']['DATA'], 'autosomes_selected')
    os.makedirs(autosomes_selected_dir, exist_ok=True)
    
    out_dir = os.path.join(autosomes_selected_dir, cohort_name)
    os.makedirs(out_dir, exist_ok=True)

    out_path = os.path.join(out_dir, 'autosomes_rsfmri')

    # filtration of autosomes on subjects keeped
    cmd = ' '.join([config_paths['SOFTWARES']['PLINK1.9_ROOT'],
                    '--bfile %s'% geno,
                    '--keep %s'% keep,
                    '--make-bed',
                    '--out %s'% out_path])

    p = subprocess.check_call(cmd, shell=True)
