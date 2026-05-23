import os
import shutil
import yaml
import subprocess
import configparser
import argparse
import pandas as pd
import numpy as np
import math
import glob
from datetime import datetime
import sys
sys.path.append('.')

from build_and_run_utils import run_sh_process_wait

def get_plink_cmd(plink2, bfile, lead_snps_path, out):
    """
    Build gwas command

    Inputs: - plink1 : path to plink2
            - bfile : path and file name prefix (without file type) for .bed, .bim, .fam files
            - lead_snps_path : path to the lead snps file for the given chromosome
            - out : output path and file name prefix

    Output: - cmd : gwas command
    """
    cmd = f'{plink2} --bfile {bfile} --export ped --extract {lead_snps_path} --out {out}'
    return cmd

def get_gwas_arguments(chr, config_paths, cohort_name, FUMA_dl_path):
    """
    Get input paths for mostest computation

    Inputs: - chr : chromosome number
            - config_paths : config file with all path
            - cohort_name : name of the cohort config
            - FUMA_dl_path : path to the FUMA download

    Output: - bfile : path and file name prefix (without file type) for .bed, .bim, .fam files
            - out : output path and file name prefix

    Steps : - if script name already exists in script_dir, remove it
            - write script with correct syntax
            - return path
    """
    plink2 = config_paths['SOFTWARES']['PLINK2_ROOT']
    file_path = glob.glob(os.path.join(config_paths['USER_DATA']['DATA'], 'plink_extracted', cohort_name, f'chr{chr}_imputed*.bed'))[0]
    bfile = file_path.split('.bed')[0]
    
    out = os.path.join(FUMA_dl_path, 'chr_sample', f'chr{chr}_sample')
    # create directory if not already exist
    os.makedirs(out, exist_ok=True)
    return plink2, bfile, out

if __name__ == '__main__':
    # Get parse arguments
    parser = argparse.ArgumentParser(description='Config log and output folder')
    parser.add_argument('--config_log', type=str, required=True, help="config log id to run")
    parser.add_argument('--fuma_name', type=str, required=True, help="name of the FUMA analysis")
    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)
 
    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)

    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']    
    
    FUMA_dl_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'FUMA', f'FUMA_{args.fuma_name}')
    indSigSNP_df = pd.read_csv(os.path.join(FUMA_dl_path, 'IndSigSNPs.txt'), sep='\t')
    
    for chr in np.unique(indSigSNP_df.chr.values):
        # for chr in np.unique(fuma_ind_snp.chr.values):
        plink2, bfile, out = get_gwas_arguments(chr, config_paths, cohort_name, FUMA_dl_path)
        #TODO CHANGE SNPS AND INSTEAD TAKE A LIST OF SELECTED SNPS
        # Save the top lead SNP for each chromosme
        lead_snps = indSigSNP_df[indSigSNP_df.chr == chr]['rsID']
        lead_snps_path = os.path.join(out, f'chr{chr}_snps.txt')
        lead_snps.to_csv(lead_snps_path, index=False, header=None)
        # Build a Plink command to extract the phenotype for each individual in a .ped file
        cmd = get_plink_cmd(plink2, bfile, lead_snps_path, os.path.join(out, f'chr{chr}_snps_sample'))

        # Execute command
        command = ["sh -c '", cmd, "'"]
        run_sh_process_wait(cmd = command, shell = True)