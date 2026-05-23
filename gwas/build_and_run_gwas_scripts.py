#!/bin/python
import os
import shutil
import yaml
import subprocess
import configparser
import argparse
import pandas as pd
import glob
from datetime import datetime
import sys
sys.path.append('.')

from build_and_run_utils import run_sh_process_no_wait

def saveSubmissionScriptTGCC(script_name, nbCores, cmd, script_dir, logs_folder):
    """
    Create bash script with tgcc job configuration parameters to run specified command.

    Inputs: - script_name : name of the task
            - cmd : command to be executed by the script
            - container : container in which sofwtares are installed
            - nbCores : number of cores to be allocated to the job
            - script_dir : directory in which the script will be saved
            - logs_folder : directory in which the output logs will be stored

    Output: - save_path : path to the newly created script

    Steps : - if script name already exists in script_dir, remove it
            - write script with correct syntax
            - return path
    """

    save_path = os.path.join( script_dir, f'{script_name}.sh' )
    if os.path.isfile( save_path ) :
        os.remove( save_path )
    stdOutJobPath = os.path.join( logs_folder, f'{script_name}_%I.o' )
    stdErrJobPath = os.path.join( logs_folder, f'{script_name}_%I.e' )

    with open( save_path, 'w' ) as file :
        file.write( '#!/bin/bash \n\n' )
        file.write( f'# created automatically by `build_and_run_gwas_scripts.py` on the date = {datetime.now().strftime("%d/%m/%Y %H:%M:%S")} \n\n' )
        file.write( f'#MSUB -r {script_name} \n' )
        file.write( '#MSUB -n 1\n' )
        file.write( f'#MSUB -c {nbCores} \n' )
        file.write( '#MSUB -N 1 \n' )
        file.write( f'#MSUB -T 15000 \n' )
        file.write( f'#MSUB -o {stdOutJobPath} \n' )
        file.write( f'#MSUB -e {stdErrJobPath} \n' )
        file.write( f'#MSUB -q rome \n' )
        file.write( '#MSUB -A gen13800 \n' )
        file.write( '#MSUB -m work,workflash \n\n' )

        file.write( 'module switch dfldatadir/n4h00001\n\n' )
        file.write( f"ccc_mprun -c {nbCores} -C bigmood1 "
                    f"-- sh -c '{cmd}' \n"
            )

    return( save_path )

def get_gwas_cmd(plink2, bfile, ids_kept_path, pheno_path, covars_path, out):
    """
    Build gwas command

    Inputs: - plink2 : path to plink2
            - bfile : path and file name prefix (without file type) for .bed, .bim, .fam files
            - pheno_path : path to the phenotype file
            - out : output path and file name prefix

    Output: - cmd : gwas command
    """
    cmd = f'{plink2} --bfile {bfile} --keep {ids_kept_path} --covar {covars_path} --glm hide-covar --freq --out {out} --pheno {pheno_path} --threads 16'
    return cmd

def get_gwas_arguments(chromosome, config_paths, cohort_name_short, config_pheno_list):
    """
    Get input paths for mostest computation

    Inputs: - chromosome : chromosome number
            - config_paths : config file with all path
            - cohort_name_short : name of the cohort config without ancestry specification
            - config_pheno_list : list of strings with path to phenotype file from config_gwas['pheno_path'] without the file extension

    Output: - bfile : path and file name prefix (without file type) for .bed, .bim, .fam files
            - out : output path and file name prefix

    Steps : - if script name already exists in script_dir, remove it
            - write script with correct syntax
            - return path
    """
    plink2 = config_paths['SOFTWARES']['PLINK2_ROOT']
    file_path = glob.glob(os.path.join(config_paths['USER_DATA']['DATA'], 'plink_extracted', cohort_name_short, 'chr' + str(chromosome) + '_imputed*.bed'))[0]
    bfile = file_path.split('.bed')[0]
    
    directory = os.path.join(config_paths['USER_DATA']['RESULTS'], 'gwas', *config_pheno_list, 'chromosome_' + str(chromosome))
    # create directory if not already exist
    os.makedirs(directory, exist_ok=True)
    out = os.path.join(directory, 'gwas_chr_' + str(chromosome))    
    return plink2, bfile, out

if __name__ == '__main__':
    # Get parse arguments
    parser = argparse.ArgumentParser(description='Config log and output folder')
    parser.add_argument('--config_log', type=str, required=True, help="config log id to run")
    parser.add_argument('--nbCores', type=int, required=True, help='number of cpu per thread')
    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)
        config_gwas = config_parameters['GWAS']

    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']
    
    cohort_name_short = cohort_name.split('_')[0]  # Remove ancestry specification if any

    covars_path = os.path.join(config_paths['USER_DATA']['DATA'], 'covariates', cohort_name_short, 'covariates_gwas.txt')
    ids_kept_path = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv')

    gwas_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'gwas')
    pheno_path = os.path.join(config_paths['USER_DATA']['RESULTS'], *config_gwas['pheno_path'])
    pheno_name = config_gwas['pheno_path'][-1].split('.')[0]
    pheno_list = config_gwas['pheno_path'][:-1] + [pheno_name]
    # Create results output directories
    os.makedirs(gwas_dir, exist_ok=True)  # Create output directory for gwas results
    tgcc_outdir = os.path.join(config_paths['TGCC']['ANALYSIS_NAME'], 'gwas', pheno_name)
    os.makedirs(tgcc_outdir, exist_ok=True)  # Create output directory for specific config log on TGCC
    
    scripts_folder = os.path.join(tgcc_outdir, 'scripts')
    logs_folder = os.path.join(tgcc_outdir, 'logs')
    shutil.rmtree(scripts_folder, ignore_errors=True)  # Remove existing scripts directory on TGCC
    shutil.rmtree(logs_folder, ignore_errors=True)  # Remove existing logs directory on TGCC
    os.makedirs(scripts_folder, exist_ok=True)  # Create scripts directory on TGCC
    os.makedirs(logs_folder, exist_ok=True)  # Create logs directory on TGCC

    for chromosome in config_gwas['chromosomes']:
            # Build mostest command
            plink2, bfile, out = get_gwas_arguments(chromosome, config_paths, cohort_name_short, pheno_list)
            cmd = get_gwas_cmd(plink2, bfile, ids_kept_path, pheno_path, covars_path, out)

            # Write bash script
            script_name = f'GWAS_chr{chromosome}'
            save_path = saveSubmissionScriptTGCC(script_name, args.nbCores, cmd, scripts_folder, logs_folder)

            # Launch job
            command = [ 'ccc_msub', save_path ]
            print(f'Launch script for chromosome {chromosome}')
            run_sh_process_no_wait( cmd = command, shell = True )