#!/bin/python
import os
import shutil
import yaml
import subprocess
import configparser
import argparse
import glob
from datetime import datetime
import sys
sys.path.append('.')

from config.config_utils import get_corr_fc_config, get_fc_config, get_corr_morpho_config
from build_and_run_utils import run_sh_process_no_wait

"""
Compute mostest on each chromosome.

Arguments:
- output-folder : folder in which bash scripts and execution logs will be written

Outputs:
- matlab `mostest_chr_X.mat` and  `mostest_chr_X_zmat.mat` files inside `results/mostest/endophenotype_config/chromosome_X` folder for each chromosome

Steps:
- get paths and phenotype file names
- for each phenotype:
    - build gcta command for heritability computation
    - write bash script to run command on tgcc
    - launch job for this script


@author ulysse boureau, adapted from the code of Nabil Vindas
"""

def get_alambic_cmd(chromosome,data_path,results_path):
    """
    Build command string to run on alambic (not tested)
    """
    cmd_ressources = \
        '-q Nspin_run32 ' +\
        '-l ncpus=4,' +\
        'walltime=0:15:00,' +\
        'mem=4g '
    
    matlab_script = '\'' +\
            'addpath(genpath(pwd)); ' +\
            f'compute_mostest_chr({chromosome},{data_path},{results_path}); ' +\
            'exit;' +\
            '\''
    
    return 'qsub ' + cmd_ressources + '-- matlab -r ' + matlab_script

def saveSubmissionScriptTGCC(script_name, nbCores, cmd, script_dir, logs_folder):
    """
    Create bash script with tgcc job configuration parameters to run specified command.

    Inputs: - script_name : name of the task
            - nbCores : number of cores to be allocated to the job
            - cmd : command to be executed by the script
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

    with open( save_path, 'w' ) as file:
        file.write( '#!/bin/bash \n\n' )
        file.write( f"# created automatically by `build_and_run_mostest_script.py` on the date = {datetime.now().strftime('%d/%m/%Y %H:%M:%S')} \n\n" )
        file.write( f'#MSUB -r {script_name} \n' )
        file.write( '#MSUB -n 1\n' )
        file.write( f'#MSUB -c {nbCores} \n' )
        file.write( '#MSUB -N 1 \n' )
        file.write( '#MSUB -T 4000 \n' )
        file.write( f'#MSUB -o {stdOutJobPath} \n' )
        file.write( f'#MSUB -e {stdErrJobPath} \n' )
        file.write( f'#MSUB -q rome \n' )
        file.write( '#MSUB -A gen13800 \n' )
        file.write( '#MSUB -m work,workflash \n\n' )
        
        file.write( f'pcocc run -c {nbCores} -I mphen-genetics-0.1 '
                    #'-- '
                    #f'--env PYTHONPATH=/volatile/pySolar/pysolar-master --no-ep -- python3 '
                    f'{cmd} \n'
        )

    return( save_path )


def get_mostest_arguments(chromosome, config_paths, config_corr, corr_var, cohort_name):
    """
    Get input paths for mostest computation

    Inputs: - chromosome : chromosome number
            - config_paths : config file with all path
            - config_corr : name of the correlation endophenotype config
            - corr_var : name of the correlation variable

    Output: - pheno : path to residualized phenotypes file
            - bfile : path and file name prefix (without file type) for .bed, .bim, .fam files
            - out : output path and file name prefix

    Steps : - if script name already exists in script_dir, remove it
            - write script with correct syntax
            - return path
    """

    file_path = glob.glob(os.path.join(config_paths['USER_DATA']['DATA'], 'plink_extracted', cohort_name, 'chr' + str(chromosome) + '_imputed*.bed'))[0]
    bfile = file_path.split('.bed')[0]
    
    directory = os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest', config_corr, corr_var, 'chromosome_' + str(chromosome))
    # create directory if not already exist
    os.makedirs(directory, exist_ok=True)
    out = os.path.join(directory, 'mostest_chr_' + str(chromosome))

    return bfile, out

def run_mostest_for_config(config_paths, config_parameters, corr_config, association='True'):

    cohort_name = config_parameters['IDs_selection']['cohort_name']

    if association == 'False':
        # If no association, we just use the 'no_association' as config
        config_corr_variable = 'no_association'
        tgcc_outdir = os.path.join(config_paths['TGCC']['ANALYSIS_NAME'], 'mostest', corr_config, config_corr_variable)
        # Create output directories
        scripts_folder = os.path.join(tgcc_outdir, 'scripts')
        logs_folder = os.path.join(tgcc_outdir, 'logs')
        os.makedirs(scripts_folder, exist_ok=True)
        os.makedirs(logs_folder, exist_ok=True)

        pheno_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'residualization', corr_config, config_corr_variable, 'residualized_phenotypes.txt')
        if not os.path.isfile(pheno_path):
            print(f"Phenotype file not found: {pheno_path}")

        print(f'Running mostest for correlation variable: {config_corr_variable} with config: {corr_config}')
        # Submit MOSTest jobs for each chromosome
        submit_mostest_jobs(config_parameters, config_paths, corr_config, config_corr_variable,
                            cohort_name, pheno_path, scripts_folder, logs_folder)
    elif association == 'True':
        config_corr_variables = config_parameters['Questionnaire_data']['matrix_assoc_endophenotypes']
        for config_corr_variable in config_corr_variables:
            tgcc_outdir = os.path.join(config_paths['TGCC']['ANALYSIS_NAME'], 'mostest', corr_config, config_corr_variable)
            # Create output directories
            scripts_folder = os.path.join(tgcc_outdir, 'scripts')
            logs_folder = os.path.join(tgcc_outdir, 'logs')
            os.makedirs(scripts_folder, exist_ok=True)
            os.makedirs(logs_folder, exist_ok=True)
            pheno_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'residualization', corr_config, config_corr_variable, 'residualized_phenotypes.txt')
            if not os.path.isfile(pheno_path):
                print(f"Phenotype file not found: {pheno_path}")
                continue

            print(f'Running mostest for correlation variable: {config_corr_variable} with config: {corr_config}')
            # Submit MOSTest jobs for each chromosome
            submit_mostest_jobs(config_parameters, config_paths, corr_config, config_corr_variable,
                                cohort_name, pheno_path, scripts_folder, logs_folder)

def submit_mostest_jobs(config_parameters, config_paths, corr_config, config_corr_variable,
                        cohort_name, pheno_path, scripts_folder, logs_folder):
    """
    Submits MOSTest jobs for each chromosome as defined in the configuration.

    Parameters:
        config_parameters (dict): Configuration containing 'mvGWAS' and 'chromosomes'.
        config_paths (dict): Paths used for building bfile and output paths.
        corr_config (dict): Correlation configuration.
        config_corr_variable (str): Correlation variable key.
        cohort_name (str): Name of the cohort being analyzed.
        pheno_path (str): Path to the phenotype file.
        scripts_folder (str): Folder to save the submission scripts.
        logs_folder (str): Folder to save the log files.
    """
    for chromosome in config_parameters['mvGWAS']['chromosomes']:
        bfile, out = get_mostest_arguments(chromosome, config_paths, corr_config, config_corr_variable, cohort_name)

        cmd = f'mostest {pheno_path} {bfile} {out}'
        script_name = f'Mostest_chr{chromosome}'
        save_path = saveSubmissionScriptTGCC(script_name, 16, cmd, scripts_folder, logs_folder)

        print(f'Launch script for chromosome {chromosome}')
        run_sh_process_no_wait(cmd=['ccc_msub', save_path], shell=True)

if __name__ == '__main__':
    # Get parse arguments
    parser = argparse.ArgumentParser(description='Config log and output folder')
    parser.add_argument('--config_log', type=str, required=True, help="config log id to run")
    parser.add_argument('--association', type=str, required=True, help="are the endophenotypes previously associated with a phenotype ?")
    parser.add_argument('--overwrite', type=str, required=True, help="redo mostest even if it already exists ?")
    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)

    mostest_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest')
          
    endophenotype_name = config_parameters['IDs_selection']['endophenotype']

    if endophenotype_name == 'fc':
        if args.association == 'True':
            corr_config = get_corr_fc_config(config_parameters)
        else:
            corr_config = get_fc_config(config_parameters)
        print(f"Running mostest for {endophenotype_name} with config: {corr_config}")
        run_mostest_for_config(config_paths, config_parameters, corr_config, association=args.association)
    
    elif endophenotype_name == 'morpho':
        morpho_measures = config_parameters['Morphometry']['measures']
        for measure in morpho_measures:
            corr_config = get_corr_morpho_config(config_parameters, measure)
            mostest_outdir = os.path.join(mostest_dir, corr_config)
            os.makedirs(mostest_outdir, exist_ok=True)
            
            print(f"Mostest already computed for {corr_config}")
            if args.overwrite == 'True':
                print(f"Overwriting Mostest computation for {corr_config}")
                run_mostest_for_config(config_paths, config_parameters, corr_config, association=args.association)
            else:
                print(f"Skipping Mostest computation for {corr_config} as it already exists and overwrite is set to False.")