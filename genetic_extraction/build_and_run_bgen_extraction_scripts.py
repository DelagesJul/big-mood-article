#!/bin/python
import os
import shutil
import yaml
import subprocess
import configparser
import argparse
from datetime import datetime
import sys
sys.path.append('.')

from build_and_run_utils import run_sh_process_no_wait

from genetic_extraction.make_extraction_command import make_extraction_command
from genetic_extraction.make_qc_command import make_qc_command

"""
Perform genetic extraction for each chromosome.

Arguments:
- thread-num : number of threads for each phenotype process
- container-name : container in which commands will be executed. Must contain GCTA software
- output-folder : folder in which bash scripts and execution logs will be written
- time-limit : time limit for a job to be executed

Outputs:
- `chrN_imp.bed/.bim/.fam/.log` and  `chrN_imputed_rsfmri_gX.XX_mX.XX_hweX.bed` files inside `data/plink_extracted` folder for each chromosome N

Steps:
- get paths and bgen file names
- for each chromosome:
    - build plink command for filtration
    - build plink command for genetic qc
    - write bash script to run command on tgcc
    - launch job for this script


@author ulysse boureau, adapted from the code of Nabil Vindas
"""

def saveSubmissionScriptTGCC(script_name, cmd_list, container, nbCores, script_dir, logs_folder, time_limit):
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
        file.write( '#!/bin/bash/ \n\n' )
        file.write( f'# created automatically by `build_and_run_bgen_extraction_scripts.py` on the date = {datetime.now().strftime("%d/%m/%Y %H:%M:%S")} \n\n' )
        file.write( f'#MSUB -r {script_name} \n' )
        file.write( '#MSUB -n 1\n' )
        file.write( f'#MSUB -c {nbCores} \n' )
        file.write( '#MSUB -N 1 \n' )
        file.write( f'#MSUB -T {time_limit} \n' )
        file.write( f'#MSUB -o {stdOutJobPath} \n' )
        file.write( f'#MSUB -e {stdErrJobPath} \n' )
        file.write( f'#MSUB -q rome \n' )
        file.write( '#MSUB -A gen13800 \n' )
        file.write( '#MSUB -m work,workflash \n\n' )

        file.write( 'module switch dfldatadir/n4h00001\n\n' )
        
        cmd_str = ' && '.join(cmd_list)
        file.write( f"ccc_mprun -c {nbCores} -C {container} "
                    f"-- sh -c '{cmd_str}' \n"
            )

    return( save_path )

if __name__ == '__main__':

    # Get cli arguments
    parser = argparse.ArgumentParser(description='Process a chunk of images')
    parser.add_argument('--thread-num', type=str, required=True, help='number of threads to greml process')
    parser.add_argument('--container-name', type=str, required=True, help='container in which commands will be executed')
    parser.add_argument('--time-limit', type=str, required=True, help='time limit for a job to be executed')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')

    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)
        config_genetic_extraction = config_parameters['Genetic_extraction']

    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']

    # Create dir where to save TGCC scripts
    tgcc_gen_ex_path = os.path.join(config_paths['TGCC']['ANALYSIS_NAME'], 'genetic_extraction')
    os.makedirs(tgcc_gen_ex_path, exist_ok=True)

    tgcc_outdir = os.path.join(tgcc_gen_ex_path, 'config_logs', args.config_log)

    # Create scripts and log folders
    shutil.rmtree(tgcc_outdir, ignore_errors=True)
    os.makedirs(tgcc_outdir)

    scripts_folder = os.path.join(tgcc_outdir, 'scripts')
    logs_folder = os.path.join(tgcc_outdir, 'logs')

    os.makedirs(scripts_folder, exist_ok=True)
    os.makedirs(logs_folder, exist_ok=True)

    # Compute mostest for each phenotype
    for chromosome in config_genetic_extraction['chromosomes']:
        # Build genetic extraction command
        filter_cmd = make_extraction_command(chromosome, config_paths, config_genetic_extraction, cohort_name)
        qc_cmd = make_qc_command(chromosome, config_paths, config_genetic_extraction, cohort_name)

        cmd_list = [filter_cmd, qc_cmd]

        # Write bash script
        script_name = f'GeneticExtraction_chr{chromosome}'
        save_path = saveSubmissionScriptTGCC(script_name, cmd_list, args.container_name, args.thread_num,
                                             scripts_folder, logs_folder, time_limit=args.time_limit)

        # Launch job
        command = [ 'ccc_msub', save_path ]
        print(f'Launch script for chromosome {chromosome}')
        run_sh_process_no_wait( cmd = command, shell = True )
