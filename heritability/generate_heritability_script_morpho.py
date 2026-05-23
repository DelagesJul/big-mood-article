import os
import shutil
import argparse
import configparser
import yaml
import glob
import pandas as pd
from tqdm import tqdm
from datetime import datetime
import sys
sys.path.append('.')

from config.config_utils import get_corr_morpho_config
from config.generate_config_log import insert_bash_script_line
from residualization.residualization import get_used_covars, clean_names

"""
Generate a TGCC script with the GCTA command to compute heritability for each morpho measures.

The generation of this script is based on a template that is edited by adding informations.

Arguments:
- thread-num : number of threads for each phenotype process
- container-name : container in which commands will be executed. Must contain GCTA software
- time-limit : time limit for a job to be executed
- config_log : config log for the script to be run on

Outputs:
- config_log/*morpho_config*/heritability.sh

Steps:
- create the directory architecture of heritability results and tgcc config_log
- insert needed informations for the morpho_config to be launched

Decription of the GCTA command :

inputs: - kinship matrice
        - a phenotype
        - covariates (covars and qcovars)
output: - heritability '.hsq' file and '.log', inside `results/heritability` folder

steps:  - compute heritability analysis on kinship matrices and morpho measures (checking for covariates)

@author Julien Delages, adapted from the code of Ulysse Boureau adapted from the code of Nabil Vindas
"""

def generate_taskfile_heritability(morpho_path, var, morpho_measures, config_paths, result_folder, cohort_name):
    gcta_dir = config_paths['SOFTWARES']['GCTA1.94.1_ROOT']
    kinship_config = glob.glob(os.path.join(config_paths['USER_DATA']['RESULTS'], 'kinship_matrix', cohort_name, '*grm.gz'))[0].split('.grm')[0].split('/')[-1]
    kinship_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'kinship_matrix', cohort_name, kinship_config)
    data_dir = config_paths['USER_DATA']['DATA']
    covariates_dir = os.path.join(data_dir, 'covariates', cohort_name)
    
    taskfile_path = os.path.join(result_folder, f'association_morpho_{var}_taskfile.txt')
    if os.path.exists(taskfile_path):
        os.remove(taskfile_path)

    task_list = []
    base_prefix = f'1-{64} pcocc-rs run bigmood1 -- {gcta_dir} --grm-gz {kinship_path} '
    

    for morpho_measure in morpho_measures:
        #TODO à changer
        # single_morpho_path = os.path.join(morpho_path, morpho_measure)
        # output_file = os.path.join(result_folder, fc)
        # if not os.path.exists(output_file + '.hsq'):
        #     fonction_call = f"--pheno {single_fc_path} --covar {os.path.join(covariates_dir, 'covars.cov')} --qcovar {os.path.join(covariates_dir, 'qcovars.cov')} "\
        #             + f"--reml --out {output_file} --thread-num 32"
        #     task_list.append(base_prefix + fonction_call)
    
    with open(taskfile_path, 'w') as f:
        for task in task_list:
            f.write(task + '\n')
    
    return taskfile_path, len(task_list)

def saveSubmissionScriptTGCC(script_name, nbTasks, cmds, script_dir, logs_folder, code_dir):
    """
    Create bash script with tgcc job configuration parameters to run specified command.

    Inputs: - script_name : name of the task
            - nbCores : number of tasks to be allocated to the job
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
        file.write( f'# created automatically by `generate_heritability_script.py` on the date = {datetime.now().strftime("%d/%m/%Y %H:%M:%S")} \n\n' )
        file.write( f'#MSUB -r {script_name} \n' )
        file.write( f'#MSUB -n {nbTasks}\n' )
        file.write( f'#MSUB -c 64 \n' )
        file.write( '#MSUB -T 15000 \n' )
        file.write( f'#MSUB -o {stdOutJobPath} \n' )
        file.write( f'#MSUB -e {stdErrJobPath} \n' )
        file.write( f'#MSUB -q rome \n' )
        file.write( '#MSUB -A gen13800 \n' )
        file.write( '#MSUB -m work,workflash \n' )
        file.write( '#MSUB -F \n\n' )
        file.write( 'module switch dfldatadir/n4h00001 \n')

        file.write( f'cd {code_dir} \n\n')

        for cmd in cmds:
            file.write( cmd + '\n\n')

    return( save_path )

class heritability_morpho_tgcc:

    def __init__(self, ntasks, config_log, correlated):
        self.ntasks = ntasks
        self.config_log = config_log
        self.correlated = correlated

        self.config_setup()
        if self.correlated:
            self.get_bootstrap_permutation_test_morpho()
        else:
            self.get_morpho_measure()
        self.generate_heritability_tgcc_bash_script()
    
    def config_setup(self):
        """
           
        """
        print('Import parameters and data')
        # Load config path file
        config_paths = configparser.ConfigParser()
        config_paths.read('config_paths.ini')

        config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], self.config_log)

        # Load config parameters file
        with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
            config_parameters = yaml.safe_load(file)

        # Create 'results/heritability' if not exists
        heritability_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'heritability')
        os.makedirs(heritability_dir, exist_ok=True)

        # Create dir where to save TGCC heritability scripts
        heritability_tgcc_path = os.path.join(config_paths['TGCC']['ANALYSIS_NAME'], 'heritability')
        os.makedirs(heritability_tgcc_path, exist_ok=True)
        
        tgcc_heri_config_path = os.path.join(heritability_tgcc_path, 'config_logs')
        os.makedirs(tgcc_heri_config_path, exist_ok=True)

        if self.correlated:
            morpho_measures = config_parameters['Morphometry']['measures']  # This is a list
            asssociations_folder_paths = []

            for measure in morpho_measures:
                corr_config = get_corr_morpho_config(config_parameters, measure)
                outdir = os.path.join(heritability_dir, corr_config)
                os.makedirs(outdir, exist_ok=True)

                tgcc_outdir = os.path.join(tgcc_heri_config_path, corr_config)
                # Create scripts and log folders
                shutil.rmtree(tgcc_outdir, ignore_errors=True)
                os.makedirs(tgcc_outdir)

                scripts_folder = os.path.join(tgcc_outdir, 'scripts')
                logs_folder = os.path.join(tgcc_outdir, 'logs')

                os.makedirs(scripts_folder, exist_ok=True)
                os.makedirs(logs_folder, exist_ok=True)

                folder_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'associations_morpho', corr_config)
                asssociations_folder_paths.append((measure, folder_path))  # Pair measure with path

            
        # else:
        #     outdir = os.path.join(heritability_dir, fc_config)
        #     os.makedirs(outdir, exist_ok=True)
        #     tgcc_outdir = os.path.join(tgcc_heri_config_path, fc_config)   

        # Get cohort_name
        cohort_name = config_parameters['IDs_selection']['cohort_name']
        

        self.scripts_folder = scripts_folder
        self.logs_folder = logs_folder
        self.config_parameters = config_parameters
        self.config_paths = config_paths
        self.cohort_name = cohort_name
        self.outdir = outdir
        # self.fc_path = fc_path      
        return self
    
    def get_bootstrap_permutation_test_morpho(self):
        config_corr_variables = self.config_parameters['Questionnaire_data']['matrix_assoc_endophenotypes']
        bootstrap_morpho_corr_var = {}
        for corr_var in config_corr_variables:
            significant_morpho_measures = pd.read_csv(
                os.path.join(self.asssociations_folder_path, f'association_morpho_{corr_var}', 'permutation_test_morpho.tsv')
                )['Endophenotype'].tolist()
            bootstrap_morpho_corr_var.update({corr_var: significant_morpho_measures})
        self.bootstrap_morpho_corr_var = bootstrap_morpho_corr_var
        return self

    def get_morpho_measure(self):
        # FCs = [fc.split('.phe')[0] for fc in os.listdir(self.fc_path) if 'phe' in fc]
        # self.var_FC = {'no_corr': FCs}
        return self

    def generate_heritability_tgcc_bash_script(self):
        for var, morpho_measure in self.bootstrap_morpho_corr_var.items():
            result_folder = os.path.join(self.outdir, f'association_morpho_{var}')
            os.makedirs(result_folder, exist_ok=True)
            # Prepare tasklists for association morpho measures-score computation
            taskfile_path, nb_tasks_lines = generate_taskfile_heritability(self.fc_path, var, morpho_measure, self.config_paths, 
                                                           result_folder, self.cohort_name)

            script_name = f'heritability_morpho_{var}'
            cmds = [
                f"ccc_mprun -B {taskfile_path}",
            ]
            if int(self.ntasks) > nb_tasks_lines:
                self.ntasks = str(nb_tasks_lines)
            script_path = saveSubmissionScriptTGCC(script_name, self.ntasks, cmds, 
                                                   self.scripts_folder, self.logs_folder, code_dir=self.config_paths['USER_DATA']['CODE_ROOT'])
            print(script_path)

if __name__ == '__main__':
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description="Config log to load")
    parser.add_argument('--ntasks', type=str, required=True, help='number of tasks in parallel')
    parser.add_argument('--config_log', type=str, required=True, help="config log id to run")
    parser.add_argument('--correlated', type=str, required=True, help="are the morpho measures previously associated with a phenotype ?")
    args = parser.parse_args()

    if args.correlated == 'True':
        correlated = True
    elif args.correlated == 'False':
        correlated = False
    else: ValueError("The correlated argument is neither 'True' nor 'False', chose one of the two solutions")

    heritability_morpho_tgcc(args.ntasks, args.config_log, correlated)