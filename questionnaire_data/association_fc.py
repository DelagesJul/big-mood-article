import os
import sys
import shutil
import yaml
import configparser
import glob
from datetime import datetime
import argparse
import pandas as pd
import numpy as np
from tqdm import tqdm

import statsmodels.formula.api as smf
import statsmodels.stats.multitest
from sklearn.experimental import enable_iterative_imputer
from sklearn.impute import SimpleImputer, IterativeImputer
from scipy.stats import pearsonr

sys.path.append('.')

from config.config_utils import get_fc_config, get_corr_fc_config
from residualization.residualization import get_used_covars, clean_names

def compute_association_fcs_tgcc(merged_fc_path, corr_var_df, covars_df, endophenotype_name, config_parameters, result_folder, nb_iteration, complete_iteration):
    # Export covars ans score data to tsv
    covars_pheno_df = pd.concat([covars_df, corr_var_df], axis=1, join='inner')
    
    input_data_path = os.path.join(result_folder, f'covars_and_{"_".join(corr_var_df.columns.tolist())}.tsv')
    covars_pheno_df.to_csv(input_data_path, sep='\t')
    
    trait = corr_var_df.columns.tolist()[0]

    resample = config_parameters['Endophenotype_association']['resample']
    permutation_test = config_parameters['Endophenotype_association']['permutation_test']
    do_neurocombat = config_parameters['Residualization']['do_neurocombat']

    if permutation_test:
        bootstraped_fc_path = os.path.join(result_folder.replace('pt_T', 'pt_F'), f'bootstrap_{endophenotype_name}.tsv')
        if not os.path.exists(bootstraped_fc_path):
            print(f"You can't do permutation test for {trait} if the bootstrapped {endophenotype_name} file does not exist")
            # Skip to the next iteration
            return
    else:
        bootstraped_fc_path = None

    if resample and permutation_test:
        resample = False
        print('Resample and permutation test can not be done at the same time, resample set to False')

    taskfile_path = os.path.join(result_folder, f'association_{endophenotype_name}_{"_".join(corr_var_df.columns.tolist())}.tasklist')
    os.remove(taskfile_path) if os.path.exists(taskfile_path) else None
    
    output_folder = os.path.join(result_folder, f'association_by_{endophenotype_name}')
    os.mkdir(output_folder) if not os.path.exists(output_folder) else None
    if complete_iteration and (resample or permutation_test):
        keyword = 'bootstrap' if resample else 'permutation'
        nb_complete_iteration = len([f for f in os.listdir(output_folder) if keyword in f])
        range_iteration = range(nb_iteration, 2 * nb_iteration - nb_complete_iteration)
    else:
        range_iteration = range(0, nb_iteration)

    task_list = []
    base_prefix = 'pcocc-rs run bigmood2 -- python3 -c' \
        + '"from residualization.residualization import compute_association_merged_fc; '
    
    for i in tqdm(range_iteration):
        
        if resample:
            summary_file_name = f'bootstrap_{i}_summary.tsv'
        elif permutation_test:
            summary_file_name = f'permutation_{i}_summary.tsv'
        else:
            summary_file_name = 'summary.tsv'
        
        fonction_call = f'compute_association_merged_fc('\
                            + f'merged_fc_path = \'{merged_fc_path}\', '\
                            + f'covars_pheno = \'{input_data_path}\', '\
                            + f'trait = \'{trait}\', '\
                            + f'resample = {resample}, '\
                            + f'permutation_test = {permutation_test}, '\
                            + f'bootstraped_fc_path = \'{bootstraped_fc_path}\', '\
                            + f'do_neuroComBat = {do_neurocombat})'\
                            + f'.to_csv(\'{os.path.join(output_folder, summary_file_name)}\', sep=\'\\t\')'
        task_list.append(base_prefix + fonction_call + '"')
    
    with open(taskfile_path, 'w') as f:
        for task in task_list:
            f.write(task + '\n')
    
    return taskfile_path

###### OLD VERSION ######

def concat_lm_summaries_single_fc(result_folder):
    fc_result_dict = {}
    files = os.listdir(result_folder)
    for i in tqdm(range(len(files))):
        file = files[i]
        fc_result_dict[os.path.basename(file).split('.')[0]] = pd.read_csv(os.path.join(result_folder,file), sep='\t')
    result_all_fc = pd.concat(fc_result_dict, keys=fc_result_dict.keys())
    result_all_fc.index.name = 'FC'

    # Correct pvalues for multiple testing (FDR + Bonferonni Correction)
    result_all_fc['pval_fdr'] = statsmodels.stats.multitest.fdrcorrection(result_all_fc['pval'])[1]
    result_all_fc['pval_bonf'] = result_all_fc['pval']*result_all_fc.shape[0]
    result_all_fc['pval_bonf'] = result_all_fc['pval_bonf'].clip(upper=1)

    # Export as tsv
    result_all_fc.to_csv(result_folder + '_summary_statistics.tsv', sep='\t')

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
        file.write( '#!/bin/bash/ \n\n' )
        file.write( f'# created automatically by `association_fc.py` on the date = {datetime.now().strftime("%d/%m/%Y %H:%M:%S")} \n\n' )
        file.write( f'#MSUB -r {script_name} \n' )
        file.write( f'#MSUB -n {nbTasks}\n' )
        file.write( f'#MSUB -c 128 \n' )
        file.write( '#MSUB -T 5000 \n' )
        file.write( f'#MSUB -o {stdOutJobPath} \n' )
        file.write( f'#MSUB -e {stdErrJobPath} \n' )
        file.write( f'#MSUB -q rome \n' )
        file.write( '#MSUB -A gen13800 \n' )
        file.write( '#MSUB -m work,workflash \n\n' )
        file.write( 'module switch dfldatadir/n4h00001 \n')
        file.write( 'module load glost \n\n')

        file.write( f'cd {code_dir} \n\n')

        for cmd in cmds:
            file.write( cmd + '\n\n')

    return( save_path )

class association_fc_tgcc:

    def __init__(self, ntasks, config_log, nb_iteration, complete_iteration):
        self.ntasks = ntasks
        self.config_log = config_log
        self.nb_iteration = nb_iteration
        self.complete_iteration = complete_iteration

        self.config_setup()
        self.generate_symptom_tgcc_bash_script()
        self.generate_diag_tgcc_bash_script()
    
    def config_setup(self):
        """
        Compute association of each score with each FC and export it as a tsv file    
        """
        print('Import parameters and data')
        # Load config path file
        config_paths = configparser.ConfigParser()
        config_paths.read('config_paths.ini')

        config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], self.config_log)

        # Load config parameters file
        with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
            config_parameters = yaml.safe_load(file)

        # Build dir of results if not exist
        corr_FC_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'associations_FC')
        os.makedirs(corr_FC_dir, exist_ok=True)

        # Get the cohort x fc config
        fc_config = get_fc_config(config_parameters)
        corr_fc_config = get_corr_fc_config(config_parameters)

        # Build dir for the cohort x fc config
        outdir = os.path.join(corr_FC_dir, corr_fc_config)
        os.makedirs(outdir, exist_ok=True)

        print('Get merged FCs path')
        merged_fc_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'FC', fc_config, 'fc_merged.tsv')
        
        # Get cohort_name
        cohort_name = config_parameters['IDs_selection']['cohort_name']
        print('Get covariates')
        # Get paths
        covar_path = os.path.join(config_paths['USER_DATA']['DATA'], 'covariates', cohort_name, 'covars.cov')
        qcovar_path = os.path.join(config_paths['USER_DATA']['DATA'], 'covariates', cohort_name, 'qcovars.cov')
        confounds_path = os.path.join(config_paths['USER_DATA']['DATA'], 'covariates', 'confounds.tsv')
        
        # Import different covariate types and merge dataframes
        covars_df = pd.merge(pd.read_csv(covar_path, sep='\t'), pd.read_csv(qcovar_path, sep='\t'))
        covars_df.rename(columns = {'IID': 'participant_id'}, inplace=True)
        covars_df.drop('FID', axis=1, inplace=True)

        covars_df = pd.merge(covars_df, pd.read_csv(confounds_path, sep='\t'))
        covars_df.set_index('participant_id', inplace=True)

        # Filter columns with covars defined in config_parameters.yml
        covars_df = covars_df[get_used_covars(config_parameters, endophenotype='fc')]

        # clean covars_df names for formula interpretation
        covars_df.columns = clean_names(covars_df.columns)
        
        # Create dir where to save TGCC scripts
        tgcc_corr_fc_path = os.path.join(config_paths['TGCC']['ANALYSIS_NAME'], 'association_fc')
        os.makedirs(tgcc_corr_fc_path, exist_ok=True)
        
        tgcc_corr_fc_config_path = os.path.join(tgcc_corr_fc_path, 'config_logs')
        os.makedirs(tgcc_corr_fc_config_path, exist_ok=True)

        tgcc_outdir = os.path.join(tgcc_corr_fc_config_path, corr_fc_config)
        # Create scripts and log folders
        shutil.rmtree(tgcc_outdir, ignore_errors=True)
        os.makedirs(tgcc_outdir, exist_ok=True)

        scripts_folder = os.path.join(tgcc_outdir, 'scripts')
        logs_folder = os.path.join(tgcc_outdir, 'logs')

        os.makedirs(scripts_folder, exist_ok=True)
        os.makedirs(logs_folder, exist_ok=True)

        self.scripts_folder = scripts_folder
        self.logs_folder = logs_folder
        self.config_parameters = config_parameters
        self.config_paths = config_paths
        self.endophenotype_name = config_parameters['IDs_selection']['endophenotype']
        self.cohort_name = cohort_name
        self.outdir = outdir
        self.merged_fc_path = merged_fc_path
        self.covars_df = covars_df        
        return self

    def get_symptom_config(self):
        symptom_scores = self.config_parameters['Questionnaire_data']['symptom_scores']
        symptom_scores_path = os.path.join(self.config_paths['USER_DATA']['RESULTS'], 'symptom_scores')
        symptom_scores_config = [(var, symptom_scores_path) for var in symptom_scores]
        return symptom_scores_config

    def get_diag_columns(self):
        diag_columns = self.config_parameters['Questionnaire_data']['association_diagnosis_columns']
        return diag_columns
    
    def generate_symptom_tgcc_bash_script(self):
        symptom_config = self.get_symptom_config()
        for file, path in symptom_config:
            file_name = os.path.basename(file).split('.')[0]
            file_content = pd.read_csv(os.path.join(path, file), sep='\t', index_col='participant_id')

            result_folder = os.path.join(self.outdir, 'association_fc_' + file_name)
            os.makedirs(result_folder, exist_ok=True)
            # Prepare tasklists for association fcs-score computation
            taskfile_path = compute_association_fcs_tgcc(self.merged_fc_path, file_content, self.covars_df, self.endophenotype_name, self.config_parameters, 
                                                         result_folder, self.nb_iteration, self.complete_iteration)
            if taskfile_path is None:
                continue
            script_name = f'association_fc_{file_name}'
            cmds = [
                f"ccc_mprun glost_launch {taskfile_path}",
            ]
            script_path = saveSubmissionScriptTGCC(script_name, self.ntasks, cmds, 
                                                   self.scripts_folder, self.logs_folder, code_dir=self.config_paths['USER_DATA']['CODE_ROOT'])
            print(script_path)
    
    def generate_diag_tgcc_bash_script(self):
        diag_path = os.path.join(self.config_paths['USER_DATA']['DATA'], 'questionnaire_data', 'diagnostics.tsv')
        diag_columns = self.get_diag_columns()
        for diag_column in diag_columns:
            file_name = diag_column.replace(' ', '_')
            diag_df = pd.read_csv(diag_path, sep='\t', index_col='participant_id')
            file_content = diag_df[[diag_column]]
            # Rename columns like 'Medical record depressive disorder status' by 'Medical_record_depressive_disorder_status'
            file_content = file_content.rename(columns={col: col.replace(' ', '_') for col in file_content.columns})

            result_folder = os.path.join(self.outdir, 'association_fc_' + file_name)
            os.makedirs(result_folder, exist_ok=True)
            # Prepare tasklists for association fcs-diag computation
            taskfile_path = compute_association_fcs_tgcc(self.merged_fc_path, file_content, self.covars_df, self.endophenotype_name, self.config_parameters, 
                                                         result_folder, self.nb_iteration, self.complete_iteration)
            if taskfile_path is None:
                continue
            script_name = f'association_fc_{file_name}'
            cmds = [
                f"ccc_mprun glost_launch {taskfile_path}"
            ]
            script_path = saveSubmissionScriptTGCC(script_name, self.ntasks, cmds, 
                                                   self.scripts_folder, self.logs_folder, code_dir=self.config_paths['USER_DATA']['CODE_ROOT'])
            print(script_path)

if __name__ == '__main__':
    # Get cli arguments
    parser = argparse.ArgumentParser(description='Process a chunk of images')
    parser.add_argument('--ntasks', type=str, required=True, help='number of tasks in parallel')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')
    parser.add_argument('--exec_type', type=str, required=True, help='where to run the script')
    parser.add_argument('--nb_iteration', type=int, required=True, help='number of bootstrap iteration')
    parser.add_argument('--complete_iteration', type=str, required=True, help='complete bootstrap or permutation test if not completed before')
    args = parser.parse_args()

    if args.complete_iteration == 'True':
        complete_iteration = True
    elif args.complete_iteration == 'False':
        complete_iteration = False
    else: ValueError("The complete_iteration argument is neither 'True' nor 'False', chose one of the two solutions")
    # if args.exec_type == 'local':
    #     main(args.config_log)
    if args.exec_type == 'tgcc':
        association_fc_tgcc(args.ntasks, args.config_log, args.nb_iteration, complete_iteration)
    else:
        raise ValueError("The exec_type argument is neither 'local' nor 'tgcc', chose one of the two solutions")