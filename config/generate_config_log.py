import os
import yaml
import configparser
import argparse
import shutil
from uuid import uuid4
import sys
sys.path.append('.')

from config.config_utils import get_cohort_name, get_corr_fc_config

"""
Generate a config log directory by copying a config_parameters.
It also generate the list of tasks to execute with the given analysis name.
Finally it generate TGCC scripts to msub with the given analysis name.

Outputs:
- logs 'task.txt' file , inside `logs/config_name` folder and '.sh' scripts for each TGCC script to msub

@author Julien Delages
"""

def generate_config_tasks(config_parameters, config_name, config_output, endophenotype_name = 'fc'):
    # Write in config_name/tasks.txt all the command, with their given config_name, to be run during the imaging-genetics pipeline
    with open(os.path.join(config_output, 'tasks.txt'), 'w') as file:
        file.write('IDS SELECTION\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 IDs_selection/compute_id_to_keep.py --config_log {config_name} --endophenotype \n')
        file.write('Removing IDs (optional)\n')
        file.write('pcocc-rs run bigmood1 -- python3 IDs_selection/remove_ids.py --to-remove' + \
                   f' 2609627 4356348 4609156 2111184 6020264 3069444 3709771 --config_log {config_name}\n')
        file.write('\n-------------------------------\n')
        file.write('\nGENETIC EXTRACTION\n\n')
        file.write('python -m "genetic_extraction.build_and_run_bgen_extraction_scripts" --thread-num 64' + \
                   f' --container-name bigmood1 --time-limit 10000 --config_log {config_name}\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 genetic_extraction/make_extraction_command_qc.py  --config_log {config_name}\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 genetic_extraction/make_qc_command_qc.py  --config_log {config_name}\n')
        file.write('\n-------------------------------\n')
        file.write('\nfMRI\n\n')
        file.write('ROIs PREPROCESSING (to run locally)\n\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 fMRI/preprocess_rois/split_rois.py --atlas_name \n')
        file.write(f'pcocc-rs run bigmood1 -- python3 fMRI/preprocess_rois/resample_rois.py --atlas_name --config_log {config_name}\n')
        file.write('\nROI EXTRACTION\n\n')
        file.write('To be run from $HOME : ')
        file.write(f'ccc_msub BigMood/roi_extraction/config_logs/{config_name}/roi_extraction.sh\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 fMRI/rs_roi_extraction_qc.py  --config_log {config_name}\n')
        file.write('If extraction are missing : ')
        file.write(f'ccc_msub BigMood/roi_extraction/config_logs/{config_name}/id_list_roi_extraction.sh\n')
        file.write('\nFC COMPUTATION\n\n')
        file.write('To be run from $HOME : ')
        file.write(f'ccc_msub BigMood/fc_computation/config_logs/{config_name}/fc_computation.sh\n')
        file.write('To be run from $HOME : ')
        file.write(f'ccc_msub BigMood/fc_computation/config_logs/{config_name}/fc_computation_qc.sh\n')
        file.write('To be run from $HOME : ')
        file.write(f'ccc_msub BigMood/fc_computation/config_logs/{config_name}/merge_fc.sh\n')
        file.write('\n-------------------------------\n')
        file.write('\nCOVARIATES\n\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 covariates/covars.py  --config_log {config_name}\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 covariates/covars_qc.py  --config_log {config_name}\n')
        file.write('\n-------------------------------\n')
        file.write('\nQUESTIONNAIRE_DATA\n\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 questionnaire_data/extract_and_preprocess_data.py  --config_log {config_name}\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 questionnaire_data/get_diagnostics.py  --config_log {config_name}\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 questionnaire_data/irt_score_computation.py  --config_log {config_name}\n')
        file.write(f'pcocc-rs run bigmood2 -- python3 questionnaire_data/mca/fit_mca.py  --config_log {config_name}\n')
        
        if endophenotype_name == 'fc':
            file.write('pcocc-rs run bigmood2 -- python3 questionnaire_data/association_fc.py' + \
                       f' --ntasks 128 --config_log {config_name} --exec_type tgcc --complete_iteration False --nb_iteration\n')
            file.write('To be run from $HOME : ')
            file.write(f'ccc_msub BigMood/association_fc/config_logs/{get_corr_fc_config(config_parameters)}/scripts/\n')
        if endophenotype_name == 'morpho':
            file.write('pcocc-rs run bigmood2 -- python3 questionnaire_data/association_morpho.py' + \
                       f' --ntasks 128 --config_log {config_name} --exec_type tgcc --complete_iteration False --nb_iteration\n')
            file.write('To be run from $HOME : ')
            file.write(f'ccc_msub BigMood/association_morpho/config_logs/\n')

        file.write(f'pcocc-rs run bigmood1 -- python3 questionnaire_data/vizualisation/build_corr_FC_matrix.py  --discovery_log {config_name} --validation_log \n')
        file.write(f'pcocc-rs run bigmood1 -- python3 questionnaire_data/filter_associated_endophenotype.py  --config_log {config_name}\n')
        file.write('\n-------------------------------\n')
        file.write('\nHERITABILITY\n\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 heritability/autosomes_select.py  --config_log {config_name}\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 heritability/autosomes_select_qc.py  --config_log {config_name}\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 heritability/qc_filtration_autosomes.py  --config_log {config_name}\n')
        file.write('To be run from $HOME : ')
        file.write(f'ccc_msub BigMood/compute_kinship/config_logs/{config_name}/compute_kinship.sh\n')
        file.write(f'python -m heritability.compute_kinship_qc --config_log {config_name}\n')
        file.write('python -m heritability.generate_heritability_script' + \
                   f' --thread-num 32 --container-name bigmood1 --time-limit --config_log {config_name}  --association\n')
        file.write('To be run from $HOME : ')
        file.write(f'ccc_msub BigMood/heritability/config_logs/{config_name}/heritability.sh\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 heritability/heritability_qc.py  --config_log {config_name}\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 heritability/heritability_filtration.py  --config_log {config_name} --association\n')
        file.write('\n-------------------------------\n')
        file.write('\nRESIDUALIZATION\n\n')
        file.write(f'pcocc-rs run bigmood2 -- python3 residualization/residualization.py  --config_log {config_name} --association\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 residualization/residualization_qc.py  --config_log {config_name} --association\n')
        file.write('\n-------------------------------\n')
        file.write('\GWAS\n\n')
        file.write(f'python -m gwas.build_and_run_gwas_scripts --config_log {config_name} --nbCores\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 gwas/concat_chr_gwas_results.py  --config_log {config_name}\n')
        file.write('\n-------------------------------\n')
        file.write('\nmvGWAS\n\n')
        file.write(f'python -m mvGWAS.build_and_run_mostest_scripts --config_log {config_name} --association\n')
        file.write('To be run from $HOME : /!\ you need to specify in the bash file the --process_multi --ext_univ --association \n')
        file.write(f'ccc_msub BigMood/mvGWAS/config_logs/{config_name}/mostest_to_py.sh\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 mvGWAS/concat_chr_mostest_results.py  --config_log {config_name} --process_multi --ext_univ --association')
        file.write('\n-------------------------------\n')
        file.write('\nAnalyse FUMA results\n\n')
        file.write(f'pcocc-rs run bigmood1 -- python3 genes_candidate/export_IndSigSNP.py  --config_log {config_name} --fuma_name\n')
        file.write(f'pcocc-rs run bigmood2 -- python3 genes_candidate/snp_endo_visualization.py --config_log {config_name}  --fuma_name --associated --normalize')

def insert_bash_script_line(config_name, bash_dir, script_name, insert_lines):
    """
    Write in the template tgcc bash scripts a given 'insert_lines'

    Inputs:
    - config_name : str, config_name - Analysis_name in config_parameters.yml
    - bash_dir : str, path where to find the script_name
    - script_name : str, name of the script to copy
    - insert_lines : list of tuples, [(row_nb_a, insert_line_a), (row_nb_b, insert_line_b)]

    Outputs:
    - Make a copy of the given script_name (tgcc bahs script template)
    - Insert a line at a given position
    """
     
    bash_path = os.path.join(bash_dir, script_name)
    with open(bash_path, 'r') as original_file:
        lines = original_file.readlines()

    for row_nb, insert_line in insert_lines:
        lines.insert(row_nb, insert_line)

    config_log_dir = os.path.join(bash_dir, 'config_logs')
    os.makedirs(config_log_dir, exist_ok=True)

    outdir = os.path.join(config_log_dir, config_name)
    os.makedirs(outdir, exist_ok=True)

    with open(os.path.join(outdir, script_name), 'w') as modified_file:
        modified_file.writelines(lines)


if __name__ == '__main__':
    
    # Load config paths file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    # Load config parameters files to dupplicate
    with open('config_parameters.yml', 'r') as file:
        config_parameters = yaml.safe_load(file)

    # Give the analysis_name as the config_name
    config_name = config_parameters['Analysis_name']
    config_output = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], config_name)
    
    # Check if the directory exists, create it if not
    if not os.path.exists(config_output):
        os.makedirs(config_output)
    else:
        raise FileExistsError(f"Config '{config_output}' already exists.")

    # Copy-paste the config_parameters file 
    shutil.copy('config_parameters.yml', os.path.join(config_output, 'config_parameters.yml'))

    # TGCC scripts location
    tgcc_scripts_dir = config_paths['TGCC']['ANALYSIS_NAME']

    endophenotype_name = config_parameters['IDs_selection']['endophenotype']
    if endophenotype_name == 'fc':
        # Generate a tasks.txt file with all the command to run with the given config_name
        generate_config_tasks(config_parameters, config_name, config_output, endophenotype_name = endophenotype_name)

    else:
        generate_config_tasks(config_parameters, config_name, config_output, endophenotype_name = '')
        

    print(f'Successfully generated config log {config_name} and its corresponding tasks.txt file')

    # Generate the bash scripts to msub on the TGCC with the given config_name
    generate_tgcc_scripts(config_name, tgcc_scripts_dir, config_parameters)
    print(f'Successfully generated a copy of TGCC scripts for config_log {config_name}')
