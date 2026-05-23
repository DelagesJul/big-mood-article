import os
import numpy as np
import sys
import yaml
import configparser
import argparse

def make_extraction_command(chr, config_paths, config_genetic_extraction, cohort_name):
    """
    Build a plink command to extract genetic data contained in UKB's .bgen and .sample files for selected subjects

    inputs: - chromosome number
            - configuration paths
            - ref mode for genetic extraction 
            - name of the cohort ('ukb_british', 'ukb_non_british')
    
    output: - bash command as a string

    steps:  - import .bgen and .sample files containing genetic data of all subjects for specified chromosome
            - filter data to keep subjects listed in `data/ids_kept.tsv` only
            - export genetic data in .bed, .bim, .fam files

    Make sure the directory data/plink_extracted exists inside your analysis folder
    you need both plink1.9 and plink2
    """

    bgen = os.path.join(config_paths['UKB']['IMPUTED_ROOT'], 'ukb_imp_chr'+str(chr)+'_v3.bgen')
    ref_mode = config_genetic_extraction['ref_mode']
    sample = os.path.join(config_paths['UKB']['IMPUTED_ROOT'], 'ukb_imp_chr'+str(chr)+'_v3_s487395.sample')
    keep = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv')    

    plink_extracted_dir = os.path.join(config_paths['USER_DATA']['DATA'], 'plink_extracted', cohort_name)
    os.makedirs(plink_extracted_dir, exist_ok=True)
    
    output = os.path.join(plink_extracted_dir, 'chr'+str(chr)+'_imp')

    plink2 = config_paths['SOFTWARES']['PLINK2_ROOT']

    # filtration
    cmd = ' '.join([plink2,
            '--bgen %s'% bgen + ' ' + ref_mode, # .bgen file containing imputed genetic information for all ukb subjects
            '--sample %s' % sample, # .sample file containing informations on subjects (sex, phenotype, [TODO: complete list])
            '--keep %s'% keep, # list of individuals to keep
            '--make-bed', # command to output result as a .bed/.bim/.fam fileset
            '--out %s'% output # path to output
            ])
    
    return cmd


if __name__ == '__main__':

    chr = sys.argv[1]
    parser = argparse.ArgumentParser(description='Process a chunk of images')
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

    cmd = make_extraction_command(chr, config_paths, config_genetic_extraction, cohort_name)
    
    print(cmd)

