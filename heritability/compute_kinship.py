import numpy as np
import os
import yaml
import configparser
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_cohort_name

"""
Build gcta command string for kinship matrix computation, according to config parameters.

Command decription :

inputs: - autosomes_filtrated
output: - kinship matrix as a `.grm.gz` file, `.id` and `.log` files, all inside `results/kinship_matrix`

steps:  - 

"""

if __name__ == '__main__' :    

    # Select the config log id to load to conduct the analysis and thread number
    parser = argparse.ArgumentParser(description='Config log to load and nb_thread')
    parser.add_argument('--thread-num', type=str, required=False, help='number of threads to greml process')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')

    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)
        config_heritability = config_parameters['Heritability']

    # Get cohort_name
    cohort_name = get_cohort_name(config_parameters)

    # output files
    gen_path = os.path.join(config_paths['USER_DATA']['DATA'], 'autosomes_qc', cohort_name, 'autosomes_rsfmri_ld')
    out = os.path.join(config_paths['USER_DATA']['RESULTS'], 'kinship_matrix', cohort_name, 'kinship_matrix')

    kinship_matrix_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'kinship_matrix')
    os.makedirs(kinship_matrix_dir, exist_ok=True)

    outdir = os.path.join(kinship_matrix_dir, cohort_name)
    os.makedirs(outdir, exist_ok=True)

    # Get input file name
    ## parameters for qc
    parameters = config_heritability.keys()

    qc_parameters = ''
    ## genotyping rate
    if 'geno' in parameters :
        geno = config_heritability['geno']
        qc_parameters = qc_parameters + '_g%1.2f' % geno

    ## minor allele frequency
    if 'maf' in parameters :
        maf = config_heritability['maf']
        qc_parameters = qc_parameters + '_m%1.2f' % maf
    
    ## Hardy-Weinberg_equilibrium
    if 'hwe' in parameters :
        hwe = config_heritability['hwe']
        qc_parameters = qc_parameters + '_hwe%d' % int(-np.log10(hwe))

    ## variance inflation factor
    if ('vif' in parameters) and ('win_size' in parameters) and ('win_skip' in parameters) :
        vif = config_heritability['vif']
        wsi = config_heritability['win_size']
        wsk = config_heritability['win_skip']
        qc_parameters = qc_parameters + '_wsi%d_wsk%d_vif%1.0f' % (wsi, wsk, vif)

    input_file_prefix = gen_path + qc_parameters
    output_file_prefix = out + qc_parameters

    # Kinship matrix computation
    cmd = ' '.join([config_paths['SOFTWARES']['GCTA1.94.1_ROOT'], # path to open gcta
                    '--bfile %s' % input_file_prefix,
                    '--autosome',
                    '--make-grm-gz',
                    '--out %s' % output_file_prefix ])
    if args.thread_num :
        cmd = ' '.join([cmd, '--thread-num %s' % args.thread_num])

    print(cmd)
