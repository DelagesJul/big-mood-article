import numpy as np
import os
import configparser
import yaml
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_cohort_name

# test for the selected autosomes to have the right ids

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
        config_heritability = config_parameters['Heritability']

    # Get cohort_name
    cohort_name = get_cohort_name(config_parameters)

    path_ids = os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name,'ids_kept.tsv')
    ids = np.loadtxt(path_ids, dtype=int)[:, 1]

    # parameters for qc
    parameters = config_heritability.keys()

    out_name = 'kinship_matrix' # name of file

    # genotyping rate
    if 'geno' in parameters :
        geno = config_heritability['geno']
        out_name = out_name + '_g%1.2f' % geno

    # minor allele frequency
    if 'maf' in parameters :
        maf = config_heritability['maf']
        out_name = out_name + '_m%1.2f' % maf
    
    # Hardy-Weinberg_equilibrium
    if 'hwe' in parameters :
        hwe = config_heritability['hwe']
        out_name = out_name + '_hwe%d' % int(-np.log10(hwe))

    # variance inflation factor
    if ('vif' in parameters) and ('win_size' in parameters) and ('win_skip' in parameters) :
        vif = config_heritability['vif']
        wsi = config_heritability['win_size']
        wsk = config_heritability['win_skip']
        out_name = out_name + '_wsi%d_wsk%d_vif%1.0f' % (wsi, wsk, vif)
                
    kinship_ids_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'kinship_matrix', cohort_name, out_name + '.grm.id')
    kinship_matrix_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'kinship_matrix', cohort_name, out_name + '.grm.gz')

    assert os.path.exists(kinship_ids_path), f"kinship ids file {kinship_ids_path} doesn't exist"
    assert os.path.exists(kinship_matrix_path), f"kinship matrix file {kinship_matrix_path} doesn't exist"

    kinship_ids = np.loadtxt(kinship_ids_path, dtype=int)[:, 1]

    # test that the iids are the right ones
    assert all(np.sort(kinship_ids) == np.sort(ids)), "kinship matrix doesn't have the right ids"
