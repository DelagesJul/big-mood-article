import numpy as np
import os
import subprocess
import yaml
import configparser
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_cohort_name

"""
inputs: - autosomes_selected
output: - autosomes preprocessed and filtrated (LD)
        - autosomes QC after filtration

steps:  - preprocess (QC) the autosomes_selected and filtrate them on LD
        - QC the snp not in ld
"""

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
    # output files
    gen_path = os.path.join(config_paths['USER_DATA']['DATA'], 'autosomes_selected', cohort_name, 'autosomes_rsfmri')

    autosomes_qc_dir = os.path.join(config_paths['USER_DATA']['DATA'], 'autosomes_qc')
    out_dir = os.path.join(autosomes_qc_dir, cohort_name)
    os.makedirs(out_dir, exist_ok=True)

    out_ld = os.path.join(out_dir,'autosomes_rsfmri_ld')    
    out_filtration = out_ld # output after filtration
    
    # parameters for qc
    parameters = config_heritability.keys()

    cmd = ' '.join([config_paths['SOFTWARES']['PLINK1.9_ROOT'], '--bfile %s' % gen_path])

    # genotyping rate
    if 'geno' in parameters :
        geno = config_heritability['geno']
        out_filtration = out_filtration + '_g%1.2f' % geno
        cmd = ' '.join([cmd, '--geno %f' % geno])

    # minor allele frequency
    if 'maf' in parameters :
        maf = config_heritability['maf']
        out_filtration = out_filtration + '_m%1.2f' % maf
        cmd = ' '.join([cmd, '--maf %f' % maf])
    
    # Hardy-Weinberg_equilibrium
    if 'hwe' in parameters :
        hwe = config_heritability['hwe']
        out_filtration = out_filtration + '_hwe%d' % int(-np.log10(hwe))
        cmd = ' '.join([cmd, '--hwe %f' % hwe])

    # variance inflation factor
    cmd_filter = cmd
    if ('vif' in parameters) and ('win_size' in parameters) and ('win_skip' in parameters) :
        vif = config_heritability['vif']
        wsi = config_heritability['win_size']
        wsk = config_heritability['win_skip']
        out_filtration = out_filtration + '_wsi%d_wsk%d_vif%1.0f' % (wsi, wsk, vif)

        cmd_filter = ' '.join([cmd_filter, '--indep %d %d %f' % (wsi, wsk, vif), '--out %s' % out_ld])

    # filtration SNPs in LD
    print('command plink : {}'.format(cmd_filter))
    p = subprocess.check_call(cmd_filter, shell=True) # execute command on shell terminal

    # QC on filtrated SNPs
    cmd_qc = ' '.join([cmd, '--extract %s.prune.in' % out_ld, '--make-bed', '--out %s' % out_filtration])

    print('command plink : {}'.format(cmd_qc))
    p = subprocess.check_call(cmd_qc, shell=True)
  