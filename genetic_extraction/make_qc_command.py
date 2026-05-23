import os
import numpy as np
import sys
import yaml
import configparser
import argparse

def make_qc_command(chr, config_paths, config_genetic_extraction, cohort_name):
    """
    Build a plink command to perform genetic qc using configuration paths

    inputs: - chromosome number
            - configuration paths
            - configuration parameters for genetic extraction
    output: - bash command

    steps:  - compute qc

    Make sure the directory data/plink_extracted exists inside your analysis folder
    you need both plink1.9 and plink2
    """
    plink_extracted_dir = os.path.join(config_paths['USER_DATA']['DATA'], 'plink_extracted', cohort_name)
    os.makedirs(plink_extracted_dir, exist_ok=True)
    
    filter_output = os.path.join(plink_extracted_dir, 'chr'+str(chr)+'_imp')
    plink1 = config_paths['SOFTWARES']['PLINK1.9_ROOT']

    # create file name
    plink_name = 'uted_rsfmri'
    out = filter_output + plink_name

    # parameters for qc
    parameters = config_genetic_extraction.keys()

    if len(parameters)!=0 :

        cmd = ' '.join([plink1, '--bfile %s' % filter_output])

        # genotyping rate
        if 'geno' in parameters :
            geno = config_genetic_extraction['geno']
            out = out + '_g%1.2f' % geno
            cmd = ' '.join([cmd, '--geno %f' % geno])
        
        # minor allele frequency
        if 'maf' in parameters :
            maf = config_genetic_extraction['maf']
            out = out + '_m%1.2f' % maf
            cmd = ' '.join([cmd, '--maf %f' % maf])
        
        # Hardy-Weinberg_equilibrium
        if 'hwe' in parameters :
            hwe = config_genetic_extraction['hwe']
            out = out + '_hwe%d' % int(-np.log10(hwe))
            cmd = ' '.join([cmd, '--hwe %f' % hwe])
    
        # command plink for QC 
        cmd = ' '.join([cmd, '--make-bed', '--out %s' % out])

        return cmd


if __name__ == '__main__':

    chr = sys.argv[1]

    # Get config log
    parser = argparse.ArgumentParser(description='Config log id')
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
    
    cmd = make_qc_command(chr, config_paths, config_genetic_extraction)

    print(cmd)
