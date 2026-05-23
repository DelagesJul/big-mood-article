import os
import yaml
import configparser
import pandas as pd
import numpy as np
import argparse
import sys
sys.path.append('.')

if __name__ == '__main__':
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
        config_gwas = config_parameters['GWAS']

    pheno_path = os.path.join(config_paths['USER_DATA']['RESULTS'], *config_gwas['pheno_path'])
    pheno_df = pd.read_csv(pheno_path, sep='\t')
    pheno_name = pheno_df.columns[-1]

    pheno_file = config_gwas['pheno_path'][-1].split('.')[0]
    pheno_list = config_gwas['pheno_path'][:-1] + [pheno_file]
    gwas_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'gwas', *pheno_list)
    
    sumstats_all_chr = []
    for chromosome in config_gwas['chromosomes']:
        print('process chromosome : ', chromosome)
        # ---- Load GWAS sumstats
        gwas_output_path = os.path.join(
            gwas_dir, f'chromosome_{chromosome}', f'gwas_chr_{chromosome}.{pheno_name}.glm.linear'
        )
        gwas_output = pd.read_csv(gwas_output_path, sep='\t')
        gwas_output.rename(columns={'#CHROM':'CHROM'}, inplace=True)
        
        # ---- Load allele frequencies
        afreq_path = os.path.join(
            gwas_dir, f'chromosome_{chromosome}', f'gwas_chr_{chromosome}.afreq'
        )
        afreq = pd.read_csv(afreq_path, sep='\t')
        afreq = afreq.rename(columns={'#CHROM': 'CHROM','REF':'REF_AFREQ','ALT':'ALT_AFREQ'})

        # ---- Merge GWAS + afreq on SNP ID
        merged = gwas_output.merge(afreq[['ID','REF_AFREQ','ALT_AFREQ','ALT_FREQS']], on='ID', how='inner')

        # ---- Build GSMR-compatible columns
        # SNP ID
        merged['SNP'] = merged['ID']
        # A1 is the tested allele in PLINK2 glm
        merged['A1'] = merged['A1']
        # A2 is whichever is not A1
        merged['A2'] = np.where(merged['A1'] == merged['REF_AFREQ'],
                        merged['ALT_AFREQ'],
                        merged['REF_AFREQ'])
        # Align frequency to A1
        merged['freq'] = np.where(merged['A1'] == merged['ALT_AFREQ'],
                          merged['ALT_FREQS'],
                          1 - merged['ALT_FREQS'])
        # Effect size etc.
        merged['b'] = merged['BETA']
        merged['se'] = merged['SE']
        merged['p'] = merged['P']
        merged['N'] = merged['OBS_CT']

        gsmr_cols = ['SNP','A1','A2','freq','b','se','p','N']
        sumstats_all_chr.append(merged[gsmr_cols])
    
    # ---- Concatenate across chromosomes
    sumstats_all_chr_df = pd.concat(sumstats_all_chr, axis=0)

    # ---- Save to gzipped file
    out_path = os.path.join(gwas_dir, f'gwas_all_chr.{pheno_name}.gsmr.sumstats.gz')
    sumstats_all_chr_df = sumstats_all_chr_df.drop_duplicates(subset="SNP")
    sumstats_all_chr_df.to_csv(out_path, index=False, compression='gzip', sep='\t')

    print(f"Final GSMR-ready sumstats saved to {out_path}")