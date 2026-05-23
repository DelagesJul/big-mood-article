import pandas as pd
import numpy as np
import os
import matplotlib.pyplot as plt
import configparser
import yaml
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_fc_config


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
        config_mvGWAS = yaml.safe_load(file)['mvGWAS']

    # Get FC config
    fc_config = get_fc_config(config_parameters)

    mostest_res_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest_genes_candidates', fc_config)
    imputed_res = pd.read_csv(os.path.join(mostest_res_dir, 'all_gene_candidate_snps.tsv'), sep='\t').sort_values(['CHR', 'BP'])
    non_imputed_res = pd.read_csv(os.path.join(mostest_res_dir, 'all_non_imputed_gene_candidate_snps.tsv'), sep='\t').sort_values(['CHR', 'BP'])

    # parameters
    lim_imputed = config_mvGWAS['genes_candidats_lim'] / len(imputed_res)
    lim_non_imputed = config_mvGWAS['genes_candidats_lim'] / len(non_imputed_res)

    # sample data
    df = imputed_res
    df['non_imputed'] = df['SNP'].isin(non_imputed_res['SNP']).astype(int)
    df = df.sort_values(['CHR', 'BP'])

    df['ind'] = range(len(df))
    df_grouped = df.groupby(('CHR'))

    # manhattan plot
    fig = plt.figure(figsize=(14, 8)) # Set the figure size
    ax = fig.add_subplot(111)
    colors = ['olive', 'chocolate', 'gold', 'orange', 'silver', 'paleturquoise', 'pink', 'plum'] # set of colors to use
    x_labels = []
    x_labels_pos = []
    for num, (name, group) in enumerate(df_grouped):
        group.plot(kind='scatter', x='ind', y='PVAL', color=colors[num % len(colors)], ax=ax, s=2)
        x_labels.append(name)
        x_labels_pos.append((group['ind'].iloc[-1] - (group['ind'].iloc[-1] - group['ind'].iloc[0])/2))
    ax.set_xticks(x_labels_pos)
    ax.set_xticklabels(x_labels)

    df[df['non_imputed']==1].plot(kind='scatter', x='ind', y='PVAL', color='black', ax=ax, marker='*', label='non imputed SNPs', s=5)

    # Significativity threshold
    plt.axhline(y=lim_imputed, color='red', linestyle='--', label='significance lim for imputed SNPs')
    plt.axhline(y=lim_non_imputed, color='black', linestyle='--', label='significance lim for non imputed SNPs')

    # invert axis
    plt.gca().invert_yaxis() 

    # Legend & title
    plt.legend(loc='best')
    plt.title('Manhattan plot on candidate genes', fontsize = 20)

    # set x limits
    ax.set_xlim([-500, len(df) + 500])
    ax.set_yscale('log')

    # x axis label
    ax.set_xlabel('Chromosomes')
    ax.set_ylabel('P-value')

    # save and show the graph
    plt.savefig(os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest_genes_candidates', fc_config, 'Manhattan_plot_candidate_genes.png'))
    plt.show()
    
