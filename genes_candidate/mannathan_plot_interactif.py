import pandas as pd
import numpy as np
import os
import configparser
import yaml
import argparse
import plotly.express as px
import plotly.graph_objects as go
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

    # Sample data
    df = imputed_res
    df['non_imputed'] = df['SNP'].isin(non_imputed_res['SNP']).astype(int)
    df = df.sort_values(['CHR', 'BP'])
    
    df['ind'] = range(len(df))
    df_grouped = df.groupby(('CHR'))

    # Create an interactive Manhattan plot using Plotly
    fig = go.Figure()

    colors = ['olive', 'chocolate', 'gold', 'orange', 'silver', 'paleturquoise', 'pink', 'plum'] # set of colors to use
    x_labels = []
    x_labels_pos = []
    for num, (name, group) in enumerate(df_grouped):
        # Add hovertext for position and SNP name
        hovertext = [f'CHR {name}<br>Position: {bp}<br>SNP: {snp}<br>Gene: {gene}' for bp, snp, gene in zip(group['BP'], group['SNP'], group['gene'])]
        fig.add_trace(go.Scatter(
            x=group['ind'],
            y=group['PVAL'],
            mode='markers',
            marker=dict(color=colors[num % len(colors)], size=5),
            name=f'CHR {name}',
            hovertext=hovertext  # Specify hovertext for each point
        ))
        x_labels.append(name)
        x_labels_pos.append((group['ind'].iloc[-1] - (group['ind'].iloc[-1] - group['ind'].iloc[0])/2))

    # Add non-imputed SNPs as stars
    non_imputed_df = df[df['non_imputed'] == 1]
    hovertext = [f'Position: {bp}<br>SNP: {snp}<br>Gene: {gene}' for bp, snp, gene in zip(non_imputed_df['BP'], non_imputed_df['SNP'], non_imputed_df['gene'])]
    fig.add_trace(go.Scatter(
        x=non_imputed_df['ind'],
        y=non_imputed_df['PVAL'],
        mode='markers',
        marker=dict(color='black', symbol='star', size=7),
        name='Non-imputed SNPs',
        hovertext=hovertext  # Specify hovertext for non-imputed SNPs
    ))

    # Significativity thresholds
    fig.add_shape(go.layout.Shape(type='line', x0=0, x1=len(df), y0=lim_imputed, y1=lim_imputed, line=dict(color='red', dash='dash'), name='Significance lim for imputed SNPs'))
    fig.add_shape(go.layout.Shape(type='line', x0=0, x1=len(df), y0=lim_non_imputed, y1=lim_non_imputed, line=dict(color='black', dash='dash'), name='Significance lim for non-imputed SNPs'))

    # Set axis labels and titles
    fig.update_xaxes(tickvals=x_labels_pos, ticktext=x_labels, title_text='Chromosome')
    fig.update_yaxes(type='log', title_text='P-value', autorange='reversed')  # Invert the y-axis
    fig.update_layout(title='Interactive Manhattan plot on candidate genes', showlegend=True)

    # Save the graph as an HTML file
    fig.write_html(os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest_genes_candidates', fc_config, 'Interactive_Manhattan_plot_candidate_genes.html'))