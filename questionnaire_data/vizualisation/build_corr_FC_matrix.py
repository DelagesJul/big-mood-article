import pandas as pd
import os
import json
import seaborn as sns
import numpy as np
import matplotlib.pyplot as plt
from collections import Counter
import itertools
import math
import re
import yaml
import configparser
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_corr_fc_config

def get_permutations(roi_folder):
    rois = [roi.split('.')[0] for roi in os.listdir(roi_folder)]
    permutations = list(itertools.permutations(rois, 2))

    return {'_'.join(permutation): list(permutation) for permutation in permutations}

def preprocess_sum_stats(association_by_fc_sum_stats, FC_dict, network_type, mapping_network_label, ji_mapping_network_label = None):
    sum_stats = association_by_fc_sum_stats.copy()
    sum_stats.rename(columns = {'Unnamed: 0.1':'FC'}, inplace = True)
    
    sum_stats[[f'ROI_a_{network_type}', f'ROI_b_{network_type}']] = sum_stats['FC'].apply(lambda x: pd.Series(FC_dict[x]))
    #TODO clever/cleaner way to do it ?
    if network_type != 12:
        if network_type == 7:
            sum_stats[f'Network_a_{network_type}'] = sum_stats[f'ROI_a_{network_type}'].str.split('_', expand=True)[1]
            sum_stats[f'Network_b_{network_type}'] = sum_stats[f'ROI_b_{network_type}'].str.split('_', expand=True)[1]
            sum_stats[f'Network_a_{network_type}'] = sum_stats[f'Network_a_{network_type}'].replace(
                {'Cont': 'Frontoparietal', 'DorsAttn': 'Dorsal Attention', 'SalVentAttn': 'Ventral Attention', 'SomMot': 'Somatomotor', 'Vis': 'Visual', np.nan : 'Subcortical'})
            sum_stats[f'Network_b_{network_type}'] = sum_stats[f'Network_b_{network_type}'].replace(
                {'Cont': 'Frontoparietal', 'DorsAttn': 'Dorsal Attention', 'SalVentAttn': 'Ventral Attention', 'SomMot': 'Somatomotor', 'Vis': 'Visual', np.nan : 'Subcortical'})
        elif network_type == 17:
            sum_stats[f'ROI_a_{network_type}'] = sum_stats[f'ROI_a_{network_type}'].map(mapping_network_label)
            sum_stats[f'ROI_b_{network_type}'] = sum_stats[f'ROI_b_{network_type}'].map(mapping_network_label)
            sum_stats[f'Network_a_{network_type}'] = sum_stats[f'ROI_a_{network_type}'].str.split('_', expand=True)[1]
            sum_stats[f'Network_b_{network_type}'] = sum_stats[f'ROI_b_{network_type}'].str.split('_', expand=True)[1]
            sum_stats[f'Network_a_{network_type}'] = sum_stats[f'Network_a_{network_type}'].replace(
                {
                    'ContA': 'Control A', 'ContB': 'Control B','ContC': 'Control C',
                    'DefaultA': 'Default A', 'DefaultB': 'Default B','DefaultC': 'Default C',
                    'LimbicA': 'Limbic A', 'LimbicB': 'Limbic B',
                    'SalVentAttnA': 'Ventral Attention B', 'SalVentAttnB': 'Ventral Attention B',
                    'DorsAttnA': 'Dorsal Attention A', 'DorsAttnB': 'Dorsal Attention B',
                    'SomMotA': 'Somatomotor A', 'SomMotB': 'Somatomotor B',
                    'VisCent': 'Visual A', 'VisPeri': 'Visual B', 'TempPar' : 'Temporal Parietal', np.nan : 'Subcortical'
                })
            sum_stats[f'Network_b_{network_type}'] = sum_stats[f'Network_b_{network_type}'].replace(
                {
                    'ContA': 'Control A', 'ContB': 'Control B','ContC': 'Control C',
                    'DefaultA': 'Default A', 'DefaultB': 'Default B','DefaultC': 'Default C',
                    'LimbicA': 'Limbic A', 'LimbicB': 'Limbic B',
                    'SalVentAttnA': 'Ventral Attention B', 'SalVentAttnB': 'Ventral Attention B',
                    'DorsAttnA': 'Dorsal Attention A', 'DorsAttnB': 'Dorsal Attention B',
                    'SomMotA': 'Somatomotor A', 'SomMotB': 'Somatomotor B',
                    'VisCent': 'Visual A', 'VisPeri': 'Visual B', 'TempPar' : 'Temporal Parietal', np.nan : 'Subcortical'
                })
    else:
        sum_stats[f'Network_a_{network_type}'] = sum_stats[f'ROI_a_{network_type}'].map(mapping_network_label).map(ji_mapping_network_label)
        sum_stats[f'Network_b_{network_type}'] = sum_stats[f'ROI_b_{network_type}'].map(mapping_network_label).map(ji_mapping_network_label)  
    return sum_stats.copy()

def get_mapping(network_type, mapping_path):
    mapping_network_label = None
    ji_mapping_network_label = None
    if network_type != 7:
        with open(os.path.join(mapping_path, 'mapping_yeo_network_label.json')) as f:
            mapping_network_label = json.load(f)
        if network_type == 12:
            ji2019_mapping = pd.read_excel(os.path.join(mapping_path, 'zhao2023_t2_schaefer.xlsx'), skiprows=[0])
            ji2019_mapping['FULL Name'] = ji2019_mapping['FULL Name'].apply(lambda x: x[:1] + 'H' + x[1:] if x[:1] == 'L' else x)
            ji_mapping_network_label = pd.Series(
                ji2019_mapping['Network'].values,
                index=ji2019_mapping['FULL Name']
            ).to_dict()

    return mapping_network_label, ji_mapping_network_label

def validated_FCs(processed_sum_stats, processed_sum_stats_val):
    cor_FCs = processed_sum_stats.loc[processed_sum_stats['pval_fdr'] < 0.05, 'FC'].tolist()
    cor_FCs_val = processed_sum_stats_val.loc[processed_sum_stats_val['pval'] < 0.05, 'FC'].tolist()
    cor_FCs_validated = [cor_FC for cor_FC in cor_FCs if cor_FC in cor_FCs_val]
    return cor_FCs_validated

def create_heatmap_df(processed_sum_stats, cor_FCs_validated, network_type):
    temp_sumstat_df = processed_sum_stats.copy()
    temp_sumstat_df[[f'ROI_b_{network_type}',f'ROI_a_{network_type}'
                    ,f'Network_b_{network_type}',f'Network_a_{network_type}']] = temp_sumstat_df[[f'ROI_a_{network_type}',f'ROI_b_{network_type}', 
                                                                                            f'Network_a_{network_type}',f'Network_b_{network_type}']]

    processed_sum_stats_dupplicated = pd.concat([processed_sum_stats, temp_sumstat_df], ignore_index=True)
    processed_sum_stats_dupplicated.loc[~processed_sum_stats_dupplicated['FC'].isin(cor_FCs_validated), 'coeff'] = np.nan

    heatmap_df = pd.pivot(processed_sum_stats_dupplicated, values='coeff', index=[f'Network_a_{network_type}', f'ROI_a_{network_type}'], 
                        columns=[f'Network_b_{network_type}', f'ROI_b_{network_type}'])
    return heatmap_df

def sort_heatmap(heatmap_df, network_type):
    if network_type == 12:
        network_order = ['Visual1','Visual2','Somatomotor','Cingulo.Opercular', 'Dorsal.Attention','Language',
                        'Frontoparietal','Auditory','Default','Posterior.Multimodal','Ventral.Multimodal','Orbito.Affective', 'Subcortical']
    elif network_type == 7:
        network_order = ['Visual', 'Somatomotor', 'Ventral Attention', 'Dorsal Attention', 'Frontoparietal', 'Default', 'Limbic', 'Subcortical']

    #TODO elif network_type == 17

    heatmap_df_sorted = heatmap_df.reindex(sorted(heatmap_df.columns, key=lambda x: (network_order.index(x[0]), x), reverse=True), axis=0)
    heatmap_df_sorted = heatmap_df_sorted.reindex(sorted(heatmap_df_sorted.columns, key=lambda x: (network_order.index(x[0]), x)), axis=1)
    return heatmap_df_sorted, network_order

def ticks_and_lines_positions(ticks_labels):
    counter_labels = list(Counter(ticks_labels).values())
    ticks_positions = [np.sum(counter_labels[:i]) + math.ceil(label / 2) for i, label in enumerate(counter_labels)]
    line_positions = [np.sum(counter_labels[:i]) + label for i, label in enumerate(counter_labels)]
    return ticks_positions, line_positions

def space_ticks(ticks_positions, reverse = False):
    if reverse:
        for i, _ in enumerate(reversed(ticks_positions[1:])):
            absolute_difference = abs(ticks_positions[-i-1] - ticks_positions[-i-2])
            if absolute_difference < 6:
                ticks_positions[-i-2] -= 7 - absolute_difference
    else:
        for i, _ in enumerate(ticks_positions[:-1]):
            absolute_difference = abs(ticks_positions[i] - ticks_positions[i+1])
            if absolute_difference < 6:
                ticks_positions[i+1] += 7 - absolute_difference
    return ticks_positions

def save_heatmap_plot(heatmap_df, corr_variable, network_order, heatmap_plot_path):
    # Use the selected level for x-axis ticks labels
    x_ticks_labels = heatmap_df.columns.get_level_values(0)
    x_ticks_positions, x_line_position = ticks_and_lines_positions(x_ticks_labels)

    # Use the selected level for y-axis ticks labels
    y_ticks_labels = heatmap_df.index.get_level_values(0)
    y_ticks_positions, y_line_position = ticks_and_lines_positions(y_ticks_labels)

    # Prevent overlapping ticks
    x_ticks_positions = space_ticks(x_ticks_positions, reverse = True)
    y_ticks_positions = space_ticks(y_ticks_positions)
    # Create a heatmap using seaborn
    plt.figure(figsize=(12, 12))

    ax = sns.heatmap(heatmap_df, annot=False, cmap=plt.cm.get_cmap('jet'), square=True, vmin=-0.06, vmax=0.06,
                    cbar_kws={'label': '$ \\beta $ (effect size)', 'shrink': 0.5})

    plt.title(f'{corr_variable}', fontweight='bold')

    plt.xticks(x_ticks_positions, network_order, rotation=30, ha='right', fontsize=10)# Show the plot
    network_order_y = list(reversed(network_order))
    plt.yticks(y_ticks_positions, network_order_y, rotation=30, ha='right', fontsize=10)# Show the plot
    for line in x_line_position[:len(x_line_position)]:
        plt.axvline(x = line, color = 'black', linewidth=2)
    for line in y_line_position[:len(y_line_position)]:
        plt.axhline(y = line, color = 'black', linewidth=2)
    ax.xaxis.set_ticks_position('none')
    ax.yaxis.set_ticks_position('none')
    ax.set(xlabel=None, ylabel=None)
    plt.savefig(heatmap_plot_path + '.png')

def main():
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config logs to load')
    parser.add_argument('--discovery_log', type=str, required=True, help='config log id to run')
    parser.add_argument('--validation_log', type=str, required=True, help='config log id to run')

    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.discovery_log)
    val_config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.validation_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)
    
    # Load config parameters file
    with open(os.path.join(val_config_param_path, 'config_parameters.yml'), 'r') as file:
        val_config_parameters = yaml.safe_load(file)

    config_corr_variables = config_parameters['Questionnaire_data']['connectivity_matrix_pathology']
    network_type = config_parameters['Questionnaire_data']['network_type']
    
    atlas_name = config_parameters['fMRI']['atlas_name']
    roi_folder = os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', 'resampled_ROIs', atlas_name)
    FC_dict = get_permutations(roi_folder)

    mapping_path = os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', 'mapping_network')

    # Get FC config for Discovery and Validation
    fc_config = get_corr_fc_config(config_parameters)
    val_fc_config = get_corr_fc_config(val_config_parameters)

    for corr_variable in config_corr_variables:
        association_by_fc_sum_stats_path = os.path.join(config_paths['USER_DATA']['RESULTS'],'associations_FC', fc_config,
                                                        f'association_fc_{corr_variable}','association_by_fc_summary_statistics.tsv')
        #TODO how to take BM4 & BM4_val for ex
        association_by_fc_sum_stats_val_path = os.path.join(config_paths['USER_DATA']['RESULTS'],'associations_FC', val_fc_config,
                                                            f'association_fc_{corr_variable}','association_by_fc_summary_statistics.tsv')

        association_by_fc_sum_stats = pd.read_csv(association_by_fc_sum_stats_path, sep='\t')
        association_by_fc_sum_stats_val = pd.read_csv(association_by_fc_sum_stats_val_path, sep='\t')

        mapping_network_label, ji_mapping_network_label = get_mapping(network_type, mapping_path)

        processed_sum_stats = preprocess_sum_stats(association_by_fc_sum_stats, FC_dict, network_type, mapping_network_label, ji_mapping_network_label=ji_mapping_network_label)
        processed_sum_stats_val = preprocess_sum_stats(association_by_fc_sum_stats_val, FC_dict, network_type, mapping_network_label, ji_mapping_network_label=ji_mapping_network_label)
        
        cor_FCs_validated = validated_FCs(processed_sum_stats, processed_sum_stats_val)

        heatmap_df = create_heatmap_df(processed_sum_stats, cor_FCs_validated, network_type)

        heatmap_df_sorted, network_order = sort_heatmap(heatmap_df, network_type)
        
        corr_matrix_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'associations_FC', fc_config, 
                                         f'association_fc_{corr_variable}', 'corr_matrix_FC')
        
        os.makedirs(corr_matrix_path, exist_ok=True)

        heatmap_plot_path = os.path.join(corr_matrix_path, f'{corr_variable}_network_{network_type}')
        save_heatmap_plot(heatmap_df_sorted, corr_variable, network_order, heatmap_plot_path)
        
        heatmap_df_sorted.to_csv(heatmap_plot_path + '.tsv', sep='\t')


if __name__ == '__main__' :
    main()