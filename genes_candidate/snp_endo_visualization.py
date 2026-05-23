import os
import shutil
import yaml
import subprocess
import configparser
import argparse
import pandas as pd
import numpy as np
from collections import Counter
import glob
import matplotlib.pyplot as plt
import seaborn as sns
import re
import nibabel as nib
from nilearn.plotting import find_parcellation_cut_coords,plot_connectome
import sys
sys.path.append('.')

from config.config_utils import get_corr_fc_config, get_fc_config, get_corr_morpho_config
from build_and_run_utils import run_sh_process_wait

def process_genotype_name(concat_snp_df, snp):
    """
    Process the genotype names in the DataFrame.
    This function modifies the genotype names to be more readable and counts the occurrences of each genotype.
    """
    # Filter SNP data
    filtered_snp_df = concat_snp_df[~concat_snp_df[snp].apply(lambda x: x == ['0', '0'])][[snp, 'participant_id']]
    filtered_snp_df[snp] = filtered_snp_df[snp].apply(lambda x: "".join(x))
    geno_counts = filtered_snp_df[snp].value_counts()
    filtered_snp_df[snp] = filtered_snp_df[snp].map(lambda x: f"{x} \n (n={geno_counts[x]})")
    
    # Sort genotypes by homozygous (TT/CC) first, then heterozygous (CT) in the middle
    homozygous = [g for g in geno_counts.index if g[0] == g[1]]
    heterozygous = [g for g in geno_counts.index if g[0] != g[1]]

    # Sort homozygous by count (descending)
    homozygous_sorted = sorted(homozygous, key=lambda g: -geno_counts[g])

    # Ensure CT is placed in the middle
    sorted_genotypes = (
        [homozygous_sorted[0]] + heterozygous + [homozygous_sorted[1]]
        if len(homozygous_sorted) == 2
        else homozygous_sorted + heterozygous
    )

    # Convert to categorical with labels showing counts
    filtered_snp_df[snp] = pd.Categorical(
        filtered_snp_df[snp], 
        categories=[f"{g} \n (n={geno_counts[g]})" for g in sorted_genotypes], 
        ordered=True
    )

    return filtered_snp_df, sorted_genotypes, geno_counts

def plot_snp_pheno_effects(snp, concat_snp_df, pheno_df, phenos, pheno_normalized=False, savefig = False, out=None):
    """
    Plot genotype effects on endophenotype.

    Parameters:
    snp (str): SNP identifier.
    concat_snp_df (pd.DataFrame): SNP genotype data.
    pheno_df (pd.DataFrame): Endophenotype data.
    phenos (list): List of endophenotype features.
    savefig (bool): Whether to save the figure.
    out (str): Output directory for saving the figure.
    """
    
    filtered_snp_df, sorted_genotypes, geno_counts = process_genotype_name(concat_snp_df, snp)
    
    # Plot pheno effects
    concat_df_pheno = pd.merge(filtered_snp_df, pheno_df, on='participant_id')
    colors = plt.cm.viridis(np.linspace(0, 1, len(phenos)))
    plt.figure(figsize=(4, 3))
    for i, pheno in enumerate(phenos):
        group_stats = concat_df_pheno.groupby(snp)[pheno].agg(["mean", "std", "count"])
        group_stats["SE"] = group_stats["std"] / np.sqrt(group_stats["count"])
        genotypes = group_stats.index
        means = group_stats["mean"].values
        errors = group_stats["SE"].values
        x_values = np.arange(len(genotypes)) + (i - len(phenos) / 2 + 0.5) * 0.05
        plt.errorbar(x_values, means, yerr=errors, fmt='_', label=pheno, color=colors[i], markersize=4, markeredgewidth=2, elinewidth=2)
    plt.xticks(np.arange(len(sorted_genotypes)), [f"{g} \n (n={geno_counts[g]})" for g in sorted_genotypes])
    plt.xlabel(f"{snp}")
    if pheno_normalized:
        plt.ylabel("Residualized normalized endophenotype")
    else:
        plt.ylabel("Residualized endophenotype")
    # plt.legend(loc='center left', bbox_to_anchor=(1, 0.5), fontsize='small')
    plt.legend(loc='best', fontsize='small')
    if savefig:
        plt.savefig(os.path.join(out, f'{snp}_pheno_effects.png'), dpi=300, bbox_inches='tight')
    else:
        plt.show()

def plot_snp_mca_effects(snp, concat_snp_df, mca_df, savefig = False, out=None):
    """
    Plot genotype effects on MCA factors.

    Parameters:
    snp (str): SNP identifier.
    concat_snp_df (pd.DataFrame): SNP genotype data.
    mca_df (pd.DataFrame): MCA factors data.
    savefig (bool): Whether to save the figure.
    out (str): Output directory for saving the figure.
    """
    filtered_snp_df, sorted_genotypes, geno_counts = process_genotype_name(concat_snp_df, snp)
    
    # Plot MCA effects
    concat_df_mca = pd.merge(filtered_snp_df, mca_df, on='participant_id')
    nb_comp = len(mca_df.columns) - 1
    colors = plt.cm.viridis(np.linspace(0, 1, nb_comp))
    plt.figure(figsize=(4, 3))
    for i, mca_pc in enumerate(mca_df[mca_df.columns[:-1]]):
        group_stats = concat_df_mca.groupby(snp)[mca_pc].agg(["mean", "std", "count"])
        group_stats["SE"] = group_stats["std"] / np.sqrt(group_stats["count"])
        genotypes = group_stats.index
        means = group_stats["mean"].values
        errors = group_stats["SE"].values
        x_values = np.arange(len(genotypes)) + (i - nb_comp / 2 + 0.5) * 0.05
        plt.errorbar(x_values, means, yerr=errors, fmt='_', label=f'MCA F{i+1}', color=colors[i], markersize=4, markeredgewidth=2, elinewidth=2)
    plt.xticks(np.arange(len(sorted_genotypes)), [f"{g} \n (n={geno_counts[g]})" for g in sorted_genotypes])
    plt.xlabel(f"{snp}")
    plt.ylabel("Residualized MCA Factors")
    plt.legend(loc='lower center')
    if savefig:
        plt.savefig(os.path.join(out, f'{snp}_mca_resid_effects.png'), dpi=300, bbox_inches='tight')
    else:
        plt.show()

def split_fc(fc):
    """
    Splits a functional connectivity string into its components.
    Args:
        fc (str): Functional connectivity string.
    Returns:
        list: List of ROIs involved in the functional connectivity.
    """
    # Split the string using regex on RH and LH pattern
    fc_split = re.split('((?:RH|LH))', fc)

    # 2 Cortical ROIs involved
    if len(fc_split) == 5:
        fc_rois = [''.join(fc_split[1:3])[:-1], ''.join(fc_split[3:5])]
    
    # 1 Subcortical & 1 Cortical ROI involved
    elif len(fc_split) == 3:
        # Subcortical ROI is second
        if fc_split[0] == '':
            new_split = re.split('_', fc)
            fc_rois = ['_'.join(new_split[:-1]), new_split[-1]]
        # Subcortical ROI is first
        else:
            fc_rois = [''.join(fc_split[0])[:-1], ''.join(fc_split[1:3])]
    # 2 Subcortical ROIs involved
    elif len(fc_split) == 1:
        fc_rois = fc_split[0].split('_')
    else:
        raise ValueError(f"Unexpected format for fc: {fc}")

    return fc_rois

def plot_fc_2d_glassbrain(raw_atlas, labels, snp, fcs,  savefig = False, out=None):
    """
    Plot functional connectivity on a 2D glass brain.
    Parameters:
        raw_atlas (nibabel.Nifti1Image): NIfTI image of the atlas.
        labels (pd.DataFrame): DataFrame containing labels and their corresponding indices.
        snp (str): SNP identifier.
        fcs (list): List of functional connectivity features.
        savefig (bool): Whether to save the figure.
        out (str): Output directory for saving the figure.
    """
    node_coords = find_parcellation_cut_coords(labels_img=raw_atlas)
    
    fc_pairs = [split_fc(fc) for fc in fcs]

    labels = labels.iloc[:,0].reset_index(drop=True).tolist()
    labels = {label.replace('7Networks_', ''):i for i, label in enumerate(labels)}

    fc_matrix  = np.zeros((node_coords.shape[0], node_coords.shape[0]))
    for fc in fc_pairs:
        fc_matrix[labels[fc[0]], labels[fc[1]]] = 1
        fc_matrix[labels[fc[1]], labels[fc[0]]] = 1

    # Remove isolated nodes (nodes with only NaN values in their row/column)
    connected_nodes = np.where(np.nansum(fc_matrix, axis=1) > 0)[0]
    # Filter the connectivity matrix and node coordinates
    filtered_matrix = fc_matrix[np.ix_(connected_nodes, connected_nodes)]
    filtered_coords = node_coords[connected_nodes]
    # Replace 0s with NaN (so only 1s are plotted)
    filtered_matrix[filtered_matrix == 0] = np.nan
    # fill the diagonal with 1s
    np.fill_diagonal(filtered_matrix, 1)
    # Filter the roi node labels
    filtered_labels = [next(k for k, val in labels.items() if val == v) for v in connected_nodes]

    subcortical_label = 'Sub-Cortical'
    yeo_networks = {'Vis':1, 'DorsAttn':2, 'Default':3, 'SalVentAttn':4, 'SomMot':5, 'Cont':6, 'Limbic':7}
    network_cmap = sns.color_palette('tab10', n_colors=len(yeo_networks)+1)
    cmap = {net:color for net, color in zip(list(yeo_networks.keys()) + [subcortical_label], network_cmap)}
    mapping_roi = {}
    for roi in labels.keys():
        network = next((net for net in yeo_networks.keys() if net in roi), subcortical_label)
        mapping_roi[roi] = network
    
    node_network = [mapping_roi[label] for label in filtered_labels]
    node_color = [cmap[net] for net in node_network]

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))  # 1 row, 3 columns
    plot_connectome(filtered_matrix, filtered_coords,node_color=node_color,node_size=50,edge_kwargs={'linewidth': 1.5}, display_mode='y', figure=fig, axes=axes[0])
    plot_connectome(filtered_matrix, filtered_coords,node_color=node_color,node_size=50,edge_kwargs={'linewidth': 1.5}, display_mode='x', figure=fig, axes=axes[1])
    plot_connectome(filtered_matrix, filtered_coords,node_color=node_color,node_size=50,edge_kwargs={'linewidth': 1.5}, display_mode='z', figure=fig, axes=axes[2])
    for i, (x, y, z) in enumerate(filtered_coords):
        if 'lh' in filtered_labels[i].lower():
            plt.text(x-10, y, filtered_labels[i], fontsize=10, color='black', fontweight='bold', ha='right', va='center')
        elif 'rh' in filtered_labels[i].lower():
             plt.text(x+10, y, filtered_labels[i], fontsize=10, color='black', fontweight='bold', ha='left', va='center')
             
    plt.subplots_adjust(wspace=0.8)
    if savefig:
        plt.savefig(os.path.join(out, f'{snp}_fc_2dglassbrain.png'), dpi=300)
    else:
        plt.show()

def parse_and_clean_list_str(s):
    if not isinstance(s, str):
        return s

    # Remove outer brackets
    s = s.strip()[1:-1].strip()

    # Split by spaces or newline
    items = re.split(r"[\s]+", s)

    cleaned = []
    for item in items:
        item = item.strip("',\"")                      # Remove quotes/commas
        item = re.sub(r'_(\d+)', '', item)             # Remove _number (all occurrences)
        item = re.sub(r'(LH|RH)_', '', item)         # Remove all LH_ or RH_ prefixes
        if item:
            cleaned.append(item)

    return cleaned

def process_endophenotype(endophenotype_name, args, config_paths, pheno_config, corr_var, indSigSNP_df, eqtl_df, mca_df, raw_atlas, labels, config_mvgwas, FUMA_dl_path):
    """
    Process and visualize SNP effects for a given endophenotype.

    Parameters:
    endophenotype_name (str): The name of the endophenotype ('fc', 'morpho', etc.).
    args (argparse.Namespace): Parsed command-line arguments.
    config_paths (configparser.ConfigParser): Configuration paths.
    pheno_config (str): Phenotype configuration.
    corr_var (str): Correlation variable.
    indSigSNP_df (pd.DataFrame): DataFrame of significant SNPs.
    eqtl_df (pd.DataFrame): DataFrame of eQTL data.
    mca_df (pd.DataFrame): MCA components data.
    raw_atlas (nibabel.Nifti1Image): NIfTI image of the atlas.
    labels (pd.DataFrame): DataFrame containing labels and their corresponding indices.
    config_mvgwas (dict): Configuration for mvGWAS.
    FUMA_dl_path (str): Path to FUMA results directory.
    """
    if args.normalize == 'False':
        resid_pheno = os.path.join(config_paths['USER_DATA']['RESULTS'], 'residualization', pheno_config, corr_var, 'residualized_phenotypes_untransformed.txt')
    else:
        resid_pheno = os.path.join(config_paths['USER_DATA']['RESULTS'], 'residualization', pheno_config, corr_var, 'residualized_phenotypes.txt')
    if not os.path.exists(resid_pheno):
        print(f"Residualization file {resid_pheno} does not exist. Skipping...")
        return

    resid_index = os.path.join(config_paths['USER_DATA']['RESULTS'], 'residualization', pheno_config, corr_var, 'residualized_index.txt')
    # Create output directory
    outdir = os.path.join(FUMA_dl_path, 'snp_pheno_visualization', pheno_config, corr_var)
    os.makedirs(outdir, exist_ok=True)

    univ_pheno_list = []
    all_univ_pheno_snp_dfs = []
    all_univ_sumstats_dfs = []

    # Filter indSigSNP_df based on subset of SNPs list "snps_of_interest"
    snps_of_interest = [
        #'rs12218858', 
        'rs7917322', 'rs10870313', 
        #'rs13016665', 'rs10204616', 
        # 'rs62055888'
        ] # LHPP, STK32C_PWWP2B x2, VRK x2, 17q21.31
    indSigSNP_df = indSigSNP_df[indSigSNP_df.rsID.isin(snps_of_interest)]

    # Loop over each chromosome
    for chr in np.unique(indSigSNP_df.chr.values):
        chr_sample_path = os.path.join(FUMA_dl_path, 'chr_sample', f'chr{chr}_sample')
        # Load the .ped and .map sample file with phenotype of each individual for each lead SNPs of a given chromosome
        ped_file = pd.read_csv(os.path.join(chr_sample_path, f'chr{chr}_snps_sample.ped'), sep='\t', header=None)
        map_file = pd.read_csv(os.path.join(chr_sample_path, f'chr{chr}_snps_sample.map'), sep='\t', header=None)

        # Store in a list the lead SNPs of a given chromosome
        snp_order = map_file[1].values.tolist()
        # Select only the columns with SNPs
        snp_df = ped_file.loc[:, ped_file.columns[6:]].copy()
        # Merge in a list each pair of nucleotide
        for i, col in enumerate(snp_df):
            if i % 2 == 0:
                merged_col_name = snp_order[i // 2]
                snp_df[merged_col_name] = snp_df.iloc[:, i:i+2].values.tolist()
        # Filter the previous columns
        concat_snp_df = snp_df.iloc[:, -len(snp_order):]
        concat_snp_df.index = ped_file.iloc[:, 0]
        concat_snp_df.index.name = 'participant_id'
        concat_snp_df['participant_id'] = concat_snp_df.index
        concat_snp_df.reset_index(drop=True, inplace=True)

        # Save the SNP in a csv file
        concat_snp_df.to_csv(os.path.join(chr_sample_path, f'chr{chr}_sample_concat.tsv'), sep='\t')

        mostest_univ_sumstats = os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest', pheno_config, corr_var, 
                                                f'chromosome_{chr}', f'mostest_chr_{chr}_univariate',  f"mostest_uni_chr_{chr}_{config_mvgwas['stat']}.zmat.csv")

        mostest_univ_sumstats_df = pd.read_csv(mostest_univ_sumstats, sep='\t')
        mostest_univ_sumstats_df = mostest_univ_sumstats_df[mostest_univ_sumstats_df.SNP.isin(indSigSNP_df.rsID.unique())]

        univ_pheno_snp = mostest_univ_sumstats_df[mostest_univ_sumstats_df.PVAL<1e-5].groupby('SNP')['Phenotype'].unique().to_dict()
        unique_pheno = mostest_univ_sumstats_df[mostest_univ_sumstats_df.PVAL<1e-5].Phenotype.unique()

        univ_sumstats_chr_df = mostest_univ_sumstats_df[mostest_univ_sumstats_df.PVAL<1e-5].copy()
        univ_sumstats_chr_df['chr'] = chr

        all_univ_sumstats_dfs.append(univ_sumstats_chr_df)

        # Save univ_pheno_snp in a df
        univ_pheno_snp_df = pd.DataFrame({
            'rsID': list(univ_pheno_snp.keys()),
            'univariate_phenos': list(univ_pheno_snp.values())
            })
        univ_pheno_snp_df['chr'] = chr
        univ_pheno_snp_df['eQTL_gene'] = None

        if len(unique_pheno) != 0:
            try:
                resid_pheno_df = pd.read_csv(resid_pheno, sep='\t', usecols=unique_pheno)
            except ValueError:
                resid_pheno_df = pd.read_csv(resid_pheno, sep='\t')
                resid_pheno_df = resid_pheno_df[[col for col in unique_pheno if col in resid_pheno_df.columns]]
            resid_index_df = pd.read_csv(resid_index)
            pheno_df = pd.concat([resid_pheno_df,resid_index_df], axis=1).rename(columns={'IID':'participant_id'})
            
            for snp in univ_pheno_snp.keys():
                # Save the eQTL gene(s) for each SNP
                if not eqtl_df[eqtl_df.rsID == snp].symbol.unique().tolist():
                    univ_pheno_snp_df.loc[univ_pheno_snp_df.rsID == snp, 'eQTL_gene'] = None
                else:
                    univ_pheno_snp_df.at[univ_pheno_snp_df[univ_pheno_snp_df.rsID == snp].index[0], 'eQTL_gene'] = eqtl_df[eqtl_df.rsID == snp].symbol.unique().tolist()[0]

                # Get the phenos for the current SNP
                univ_pheno_temp = univ_pheno_snp[snp]
                # Filter only phenos of interest
                univ_pheno = [pheno for pheno in univ_pheno_temp if pheno in pheno_df.columns]
                # Add to the global list for counting
                univ_pheno_list.extend(univ_pheno)
                # Extract phenos for the given SNP
                pheno_snp_df = pheno_df[[col for col in pheno_df.columns if col in univ_pheno] + ['participant_id']]

                if args.normalize == 'False':
                    plot_snp_pheno_effects(snp, concat_snp_df, pheno_snp_df, univ_pheno, savefig=True, out=outdir)
                else:
                    plot_snp_pheno_effects(snp, concat_snp_df, pheno_snp_df, univ_pheno, pheno_normalized=True, savefig=True, out=outdir)

                plot_snp_mca_effects(snp, concat_snp_df, mca_df, savefig=True, out=outdir)
                if endophenotype_name == 'fc':
                    plot_fc_2d_glassbrain(raw_atlas, labels, snp, univ_pheno, savefig=True, out=outdir)

        # Collect this df into the list
        all_univ_pheno_snp_dfs.append(univ_pheno_snp_df)

    # Save the univariate phenos Counter
    df_counts = pd.DataFrame.from_dict(Counter(univ_pheno_list), orient='index', columns=['count'])
    df_counts = df_counts.reset_index().rename(columns={'index': 'pheno'})
    df_counts.to_csv(os.path.join(outdir, 'univariate_pheno_counts.tsv'), sep='\t', index=False)

    # Save the univariate SNPs DataFrame
    all_univ_pheno_snp_df = pd.concat(all_univ_pheno_snp_dfs, ignore_index=True)
    all_univ_pheno_snp_df['univariate_phenos_stripped_unique'] = all_univ_pheno_snp_df['univariate_phenos'].apply(parse_and_clean_list_str)
    all_univ_pheno_snp_df['univariate_phenos_stripped_unique'] = all_univ_pheno_snp_df['univariate_phenos_stripped_unique'].apply(lambda x: list(set(x)))
    all_univ_pheno_snp_df.to_csv(os.path.join(outdir, 'univariate_pheno_snps.tsv'), sep='\t', index=False)

    all_univ_sumstats_df = pd.concat(all_univ_sumstats_dfs, ignore_index=True)
    all_univ_sumstats_df.to_csv(os.path.join(outdir, 'univariate_sumstats_concat.tsv'), sep='\t', index=False)

if __name__ == '__main__':
    # Get parse arguments
    parser = argparse.ArgumentParser(description='Config log and output folder')
    parser.add_argument('--config_log', type=str, required=True, help="config log id to run")
    parser.add_argument('--fuma_name', type=str, required=True, help="name of the FUMA analysis")
    parser.add_argument('--associated', type=str, required=True, help="are the endophenotypes previously associated with a phenotype ?")
    parser.add_argument('--normalize', type=str, required=True, help="do you want the endophenotypes to be normalized ?")

    args = parser.parse_args()
    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)
 
    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)
        config_mvgwas = config_parameters['mvGWAS']
        endophenotype_name = config_parameters['IDs_selection']['endophenotype']

    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']
    
    FUMA_dl_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'FUMA', f'FUMA_{args.fuma_name}')
    
    indSigSNP_df = pd.read_csv(os.path.join(FUMA_dl_path, 'IndSigSNPs.txt'), sep='\t')

    eqtl = pd.read_csv(os.path.join(FUMA_dl_path, 'eqtl.txt'), sep='\t')
    eqtl_df = eqtl[eqtl[['pos', 'chr']].apply(tuple, axis=1).isin(indSigSNP_df[['pos', 'chr']].apply(tuple, axis=1))]
    eqtl_df = eqtl_df.merge(indSigSNP_df[['pos', 'chr', 'rsID']], on=['pos', 'chr'], how='left')
    eqtl_df = eqtl_df[eqtl_df.FDR < 0.05]
    
    indSigSNP_df = indSigSNP_df[indSigSNP_df.rsID.isin(eqtl_df.rsID.unique())]
    
    config_corr_variables = config_parameters['Questionnaire_data']['matrix_assoc_endophenotypes']
    
    resid_mca = os.path.join(config_paths['USER_DATA']['RESULTS'], 'residualization', 'CIDI_SF_BESPOKE_mca_pc_1_pc_2', 'residualized_phenotypes.txt')
    resid_index = os.path.join(config_paths['USER_DATA']['RESULTS'], 'residualization', 'CIDI_SF_BESPOKE_mca_pc_1_pc_2', 'residualized_index.txt')
    resid_mca_df = pd.read_csv(resid_mca, sep='\t')
    resid_index_df = pd.read_csv(resid_index)
    mca_df = pd.concat([resid_mca_df,resid_index_df], axis=1).rename(columns={'IID':'participant_id'})

    raw_atlas = nib.load(os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', 'raw_ROIs', 'Schaefer100Tian', 'Schaefer2018_100Parcels_7Networks_order_Tian_Subcortex_S1_MNI152NLin6Asym_2mm.nii.gz'))
    labels = pd.read_csv(os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', 'raw_ROIs', 'Schaefer100Tian', 'Schaefer2018_100Parcels_7Networks_order_Tian_Subcortex_S1_label.txt'), sep='\t', header=None, index_col=0)

    for corr_var in config_corr_variables:
        if endophenotype_name == 'fc':
            # Get endophenotype config
            if args.associated == 'True':
                pheno_config = get_corr_fc_config(config_parameters)
            else:
                pheno_config = get_fc_config(config_parameters)
            process_endophenotype(endophenotype_name, args, config_paths, pheno_config, corr_var, indSigSNP_df, eqtl_df, mca_df, raw_atlas, labels, config_mvgwas, FUMA_dl_path)
        elif endophenotype_name == 'morpho':
            morpho_measures = config_parameters['Morphometry']['measures']  # This is a list
            for measure in morpho_measures:
                corr_config = get_corr_morpho_config(config_parameters, measure)
                process_endophenotype(endophenotype_name, args, config_paths, corr_config, corr_var, indSigSNP_df, eqtl_df, mca_df, raw_atlas, labels, config_mvgwas, FUMA_dl_path)