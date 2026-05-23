import os
import numpy as np
import pandas as pd
from nilearn.connectome import ConnectivityMeasure
import yaml
import configparser
import argparse
from tqdm import tqdm
import sys
sys.path.append('.')

from config.config_utils import get_time_series_config, get_fc_config

"""
inputs: - time series
        - ROIs labels
output: - FCs

steps:  - filter rsfmri on each roi for each subject
"""

# stats

def upper_tri_data_frame(df):
    '''
    Get the upper triangle of a squared dataframe with keeping the columns name and index
    
    input : dataframe
    output : type       : dataframe 
    '''
    df_flattened = df.where(np.triu(np.ones(df.shape)).astype(bool))
    np.fill_diagonal(df_flattened.values, None)
    df_flattened = df_flattened.stack().reset_index()
    return df_flattened


if __name__ == '__main__':
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description="Config log to load")
    parser.add_argument('--config_log', type=str, required=True, help="config log id to run")

    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)

    repetition_number = config_parameters['fMRI']['number_of_repetitions']
    time_series_config = get_time_series_config(config_parameters)

    # Get time_series path
    time_series_folder = os.path.join(config_paths['USER_DATA']['RESULTS'], 'time_series', time_series_config)

    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name']

    # Inputs path/load
    subjects_id = pd.read_csv(os.path.join(config_paths['USER_DATA']['DATA'], 'IDs', cohort_name, 'ids_kept.tsv'), header=None, sep="\t")[0]

    print('subject time series loading')
    subjects_dict = {}
    for i in tqdm(range(len(subjects_id))):
        subject = subjects_id[i]
        subject_time_series_path = os.path.join(time_series_folder,f"sub-{subject}.npy")
        subjects_dict[subject]=np.load(subject_time_series_path, allow_pickle=True)[:repetition_number,:] # add arr_0 if saved as .npz

    print('done')
    atlas_name = config_parameters['fMRI']['atlas_name']
    roi_paths = os.listdir(os.path.join(config_paths['USER_DATA']['DATA'], 'ROIs', 'resampled_ROIs', atlas_name))
    roi_labels = list(map(lambda x : x.split('.nii.gz')[0], roi_paths))

    # Estimation of the FCs
    print('Estimation of the FCs')
    connectivity_measure = config_parameters['fMRI']['connectivity_measure']
    correlation_measure = ConnectivityMeasure(kind=connectivity_measure)
    correlation_matrices = correlation_measure.fit_transform(subjects_dict.values())
    print('done')

    # Build a dir for the results of FC
    fc_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'FC')
    os.makedirs(fc_dir, exist_ok=True)

    # Build a dir for the results of the fc config
    fc_config = get_fc_config(config_parameters)
    outdir = os.path.join(fc_dir, fc_config)
    os.makedirs(outdir, exist_ok=True)

    fc_p_corr = {}
    for i, key in enumerate(subjects_dict.keys()):
        fc_p_corr[key] = pd.DataFrame(correlation_matrices[i], columns=roi_labels, index=roi_labels)

    # Flatten the matrices of FCs (and don't take the duplications (just the upper triangle))
    rs_data_flattened = {}
    for key in fc_p_corr.keys():
        df_flattened = upper_tri_data_frame(fc_p_corr[key])
        #df_flattened['ROIs'] = df_flattened['level_0'] + '_' + df_flattened['level_1']
        df_flattened.columns = ['roi_a', 'roi_b', 'FC']
        df_flattened.set_index(['roi_a', 'roi_b'], inplace=True)
        rs_data_flattened[key] = df_flattened['FC']

    rs_data_flattened_df = pd.DataFrame.from_dict(data=rs_data_flattened, orient='index')

    fc_summary_statistics = pd.DataFrame({
        'mean' : rs_data_flattened_df.mean(axis=0),
        'std' : rs_data_flattened_df.std(axis=0)
    })
    fc_summary_statistics.index.names = ['roi_a', 'roi_b']

    fc_summary_statistics.to_csv(os.path.join(outdir, 'fc_summary_statistics.tsv'), sep='\t')

    # Get the FID column
    rs_data_flattened_df.index.names = ['IID']
    rs_data_flattened_df.reset_index(inplace=True)
    rs_data_flattened_df['FID'] = rs_data_flattened_df['IID']
    final_phenotype = rs_data_flattened_df #pd.merge(rs_data_flattened_df, british_ancestry, on='IID')

    print('Writing phenotypes')
    # Write phenotypes
    data2save = final_phenotype.columns # rs_data_flattened_df if no UKB ; final_phenotype.columns when n4hukb is accessible
    for col1, col2 in data2save :  
        if col1 in ['IID', 'FID'] : # , 'in.white.British.ancestry.subset' to add if use file about british ancestry
            continue

        with open(os.path.join(outdir, col1 + '_' + col2 +'.phe'), 'w') as f:
            f.write('FID\tIID\tconnectivity\n')
            for fid, iid, phe in zip(final_phenotype['IID'], final_phenotype['IID'], final_phenotype[col1, col2]):
                f.write('{}\t{}\t{}\n'.format(fid, iid, phe))
