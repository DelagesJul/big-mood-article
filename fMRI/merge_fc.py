import os
import pandas as pd
import yaml
import configparser
import argparse
import math
import warnings
from tables import NaturalNameWarning, PerformanceWarning
from tqdm import tqdm
import sys
sys.path.append('.')

from config.config_utils import get_fc_config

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
    
    # Suppress the NaturalNameWarning and PerformanceWarning
    warnings.filterwarnings('ignore', category=NaturalNameWarning)
    warnings.filterwarnings('ignore', category=PerformanceWarning)

    # Get fc_config name
    fc_config = get_fc_config(config_parameters)

    # Path to the FCs of fc_config
    fc_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'FC', fc_config)

    # List all .phe files in the directory
    files = [f for f in os.listdir(fc_path) if f.endswith('.phe')]

   # Initialize the HDF5 file
    output_file = os.path.join(fc_path, 'fc_merged.h5')

    # To ensure we don't create a huge DataFrame in memory, we can write directly to an HDF5 store
    with pd.HDFStore(output_file, mode='w') as store:
        # Loop over files and process them one by one
        for i, file in enumerate(tqdm(files, desc="Processing files")):
            file_path = os.path.join(fc_path, file)
            fc_name = file.split('.phe')[0]
            df = pd.read_csv(file_path, sep='\t')
            df.rename(columns={'IID': 'participant_id', 'connectivity': fc_name}, inplace=True)
            df.drop('FID', axis=1, inplace=True)
            # Store the connectivity column with participant_id as the key
            store.put(f'connectivity_{i+1}', df.set_index('participant_id')[fc_name], format='table')

    # Combine all the stored columns into a single DataFrame
    with pd.HDFStore(output_file, mode='r') as store:
        # Create a list to hold each column as a DataFrame
        column_dfs = []
        for i in tqdm(range(len(files)), desc="Combining columns"):
            column_df = store[f'connectivity_{i+1}']
            column_df.name = files[i].split('.phe')[0]  # Set the column name to the file name without extension
            column_dfs.append(column_df)

        # Combine all the columns into a single DataFrame
        combined_df = pd.concat(column_dfs, axis=1)

    # Path where to save the merged FCs df
    outfile = os.path.join(fc_path, 'fc_merged.tsv')
    # Save the merged DataFrame to a new file
    combined_df.columns = combined_df.columns.str.replace('7Networks_', '', regex=False)
    combined_df.to_csv(outfile, sep='\t')

    print(f"Merging complete. The merged file is saved as '{outfile}'.")