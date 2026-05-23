import pandas as pd
import os
import configparser
import yaml
import requests
import argparse
import sys
sys.path.append('.')

from config.config_utils import get_fc_config, get_cohort_name

"""
Compute the genes chromosome and positions from their names, according to Ensembl GRCh37 database

inputs: - GRCh37 Ensembl database
        - genes list
output: - summaries of genes
"""

def get_gene_localization_GRCh37(gene_symbol):
    # Define the URL of the Ensembl API with GRCh37 assembly
    ensembl_api_url = f'https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/{gene_symbol}'

    try:
        # Send request GET to the Ensembl API
        response = requests.get(ensembl_api_url, headers={'Content-Type': 'application/json'})

        # Check if the request was successful (code of status HTTP 200)
        if response.status_code == 200:
            gene_data = response.json()
            if 'start' in gene_data and 'end' in gene_data and 'seq_region_name' in gene_data:
                # Extract relevant informations
                gene_start = gene_data['start']
                gene_end = gene_data['end']
                chromosome = gene_data['seq_region_name']
                if gene_start < gene_end :
                    gene_start -= 1000000
                    gene_end += 1000000
                else :
                    gene_start += 1000000
                    gene_end -= 1000000
                gene_summary = [gene_symbol, chromosome, gene_start, gene_end]
                return(gene_summary)
            else:
                print("Can't find gene localization data for given gene symbol")
        else:
            print(f"Error : {response.status_code} - {response.text} ; Please, check the name of the Gene if it exists in the Ensembl database or if it's name changed recently")

    except Exception as e:
        print(f'An error happend : {str(e)}')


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
        config_snp_filtration = yaml.safe_load(file)["SNP_filtration"]

    # Get FC config
    fc_config = get_fc_config(config_parameters)

    # output path
    output_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'mostest_genes_candidates', fc_config)

    if not os.path.exists(output_path) :
        os.mkdir(output_path)

    # initialise gene_lists
    genes_list = config_snp_filtration['genes']
    genes_summaries = []

    # compute gene_summary for each gene
    for gene in genes_list :
        summary = get_gene_localization_GRCh37(gene)
        genes_summaries.append(summary)

    # convert list to pd dataframe
    genes_summaries_pd = pd.DataFrame(genes_summaries, columns=['gene', 'chromosome', 'start_1Mbase', 'end_1Mbase'])
   
    # Save genes_summaries as tsv
    genes_summaries_pd.to_csv(os.path.join(output_path, 'genes_summaries.tsv'), sep='\t', index=False)
    genes_summaries_pd[['chromosome', 'start_1Mbase', 'end_1Mbase']].to_csv(os.path.join(output_path, 'genes_summaries_fuma.tsv'), sep='\t', index=False)
    