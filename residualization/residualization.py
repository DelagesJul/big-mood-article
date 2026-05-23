import os
import yaml
import configparser
import argparse
import glob
import pandas as pd
import numpy as np
import pickle
from neuroCombat import neuroCombat
from sklearn.utils import resample
from sklearn.experimental import enable_iterative_imputer
from sklearn.impute import SimpleImputer, IterativeImputer
from sklearn.preprocessing import StandardScaler
import statsmodels.formula.api as smf
import statsmodels.stats.multitest
from scipy.stats import rankdata, norm
from tqdm import tqdm
from joblib import Parallel, delayed
import sys
sys.path.append('.')

from config.config_utils import get_fc_config, get_corr_fc_config, get_corr_morpho_config

"""
inputs: - ROIs
        - imputed data
        - id bgen
        - FCs list
        - covariates
output: - time series

steps:  - filter rsfmri on each roi for each subject
"""

###### FUNCTIONS USED IN COMPUTE ASSOCIATION FC SCORE ######

def get_formula(df):
    """
    Write linear regression formula using covariate and score lists

    arguments:
        - covars_list (list): list of all covariates used in the regression
        - scores_list (list): list of scores used in the regression
    
    outputs:
        - formula (string): formula as a string
    """
    
    return f'endophenotype ~ ' + ' + '.join(df.columns.tolist())

def clean_names(names_list):
    """
    Replace spaces and '-' by underscores and remove parenthesis for all elements in list

    arguments:
        - names_list : list of strings
    
    outputs:
        - new_list : list of cleaned strings
    """
    new_list = [s.replace(' ', '_').replace('-','_').replace('(','').replace(')','').replace(',','') for s in names_list]
    return new_list

def get_used_covars(config_parameters, endophenotype='fc'):
    """
    Get covariates to be used in the linear regression from configuration file,
    check that they are present inside the covariates dataframe and return them as a list

    Arguments:
        - config_parameters (dict): configuration paramters dict
        - endophenotype (str): type of endophenotype ('fc' or 'morpho')
    
    Outputs:
        - covariates_to_use (list): list of covariates to use in the linear regresion
    """
    covars_list = [covar for covar in config_parameters['Covariates'].keys() if config_parameters['Covariates'][covar]]    
    covariates_to_use = []

    # Age at session 2
    if 'age_ses2' in covars_list:
        covariates_to_use.append('Age')
    
    # Genetic sex
    if 'genetic_sex' in covars_list:
        covariates_to_use.append('Sex')

    # Genotyping array
    if 'array' in covars_list:
        covariates_to_use.append('Array')
    
    # 10 first PCS computed by UKB
    if '10_first_pcs_ukb' in covars_list: 
        covariates_to_use += ['PC1', 'PC2', 'PC3', 'PC4', 'PC5', 'PC6', 'PC7', 'PC8', 'PC9', 'PC10']
    
    # Assesment center
    if 'assessment_center' in covars_list: 
        covariates_to_use.append('Assessment_center')
    
    if endophenotype == 'fc':
        covariates_to_use += config_parameters['fMRI']['confounds']
    elif endophenotype == 'morpho':
        covariates_to_use += config_parameters['Morphometry']['confounds']

    return covariates_to_use

def replace_outliers(df, cols):
    # Iterate over each column
    for col in cols:
        # Compute the median of the column
        median = df[col].median()
        # Compute the Median Absolute Deviation (MAD)
        mad = np.median(np.abs(df[col] - median))
        # Compute 5 times the mad
        threshold = 5 * mad
        # Set nan if values are above the mad threshold  
        df[col] = df[col].apply(lambda x: np.nan if np.abs(x - median) > threshold else x)

        df[col].fillna(median, inplace=True)
    return df

def scale_df(df, cols):
    # Initialize the StandardScaler
    scaler = StandardScaler()
    # Fit and transform the data
    demeaned_cols = scaler.fit_transform(df[cols])
    # Convert the scaled data back to a dataframe
    df[cols] = demeaned_cols
    return df

def preprocess_covars_pheno_df(covars_pheno_df, trait=None, squared=False):

    # List of columns that can't be demeaned
    if trait:
        categorical_covars = ['Sex','Array','Assessment_center'] + [trait]
    else:
        categorical_covars = ['Sex','Array','Assessment_center']

    not_replace_outliers_covars = categorical_covars + ['Age', 'Height', 'Weight', 'Body_mass_index_BMI']
    replace_outliers_covars = [col for col in covars_pheno_df.columns if col not in not_replace_outliers_covars]
    # Remove the continuous values 5 times greater than the median absolute deviation
    covars_pheno_df = replace_outliers(covars_pheno_df, replace_outliers_covars)

    if squared:
        # Square the covariates that's need to be square (don't take the last covars which is the phenotype of interest)
        covars_not_squared = ['Height', 'Weight', 'Body_mass_index_BMI', 'PC1', 'PC2', 'PC3', 'PC4', 'PC5', 'PC6', 'PC7', 'PC8', 'PC9', 'PC10'] + categorical_covars
        continuous_covars_squared = [col for col in covars_pheno_df.columns if col not in covars_not_squared]
        # Create for each continuous variable its squared version
        for continuous_covar_squared in continuous_covars_squared:
            covars_pheno_df[f'{continuous_covar_squared}_squared'] = covars_pheno_df[continuous_covar_squared]**2
    
    # Update the list of colums that needs to be demeaned
    continuous_covars_updated = [col for col in covars_pheno_df.columns if col not in categorical_covars]
    # Scale each continuous columns
    covars_pheno_df = scale_df(covars_pheno_df, continuous_covars_updated)

    # List of all covars processed
    covars_list = covars_pheno_df.columns.tolist()
    # If indicated, compute Age * Sex and Age_squared * Sex
    if 'Sex' in covars_list and 'Age' in covars_list:
        covars_pheno_df['Age_Sex'] = covars_pheno_df['Age']*covars_pheno_df['Sex']
        if squared:
            covars_pheno_df['Age_squared_Sex'] = covars_pheno_df['Age_squared']*covars_pheno_df['Sex']
    return covars_pheno_df


def linear_regression_test(formula, data):
    """
    Performs a linar regression of formula using data and retrun the result.
    
    Arguments:
        - formula (string) : input formula for statsmodel api
        - data (pandas.DataFrame) : dataframe containing endophenotype, scores and covariates for each subject (N_sub, N_variables)
    
    Outputs:
        - result (statsmodel.RegressionResult) : result of linear regression
    """
    model = smf.ols(formula, data = data)
    #model = smf.mixedlm(formula, data=data, groups=data['Assessment_center'], re_formula='1') # mixed linear model
    result = model.fit()
    return result

######## ASSOCIATION FC-trait #########

def run_regression(endophenotype_name, formula, covars_pheno_df, endophenotype_column):
    # Replace hyphens with underscores
    endophenotype_name_formula = endophenotype_name.replace('-', '_').replace(' ', '_').replace('&', '_and_').replace('4th', 'Fourth').replace('3rd', 'Third').replace('5th', 'Fifth').replace('6th', 'Sixth').replace('7th', 'Seventh')
    
    # Prepare the formula for this feature
    formula_endophenotype_name = formula.replace('endophenotype', endophenotype_name_formula)
    
    # Create the concatenated DataFrame
    covars_pheno_endophenotype_df = pd.concat([covars_pheno_df, endophenotype_column], axis=1, join='inner')
    
    # Rename the column to avoid issues with hyphens
    covars_pheno_endophenotype_df.rename(columns={endophenotype_name: endophenotype_name_formula}, inplace=True)
    
    # Run the regression
    return endophenotype_name, linear_regression_test(formula_endophenotype_name, covars_pheno_endophenotype_df)

def compute_association_merged_fc(merged_fc_path, covars_pheno, trait, resample=False, do_neuroComBat=True, 
                                  permutation_test=False, bootstraped_fc_path=None, nJobs=128):
    """
    Resample the merged covars_pheno_FC data for bootstrap use, then apply neuroComBat on merged FC.
    Finally, do lm() to estimate the beta_1 that multiply the phenotype in formula of type :
        FC ~ beta_1 * phenotype + beta_n * confounds for n in [2,len(confounds)]
    """
    if type(covars_pheno) == str:
        covars_pheno_df = pd.read_csv(covars_pheno, sep='\t', index_col='participant_id')
    if type(covars_pheno) == pd.DataFrame:
        covars_pheno_df = covars_pheno

    # load fc and edit column names
    merged_fc = pd.read_csv(merged_fc_path, sep='\t', index_col='participant_id')

    # Fisher's r to z on connectivity
    merged_fc = np.arctanh(merged_fc)
    # Filter the merged FC to take only participant id that are present in covars_pheno_df
    merged_fc = merged_fc[merged_fc.index.isin(covars_pheno_df.index)]

    if resample and permutation_test:
        raise ValueError('Resample and permutation test can not be both True')
    
    if resample:
        # Resample the dataframes for the bootstrap iteration
        covars_pheno_df, merged_fc = resample_endophenotype_covars_pheno(covars_pheno_df, merged_fc)
    
    covars_pheno_df = preprocess_covars_pheno_df(covars_pheno_df, trait, squared=True)

    if do_neuroComBat:
        # Harmonize the FCs for assessment center with neuroComBat
        merged_fc = harmonize_endophenotype(merged_fc, covars_pheno_df)
        covars_pheno_df.drop(['Sex', 'Assessment_center'], axis=1, inplace=True)

    if permutation_test:
        # Run permutation test
        covars_pheno_df, merged_fc = permutation_test_process(covars_pheno_df, trait, merged_fc, bootstraped_fc_path)

    formula = get_formula(covars_pheno_df)

    fc_corr_models = {}
    lm_summaries = None
    chunk_size = nJobs * 10
    for i in range(0, len(merged_fc.columns), chunk_size):
        chunk_columns = merged_fc.columns[i:i + chunk_size]
        
        results = Parallel(n_jobs=int(nJobs/4), backend='loky')(
            delayed(run_regression)(fc_name, formula, covars_pheno_df, merged_fc[fc_name]) 
            for fc_name in chunk_columns
        )
        
        fc_corr_models = {fc_name: result for fc_name, result in results}

        lm_summaries_chunk = concat_lm_summaries(fc_corr_models, [trait])
        lm_summaries = pd.concat([lm_summaries, lm_summaries_chunk]) if lm_summaries is not None else lm_summaries_chunk
    return lm_summaries

def compute_association_morpho(morpho_path, covars_pheno, trait, drop_cols, resample=False, do_neuroComBat=True, 
                                  permutation_test=False, bootstraped_morpho_path=None, nJobs=128):
    """
    Resample the morphometric measures for bootstrap use, then apply neuroComBat.
    Finally, do lm() to estimate the beta_1 that multiply the phenotype in formula of type :
        morpho ~ beta_1 * phenotype + beta_n * confounds for n in [2,len(confounds)]
    """
    if type(covars_pheno) == str:
        covars_pheno_df = pd.read_csv(covars_pheno, sep='\t', index_col='participant_id')
    if type(covars_pheno) == pd.DataFrame:
        covars_pheno_df = covars_pheno

    # load morpho measures and edit column names
    morpho_df = pd.read_csv(morpho_path, sep='\t', index_col='participant_id')
    
    # Filter the merged FC to take only participant id that are present in covars_pheno_df
    morpho_df = morpho_df[morpho_df.index.isin(covars_pheno_df.index)]

    morpho_df = morpho_df.drop(columns=drop_cols, errors='ignore')

    if resample and permutation_test:
        raise ValueError('Resample and permutation test can not be both True')
    
    if resample:
        # Resample the dataframes for the bootstrap iteration
        covars_pheno_df, morpho_df = resample_endophenotype_covars_pheno(covars_pheno_df, morpho_df)
    
    covars_pheno_df = preprocess_covars_pheno_df(covars_pheno_df, trait, squared=True)

    if do_neuroComBat:
        # Harmonize the morphometric measures for assessment center with neuroComBat
        morpho_df = harmonize_endophenotype(morpho_df, covars_pheno_df)
        covars_pheno_df.drop(['Sex', 'Assessment_center'], axis=1, inplace=True)

    if permutation_test:
        # Run permutation test
        covars_pheno_df, morpho_df = permutation_test_process(covars_pheno_df, trait, morpho_df, bootstraped_morpho_path)

    formula = get_formula(covars_pheno_df)
    
    morpho_corr_models = {}
    lm_summaries = None
    chunk_size = nJobs * 10
    for i in range(0, len(morpho_df.columns), chunk_size):
        chunk_columns = morpho_df.columns[i:i + chunk_size]
        
        results = Parallel(n_jobs=int(nJobs/4), backend='loky')(
            delayed(run_regression)(fs_measure, formula, covars_pheno_df, morpho_df[fs_measure]) 
            for fs_measure in chunk_columns
        )
        
        morpho_corr_models = {fs_measure: result for fs_measure, result in results}

        lm_summaries_chunk = concat_lm_summaries(morpho_corr_models, [trait])
        lm_summaries = pd.concat([lm_summaries, lm_summaries_chunk]) if lm_summaries is not None else lm_summaries_chunk
    return lm_summaries

def concat_lm_summaries(lm_models, parameters):
    """
    Takes a dictionnary of lm results table, transform them to a df and concat them.
    Additional correction of p-values is applied
    
    Arguments:
        - lm_models dict{(statsmodel.ResultsWrapper)} : dict of all results object returned by statsmodel
        - parameters (list) : list of paramters to extract summary statistics for
    
    Outputs:
        - lm_summaries (pandas.DataFrame) : dataframe containing summary statistics of all lm models for sepcified paramters (N_params, 6)
    """
    summary_dict = {key: lm_summary_to_dataframe(model, parameters).assign(Endophenotype=key)
                for key, model in lm_models.items()}

    lm_summaries = pd.concat(summary_dict.values())
    lm_summaries.set_index('Endophenotype', inplace=True)

    # Correct pvalues for multiple testing (FDR + Bonferonni Correction)
    lm_summaries['pval_fdr'] = statsmodels.stats.multitest.fdrcorrection(lm_summaries['pval'])[1]
    lm_summaries['pval_bonf'] = lm_summaries['pval']*lm_summaries.shape[0]
    lm_summaries['pval_bonf'] = lm_summaries['pval_bonf'].clip(upper=1)
    return lm_summaries

def lm_summary_to_dataframe(lm_model, parameters):
    """
    Takes a statsmodel results table and transforms it into a 
    
    Arguments:
        - lm_model (statsmodel.ResultsWrapper) : result object returned by statsmodel
        - parameters (list) : list of paramters to extract summary statistics for
    
    Outputs:
        - results_df (pandas.DataFrame) : dataframe containing summary statistics for sepcified paramters (N_params, 6)
    """
    pvals = lm_model.pvalues
    coeff = lm_model.params
    conf_lower = lm_model.conf_int()[0]
    conf_higher = lm_model.conf_int()[1]
    t_values = lm_model.tvalues
    stds = lm_model.bse

    lm_summary = pd.DataFrame({'coeff':coeff,
                               'std':stds,
                               'tvalue':t_values,
                               'pval':pvals,                                                         
                               'conf_lower':conf_lower,
                               'conf_higher':conf_higher,
                                })
    lm_summary['Phenotype'] = lm_summary.index
    lm_summary = lm_summary.loc[parameters]
    lm_summary.reset_index(drop=True, inplace=True)
    return lm_summary

def resample_endophenotype_covars_pheno(covars_pheno_df, endophenotype_df):
    resampled_covars_pheno_df = resample(covars_pheno_df, n_samples=len(covars_pheno_df), replace=True)
    resampled_endophenotype_df = endophenotype_df.reindex(resampled_covars_pheno_df.index)
    
    if (resampled_endophenotype_df.index != resampled_covars_pheno_df.index).any():
        raise ValueError(f'Index from endophenotype and covars dataframes are not the same')
    
    return resampled_covars_pheno_df, resampled_endophenotype_df

def permutation_test_process(covars_pheno_df, trait, endophenotype_df, bootstraped_morpho_path):
    """
    Perform a permutation test on the covars_pheno_df dataframe by shuffling the phenotype column.
    The permutation test should be performed after the bootstrapping process.
    The endophenotype_df dataframe is reduced to only boostraped endophenotypes.
    """
    covars_pheno_df[trait] = np.random.permutation(covars_pheno_df[trait])

    # Load the bootstrapped endophenotypes
    bootstraped_endophenotype = pd.read_csv(bootstraped_morpho_path)
    # Filter the endophenotypes to take only the bootstraped endophenotypes
    endophenotype_df = endophenotype_df[endophenotype_df.columns[endophenotype_df.columns.isin(bootstraped_endophenotype.Endophenotype.values)]]

    return covars_pheno_df, endophenotype_df

def harmonize_endophenotype(endophenotype_df, covars_df):
    """
    Harmonize the endophenotype for assessment center using neuroComBat
    """
    if 'Assessment_center' not in covars_df.columns:
        raise ValueError(f'Assessment_center is not present in the covars dataframe')
    if 'Sex' not in covars_df.columns:
        raise ValueError(f'Sex is not present in the covars dataframe')
    
    combat_output = neuroCombat(
        dat=endophenotype_df.values.T,
        covars=covars_df,
        batch_col=['Assessment_center'],
        categorical_cols = ['Sex']
    )
    harmonized_endophenotype_df_df = pd.DataFrame(combat_output['data'].T, index=endophenotype_df.index, columns=endophenotype_df.columns)
    return harmonized_endophenotype_df_df

####### Residualization ########

def residualize_endophenotype(merged_endophenotype, covars_df, formula):
    endophenotype_corr_models = {}
    for endophenotype_name in merged_endophenotype.columns:
        
        endophenotype_name, lm_model = run_regression(endophenotype_name, formula, covars_df, merged_endophenotype[endophenotype_name])
        
        endophenotype_corr_models.update({endophenotype_name: lm_model.resid})

    return endophenotype_corr_models

def rank_INT(x, c=1/2):
    """
    Rank-based inverse normal transformation.
    Args:
        x: 1D array-like
        c: constant (default = 1/2 for Bliss' formula, alternative = 3/8 for Blom's formula)
    Returns:
        Transformed array with normal distribution
    """
    x = np.asarray(x)
    ranks = rankdata(x, method='average')
    transformed = norm.ppf((ranks - c) / (len(ranks) + 1 - 2 * c))
    return transformed

def align_ids_with_fam(result_all_endophenotype, fam_file):
    """
    Align the residualized endophenotypes ids with the .fam file ids for Mostest
    """
    result_all_endophenotype_sorted = result_all_endophenotype.sort_values('FID')
    result_all_endophenotype_sorted = result_all_endophenotype_sorted.set_index('IID')
    result_all_endophenotype_sorted = result_all_endophenotype_sorted.reindex(fam_file[0].tolist())
    return result_all_endophenotype_sorted

def export_residualized_endophenotypes(endophenotype_corr_models, config_paths, cohort_name,
                                       corr_var, residualization_dir_endophenotype_config, normalize=True):
    """
    Concatenates and formats residualized endophenotype models for use with MOSTest.
    
    Parameters:
    - endophenotype_corr_models: dict of DataFrames keyed by endophenotype name
    - config_paths: dict containing paths including USER_DATA/DATA
    - cohort_name: name of the cohort to locate .fam file
    - corr_var: name of the correction variable used
    - residualization_dir_endophenotype_config: path where output should be stored
    - normalize: str boolean to normalize or not the endophenotype ('True' or 'False')
    """

    # Concatenate all endophenotype residuals into a single DataFrame
    result_all_endophenotype = pd.concat(endophenotype_corr_models, axis=1, keys=endophenotype_corr_models.keys())

    # Prepare dataframe to MOSTest input format
    result_all_endophenotype.index.name = 'IID'
    result_all_endophenotype.reset_index(drop=False, inplace=True)
    result_all_endophenotype['FID'] = result_all_endophenotype['IID']
    result_all_endophenotype = result_all_endophenotype[['IID', 'FID'] +
                                                         [col for col in result_all_endophenotype.columns if col not in ['IID', 'FID']]]

    # Align the residualized endophenotypes IDs with the .fam file
    fam_path = glob.glob(os.path.join(config_paths['USER_DATA']['DATA'], 'plink_extracted', cohort_name, 'chr1_imputed*.fam'))[0]
    fam_file = pd.read_csv(fam_path, sep=' ', header=None)
    
    result_all_endophenotype = align_ids_with_fam(result_all_endophenotype, fam_file)

    # Write output
    outdir = os.path.join(residualization_dir_endophenotype_config, corr_var)
    os.makedirs(outdir, exist_ok=True)
    result_all_endophenotype.drop(columns=['FID'], inplace=True)

    if normalize == 'True':
        result_all_endophenotype.to_csv(os.path.join(outdir, 'residualized_phenotypes.txt'), index=False, sep='\t')
        pd.DataFrame(result_all_endophenotype.index).to_csv(os.path.join(outdir, 'residualized_index.txt'), index=False, sep='\t')
    else:
        result_all_endophenotype.to_csv(os.path.join(outdir, 'residualized_phenotypes_untransformed.txt'), index=False, sep='\t')
        pd.DataFrame(result_all_endophenotype.index).to_csv(os.path.join(outdir, 'residualized_index_untransformed.txt'), index=False, sep='\t')

########################################################################################################################

def main():
    # Select the config log id to load to conduct the analysis
    parser = argparse.ArgumentParser(description='Config log to load')
    parser.add_argument('--config_log', type=str, required=True, help='config log id to run')
    parser.add_argument('--association', type=str, required=True, help="are the endophenotypes previously associated with a phenotype ?")
    parser.add_argument('--normalize', type=str, required=True, default='True', help="normalize the endophenotypes before residualization ?")
    args = parser.parse_args()

    # Load config path file
    config_paths = configparser.ConfigParser()
    config_paths.read('config_paths.ini')

    config_param_path = os.path.join(config_paths['USER_DATA']['CONFIG_LOGS'], args.config_log)

    # Load config parameters file
    with open(os.path.join(config_param_path, 'config_parameters.yml'), 'r') as file:
        config_parameters = yaml.safe_load(file)
    
    # phenotypes paths
    print('Get phenotypes')
    endophenotype_name = config_parameters['IDs_selection']['endophenotype']

    # Residualization path
    residualization_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'residualization')
    os.makedirs(residualization_dir, exist_ok=True)

    # Get cohort_name
    cohort_name = config_parameters['IDs_selection']['cohort_name'] 

    config_corr_variables = config_parameters['Questionnaire_data']['matrix_assoc_endophenotypes']
    for corr_var in config_corr_variables:
        if endophenotype_name == 'fc':
            if args.association  == 'True':
                endophenotype_config = get_corr_fc_config(config_parameters)
                covars_path = os.path.join(config_paths['USER_DATA']['RESULTS'], f'associations_FC', endophenotype_config, f'covars_{endophenotype_name}.tsv')
                covars_df = pd.read_csv(covars_path, sep='\t', index_col='participant_id')
            else:
                endophenotype_config = get_fc_config(config_parameters)
                covars_path = os.path.join(config_paths['USER_DATA']['RESULTS'], f'FC', endophenotype_config, f'covars_{endophenotype_name}.tsv')
                covars_df = pd.read_csv(covars_path, sep='\t', index_col='participant_id')

            endophenotypes_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'FC', endophenotype_config)  
            heritability_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'heritability', endophenotype_config)
            residualization_dir_endophenotype_config = os.path.join(residualization_dir, endophenotype_config)
            os.makedirs(residualization_dir_endophenotype_config, exist_ok=True)
            heritability_endophenotype_path = os.path.join(heritability_path, f'association_{endophenotype_name}_{corr_var}')
            if not os.path.exists(heritability_endophenotype_path):
                print(f'Heritability path {heritability_endophenotype_path} does not exist. Please run heritability computation first.')
                continue
            heritable_endophenotypes = pd.read_csv(os.path.join(heritability_endophenotype_path, f'heritable_{endophenotype_name}.tsv'), header=None, sep='\t')

            endophenotype_files = [endophenotype_path for endophenotype_path in glob.glob(os.path.join(endophenotypes_path, '*.phe')) if any(endophenotype in endophenotype_path for endophenotype in heritable_endophenotypes[0])]
            if args.normalize == 'True':
                merged_endophenotype = pd.concat(
                    [pd.read_csv(endophenotype_file, sep='\t', index_col='IID').drop('FID', axis=1).rename(columns={'connectivity': endophenotype_file.split('.phe')[0].split('/')[-1]}) 
                    for endophenotype_file in endophenotype_files], axis=1).apply(np.arctanh)
            else:
                merged_endophenotype = pd.concat(
                    [pd.read_csv(endophenotype_file, sep='\t', index_col='IID').drop('FID', axis=1).rename(columns={'connectivity': endophenotype_file.split('.phe')[0].split('/')[-1]}) 
                    for endophenotype_file in endophenotype_files], axis=1)
                
            formula = get_formula(covars_df)
            endophenotype_corr_models = residualize_endophenotype(merged_endophenotype, covars_df, formula)
            export_residualized_endophenotypes(endophenotype_corr_models, config_paths, cohort_name,
                                       corr_var, residualization_dir_endophenotype_config, normalize=args.normalize)
        
        elif endophenotype_name == 'morpho':
            endophenotypes_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'fs_morphometry', args.config_log)
            morpho_measures = config_parameters['Morphometry']['measures']

            for morpho_measure in morpho_measures:
                endophenotype_config = get_corr_morpho_config(config_parameters, morpho_measure)
                covars_path = os.path.join(config_paths['USER_DATA']['RESULTS'], f'associations_morpho', endophenotype_config, f'covars_{endophenotype_name}.tsv')
                covars_df = pd.read_csv(covars_path, sep='\t', index_col='participant_id')

                heritability_path = os.path.join(config_paths['USER_DATA']['RESULTS'], 'heritability', endophenotype_config)
                residualization_dir_endophenotype_config = os.path.join(residualization_dir, endophenotype_config)
                os.makedirs(residualization_dir_endophenotype_config, exist_ok=True)
                heritability_endophenotype_path = os.path.join(heritability_path, f'association_{endophenotype_name}_{corr_var}')
                if not os.path.exists(heritability_endophenotype_path):
                    print(f'Heritability path {heritability_endophenotype_path} does not exist. Please run heritability computation first.')
                    continue
                heritable_endophenotypes = pd.read_csv(os.path.join(heritability_endophenotype_path, f'heritable_{endophenotype_name}.tsv'), header=None, sep='\t')

                merged_endophenotype = pd.read_csv(os.path.join(endophenotypes_path, f'{morpho_measure}.tsv'), sep='\t', index_col='participant_id')
                merged_endophenotype = merged_endophenotype[heritable_endophenotypes[0].tolist()]
                merged_endophenotype.index.name = 'IID'
        
                formula = get_formula(covars_df)
                endophenotype_corr_models = residualize_endophenotype(merged_endophenotype, covars_df, formula)
                if args.normalize == 'True':
                    # Normalize the residualized morphometric measures with Rank-based inverse-normal transformation
                    endophenotype_corr_models = {key: pd.Series(rank_INT(residuals), index=residuals.index) for key, residuals in endophenotype_corr_models.items()}

                export_residualized_endophenotypes(endophenotype_corr_models, config_paths, cohort_name,
                                       corr_var, residualization_dir_endophenotype_config, normalize=args.normalize)

if __name__ == '__main__':
    main()   
