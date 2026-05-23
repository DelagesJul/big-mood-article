import numpy as np
import pandas as pd

"""
MCA utility functions
"""

def benzecri_eig_vals(eig_vals, K):
    """
    Apply Benzecrí correction to the original MCA eigenvalues.
    
    Parameters:
    eig_vals (array-like): Array of eigenvalues.
    K (int): Number of categories per variable in MCA.
    
    Returns:
    np.array: Array of corrected eigenvalues.
    """
    c_evals = []
    for eig_val in eig_vals:
        if eig_val > (1 / K):
            c_eig_val = (K / (K - 1) * (eig_val - 1 / K))**2
            c_evals.append(float(c_eig_val))
        else:
            c_evals.append(0)
    return np.array(c_evals)

def inertia_explained(eig_vals):
    """
    Calculate the proportion of variance explained by each eigenvalue.
    
    Parameters:
    eig_vals (array-like): Array of eigenvalues.
    
    Returns:
    list: List of proportions of variance explained by each eigenvalue.
    """
    total_inertia = sum(eig_vals)
    return [(eig_val / total_inertia) for eig_val in sorted(eig_vals, reverse=True)]

def inertia_explained_greenacre(eig_vals, c_eig_vals, K, J):
    """
    Calculate the proportion of variance explained by each corrected eigenvalue using Greenacre's method.
    
    Parameters:
    eig_vals (array-like): Array of original eigenvalues.
    c_eig_vals (array-like): Array of corrected eigenvalues.
    K (int): Number of categories per variable in MCA.
    J (int): Total number of variables after dummy coding.
    
    Returns:
    list: List of proportions of variance explained by each corrected eigenvalue.
    """
    correction = (K / (K - 1)) * (sum(eig_vals**2) - (J - K) / (K**2))
    return [(c_eig_val / correction) for c_eig_val in sorted(c_eig_vals, reverse=True)]

def merge_columns(row, columns, replace_string):
    """
    Merge specified columns for a row into a single string with '&' separating non-zero values.
    
    Parameters:
    row (pd.Series): A row from a DataFrame.
    columns (list): List of columns to merge.
    
    Returns:
    str: Merged string of column values or 'Other' if all values are zero.
    """
    result = [col for col in columns if row[col] == 1]
    return ' & '.join(result) if result else replace_string

def merge_same_diag(df, regex_pattern, new_column_name):
    """
    Merge columns matching the regex pattern into a new column, then drop the original columns.
    
    Parameters:
    df (pd.DataFrame): The DataFrame to operate on.
    regex_pattern (str): The regex pattern to match columns for merging.
    new_column_name (str): The name of the new column.
    
    Returns:
    pd.DataFrame: The DataFrame with merged column and dropped original columns.
    """
    matching_cols = df.filter(regex=regex_pattern).columns
    if len(matching_cols) > 1:
        df[new_column_name] = df[matching_cols].max(axis=1)
        df = df.drop(columns=matching_cols)
    return df

def get_dummies_df(df):
    """
    Create dummy columns for each item in the questionnaire and return the dummy DataFrame along with its dimensions.
    
    Parameters:
    df (pd.DataFrame): The original DataFrame.
    
    Returns:
    tuple: Tuple containing the dummy DataFrame, the number of original columns, and the number of dummy columns.
    """
    dummies_df = pd.get_dummies(df, columns=df.columns)
    k = len(df.columns)
    j = len(dummies_df.columns)
    return dummies_df, k, j

def to_percentage(inertia_explained, percentage=False):
    """
    Convert a list of inertia values to a percentage format.
    
    Parameters:
    inertia_explained (list): List of inertia values.
    
    Returns:
    list: List of inertia values in percentage format.
    """
    if percentage:
        return [f'{i:.2f}%' for i in inertia_explained]
    else:
        return [f'{i * 100:.2f}%' for i in inertia_explained] 

def build_mca_eigenvalues_summary(mca, k, j, n_comp):
    """
    Build a summary DataFrame of MCA eigenvalues and their explained variance.
    
    Parameters:
    mca (object): MCA object containing eigenvalues.
    k (int): Number of categories per variable in MCA.
    j (int): Total number of variables after dummy coding.
    n_comp (int): Number of components to include in the summary.
    
    Returns:
    pd.DataFrame: DataFrame summarizing eigenvalues and explained variance.
    """
    eval = mca.eigenvalues_
    eval_benzecri = benzecri_eig_vals(eval, K=k)

    inertia_explained_normal = inertia_explained(eval)[:n_comp]
    inertia_explained_grncr = inertia_explained_greenacre(eval, eval_benzecri, k, j)[:n_comp]

    eval = eval[:n_comp]
    eval_benzecri = eval_benzecri[:n_comp]

    mca_eigenvalues_summary = pd.DataFrame()
    mca_eigenvalues_summary['Eigenvalues'] = np.round(eval, 3)
    mca_eigenvalues_summary['% of variance'] = to_percentage(inertia_explained_normal)
    mca_eigenvalues_summary['% of variance cumulated'] = to_percentage(np.cumsum(inertia_explained_normal))
    mca_eigenvalues_summary['Eigenvalues Benzecrí'] = np.round(eval_benzecri, 3)
    mca_eigenvalues_summary['% of variance Greenacre'] = to_percentage(inertia_explained_grncr)
    mca_eigenvalues_summary['% of variance cumulated Greenacre'] = to_percentage(np.cumsum(inertia_explained_grncr))

    mca_eigenvalues_summary.index.names = ['Factors']
    mca_eigenvalues_summary.index += 1
    return mca_eigenvalues_summary, to_percentage(inertia_explained_grncr)