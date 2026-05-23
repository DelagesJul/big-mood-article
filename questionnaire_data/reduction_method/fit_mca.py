import os
import sys
import yaml
import configparser
import argparse
import pandas as pd
import pickle
import sys
from prince import MCA
sys.path.append('.')

from questionnaire_data.reduction_method.mca_viz import cumul_scree_plot, scree_plot, build_mca_rows_diag_projection_plot, build_mca_col_projection_plot
from questionnaire_data.reduction_method.mca_utils import get_dummies_df, build_mca_eigenvalues_summary
from questionnaire_data.preprocess_functions import get_categorical_column_subnames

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
        config_questionnaire_data = config_parameters['Questionnaire_data']

    questionnaire_data_path = os.path.join(config_paths['USER_DATA']['DATA'],'questionnaire_data')
    metadata_dir = os.path.join(config_paths['USER_DATA']['CODE_ROOT'], 'questionnaire_data','metadata')

    # Build a dir for the results of symptom scores
    mca_dir = os.path.join(config_paths['USER_DATA']['RESULTS'], 'mca')
    os.makedirs(mca_dir, exist_ok=True)

    # Get metadata files
    data_dict_df = pd.read_csv(
        os.path.join(metadata_dir,'Data_Dictionary_Showcase.tsv'),
        sep = "\t",
        dtype = {"FieldID": str}
    )

    codings_df = pd.read_csv(os.path.join(metadata_dir, "Codings.tsv"), index_col = "Coding", sep='\t')

    # Load mental health diagnostics sources df
    diagnostics = pd.read_csv(os.path.join(questionnaire_data_path, 'diagnostics.tsv'), sep='\t', index_col='participant_id')

    # Load the clean answers df
    answers_cleaned = pd.read_csv(os.path.join(questionnaire_data_path,'questionnaires_answers_cleaned.tsv'), sep='\t', index_col='participant_id')

    # Load the list of questionnaires items
    questionnaires = config_parameters['Questionnaire_data']['questionnaire_cols']

    # Get the items real name (w/ sub-item)
    cidi_sf_cols = get_categorical_column_subnames(questionnaires['CIDI-SF'], data_dict_df, codings_df)
    phq_9_cols = get_categorical_column_subnames(questionnaires['PHQ-9'], data_dict_df, codings_df)
    bespoke_cols = get_categorical_column_subnames(questionnaires['Bespoke'], data_dict_df, codings_df)
    bespoke_cols.remove("Manifestations of mania or irritability - Prefer not to answer")

    questionnaire_groups = {
        'CIDI_SF_BESPOKE' : {
            'mania_bespoke' : bespoke_cols,
            'depression_cidi_sf' : cidi_sf_cols,
        },
        'CIDI_SF_PHQ_9_BESPOKE' : {
            'mania_bespoke' : bespoke_cols,
            'depression_cidi_sf' : cidi_sf_cols,
            'depression_phq_9' : phq_9_cols,
        }
    }

    # Loop over the selected questionnaires 
    for questionnaire_group in questionnaire_groups.keys():
        mca_group_dir = os.path.join(mca_dir, questionnaire_group)
        os.makedirs(mca_group_dir, exist_ok=True)
        
        questionnaire_dict = questionnaire_groups[questionnaire_group]
        items_list_flatten = sum(list(questionnaire_dict.values()), [])
        # Select only the items of selected questionnaires
        answers_filtered = answers_cleaned[items_list_flatten]
        # Create dummies sub_column for each questionnaire item
        dummies_df, k, j = get_dummies_df(answers_filtered)

        mca = MCA(
            n_components=j,
            n_iter=5,
            copy=True,
            check_input=True,
            engine='sklearn',
            random_state=42,
            one_hot=False
        )

        print('MCA Fitting')
        mca_fitted = mca.fit(dummies_df)

        # Save MCA object to a file
        with open(os.path.join(mca_group_dir, 'mca_model.pkl'), 'wb') as f:
            pickle.dump(mca_fitted, f)

        # Build a dir for the results of symptom scores
        symptom_scores_dir = os.path.join(config_paths['USER_DATA']['RESULTS'],'symptom_scores')
        os.makedirs(symptom_scores_dir, exist_ok=True)
        
        # Save tge row coordinates for PC 1 & 2 of MCA
        row_coord_df = mca.row_coordinates(dummies_df)
        row_coord_df.rename(columns={0: 'mca_pc_1', 1: 'mca_pc_2'}, inplace=True)
        row_coord_df.iloc[:,0].to_csv(os.path.join(symptom_scores_dir, f'{questionnaire_group}_mca_pc_1.tsv'), sep='\t')
        row_coord_df.iloc[:,1].to_csv(os.path.join(symptom_scores_dir, f'{questionnaire_group}_mca_pc_2.tsv'), sep='\t')

        print('Save Summary')
        # Save summary statistics of fitted MCA
        mca_summary_dir = os.path.join(mca_group_dir, 'summary')
        if not os.path.exists(mca_summary_dir):
            os.mkdir(mca_summary_dir)

        N_COMP = 10

        mca_eigenvalues_summary, inertia_explained_grncr = build_mca_eigenvalues_summary(mca, k, j, n_comp = N_COMP)
        mca_eigenvalues_summary.to_csv(os.path.join(mca_summary_dir, 'mca_summary.tsv'), sep='\t')
        mca_exp_var = mca_eigenvalues_summary['% of variance Greenacre'].to_list()
        mca_exp_var = [float(p.strip('%')) for p in mca_exp_var]

        mca.column_contributions_.applymap(lambda x: '{:.0%}'.format(x)).iloc[:,:N_COMP].to_csv(os.path.join(mca_summary_dir, 'mca_col_contrib.tsv'), sep='\t')
        mca.column_cosine_similarities(dummies_df).applymap(lambda x: '{:.0%}'.format(x)).iloc[:,:N_COMP].to_csv(os.path.join(mca_summary_dir, 'mca_col_cos.tsv'), sep='\t')

        cumul_scree_plot(mca_exp_var, 'MCA mood', save=True, outdir=mca_summary_dir)
        scree_plot(mca_exp_var, 'MCA mood', save=True, outdir=mca_summary_dir)

        print('Build Visualizations')
        # Mkdir visualizations for rows and colmuns projections
        mca_plot_dir = os.path.join(mca_group_dir, 'visualizations')
        os.makedirs(mca_plot_dir, exist_ok=True)
        
        row_plot_dir = os.path.join(mca_plot_dir, 'row_projections')
        os.makedirs(row_plot_dir, exist_ok=True)
        build_mca_rows_diag_projection_plot(mca, diagnostics, dummies_df, inertia_explained_grncr, row_plot_dir, n_comp2keep=4)

        col_plot_dir = os.path.join(mca_plot_dir, 'column_projections')
        os.makedirs(col_plot_dir, exist_ok=True)

        build_mca_col_projection_plot(mca, dummies_df, questionnaire_dict, inertia_explained_grncr, col_plot_dir)

    
