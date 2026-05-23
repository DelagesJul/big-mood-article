import pandas as pd

def clear_answers(answers_df):
    # may be useless
    depression_essentials = ['Ever had prolonged feelings of sadness or depression', 'Ever had prolonged loss of interest in normal activities']
    mania_essentials = ['Ever had period of mania / excitability', 'Ever had period extreme irritability']
    return answers_df.dropna(subset=depression_essentials, how='all').dropna(subset=mania_essentials, how='all')

def get_question_coding_from_field(field, codings_df, data_dict_df):
    return codings_df.loc[data_dict_df[data_dict_df['Field']==field]['Coding']]

def get_question_field_and_coding_from_id(id, codings_df, data_dict_df):
    field = data_dict_df['Field'][data_dict_df['FieldId']==id]
    return field, get_question_coding_from_field(field, codings_df, data_dict_df)

def get_categorical_question_items(column_name, data_dict_df, codings_df):
    column_codings = get_columns_codings([column_name], data_dict_df)
    codings = codings_df.loc[column_codings['Coding'].loc[column_name]]
    return codings["Meaning"].tolist()

def get_columns_codings(columns, data_dict_df):
    return data_dict_df[data_dict_df['Field'].isin(columns)][['Field','Coding']].set_index('Field')

###### split categorical columns

def get_categorical_columns(column_list, data_dict_df):
    categorical_cols = data_dict_df[data_dict_df['Field'].isin(column_list)*(data_dict_df['ValueType']=='Categorical multiple')]
    return categorical_cols['Field'].tolist()
    #return dataframe.columns[dataframe.iloc[0].str.contains(',')==True]

def get_categorical_column_subnames(column_names, data_dict_df, codings_df):
    categorical_columns = get_categorical_columns(column_names, data_dict_df)
    newcols = [col for col in column_names if col not in categorical_columns] # Non categorical columns
    for col in categorical_columns:
        column_items = get_categorical_question_items(col, data_dict_df, codings_df)
        col_splitted = [col + ' - ' + item for item in column_items]
        newcols.extend(col_splitted)
    return newcols

def split_cell_on_values(cell,values):
    return pd.Series([float(item in cell) for item in values])

def split_categorical_columns(dataframe, codings_df, data_dict_df, diagnostic_cols):
    new_dataframe = dataframe.copy()
    categorical_columns = get_categorical_columns(new_dataframe, data_dict_df)
    categorical_columns = [col for col in categorical_columns if col not in diagnostic_cols]
    columns_codings = get_columns_codings(categorical_columns, data_dict_df)

    new_cols_df = []
    for column in categorical_columns:
        codings = codings_df.loc[columns_codings['Coding'].loc[column]]
        codings = codings[codings.Value.astype(float).isin([-121, -818, -1, -3])==False] # Drop "I don't know", "Prefer not to answer"
        new_columns = [column + ' - ' + meaning for meaning in codings["Meaning"]]
        new_cols_df.append(
            new_dataframe[column]\
                .str.split(',')\
                .apply(lambda x: split_cell_on_values(x, codings['Value']))\
                .set_axis(new_columns, axis=1)
        )
    return pd.concat([new_dataframe.drop(columns=categorical_columns)]+new_cols_df,axis=1)

def clean_answer_df(preprocessed_answers, questionnaires, data_dict_df, codings_df):
    X = preprocessed_answers.copy()
    for questionnaire in questionnaires.keys():
        questionnaire_raw_cols = questionnaires[questionnaire]
        questionnaire_cols = get_categorical_column_subnames(questionnaire_raw_cols, data_dict_df, codings_df)
        if 'Manifestations of mania or irritability - Prefer not to answer' in questionnaire_cols:
            questionnaire_cols.remove('Manifestations of mania or irritability - Prefer not to answer')
        non_empty_index = X[questionnaire_cols].dropna(how='all').index
        X[questionnaire_cols] = X[questionnaire_cols]\
            .loc[non_empty_index]\
            .fillna(0)\
            .replace([-121.0, -818.0],value=0)\
            .astype(int)
    # Steps :
    # keep bipolar_columns only
    # take the individuals that have at least one answer in each category of columns
    # replace NaNs by 0
    # replace 'I don't know' and 'Prefer not to answer' answers by 0
    # define dtype as int
    
    return X

##### Get all disorder status

## From medical records, medication and self-assesment

def get_drug_use(dataframe,drug_codes):
    def scan_cell(cell):
        return float(set(cell.split(',')).isdisjoint(drug_codes)==False)
    return dataframe['Treatment/medication code'].apply(scan_cell)

## Compute psychiatric status from questionnaire

def compute_depressive_status_online_f(row):
    if row['Ever had prolonged feelings of sadness or depression']==1.0 or row['Ever had prolonged loss of interest in normal activities']==1.0:
        if row['Fraction of day affected during worst episode of depression']>=3:
            if row['Frequency of depressed days during worst episode of depression']>=2:
                if row['Impact on normal roles during worst period of depression']>=2:
                    symptoms = [
                        'Ever had prolonged feelings of sadness or depression',
                        'Ever had prolonged loss of interest in normal activities',
                        'Feelings of tiredness during worst episode of depression',
                        'Did your sleep change?',
                        'Difficulty concentrating during worst depression',
                        'Feelings of worthlessness during worst period of depression',
                        'Thoughts of death during worst depression'
                    ]
                    nb_symptoms = sum(row[symptoms]==1)
                    if row['Weight change during worst episode of depression'] in [1,2,3]:
                        nb_symptoms += 1
                    if nb_symptoms >= 5:
                        return 1.0
    return 0.0

def compute_manic_status_online_f(row):
    if row['Ever had period of mania / excitability']==1 or row['Ever had period extreme irritability']==1:
        symptoms = [
            'Ever had period of mania / excitability',
            'Manifestations of mania or irritability - I was more talkative than usual',
            'Manifestations of mania or irritability - I was more restless than usual',
            'Manifestations of mania or irritability - My thoughts were racing',
            'Manifestations of mania or irritability - I needed less sleep than usual',
            'Manifestations of mania or irritability - I was more creative or had more ideas than usual',
            'Manifestations of mania or irritability - I was easily distracted',
            'Manifestations of mania or irritability - I was more confident than usual',
            'Manifestations of mania or irritability - I was more active than usual'
        ]
        nb_symptoms = sum(row[symptoms]==1)
        if nb_symptoms >= 4:
            if row['Longest period of mania or irritability']==3:
                return 1.0
    return 0.0

def compute_bipolar_status_online_f(row):
    if compute_manic_status_online_f(row)==1 and compute_depressive_status_online_f(row)==1:
        return 1.0
    return 0.0

def get_computed_manic_status(dataframe):
    return dataframe.apply(compute_manic_status_online_f, axis=1)

def get_computed_depressive_status(dataframe):
    return dataframe.apply(compute_depressive_status_online_f, axis=1)

def get_computed_bipolar_status(dataframe):
    return dataframe.apply(compute_bipolar_status_online_f, axis=1)

def compute_manic_status(dataframe):
    status_df = pd.DataFrame()
    status_df['bespoke_maniac'] = get_computed_manic_status(dataframe)
    return status_df

def compute_depressive_status(dataframe, drug_codes_df=None):
    status_df = pd.DataFrame()
    status_df['CIDI_SF_depression'] = get_computed_depressive_status(dataframe)    
    if drug_codes_df is not None:
        status_df['Medication associated with depressive disorder status'] = get_drug_use(
            dataframe,
            drug_codes_df[drug_codes_df['Treatment']=='Anti-depressor']['Code in UKB'].values
        )
    return status_df

def compute_bipolar_status(dataframe, drug_codes_df=None):
    status_df = pd.DataFrame()
    status_df['CIDI_SF_bipolar'] = get_computed_bipolar_status(dataframe)    
    if drug_codes_df is not None:
        status_df['Medication associated with bipolar disorder status'] = get_drug_use(
            dataframe,
            drug_codes_df[drug_codes_df['Treatment']=='Lithium'].index.values
        )
    return status_df

def get_icd_codes(dataframe, config_parameters):
    status_df = pd.DataFrame()

    icd_codes = config_parameters['Questionnaire_data']['icd_10']
    for icd_code in icd_codes:
        icd_df = pd.Series(0, index=dataframe.index)
        for sub_icd in icd_code[1]:
            icd_df = icd_df + dataframe['Diagnoses - ICD10'].str.contains(sub_icd).astype(float)
        status_df[icd_code[0]] = icd_df.apply(lambda x: 0.0 if x == 0.0 else 1.0)
    return status_df

def get_self_reported_MHQ(dataframe, config_parameters):
    status_df = pd.DataFrame()
    MH_problems = config_parameters['Questionnaire_data']['self_reported_MHQ']
    
    for MH_problem in MH_problems:
        status_df[MH_problem[0]] = dataframe['Mental health problems ever diagnosed by a professional'].str.contains(MH_problem[1]).astype(float)
    return status_df

def get_self_reported_AC(dataframe, config_parameters):
    status_df = pd.DataFrame()
    MH_problems = config_parameters['Questionnaire_data']['self_reported_AC']
    
    for MH_problem in MH_problems:
        status_df[MH_problem[0]] = dataframe['Non-cancer illness code, self-reported'].str.contains(MH_problem[1]).astype(float)
    return status_df

def preprocess_data(raw_answers_df, diagnostic_cols, codings_df, data_dict_df, drug_codes_df=None):
    print("Remove missing answers")
    answers_cleaned = clear_answers(raw_answers_df)

    print("Split categorical columns")
    splitted_answers_df = split_categorical_columns(answers_cleaned, codings_df, data_dict_df, diagnostic_cols)
    return splitted_answers_df 

def get_diagnostics(preprocessed_answers_df, config_parameters):
    print("Get mood disorder status")
    mental_health_diagnostics = pd.concat([
        preprocessed_answers_df['participant_id'],
        compute_manic_status(preprocessed_answers_df),
        compute_depressive_status(preprocessed_answers_df), # problem with the computation of patients detected through medication 
        compute_bipolar_status(preprocessed_answers_df),
        get_icd_codes(preprocessed_answers_df, config_parameters),
        get_self_reported_MHQ(preprocessed_answers_df, config_parameters),
        get_self_reported_AC(preprocessed_answers_df, config_parameters)
    ], axis=1).reset_index(drop=True)

    mental_health_diagnostics[mental_health_diagnostics.index.isin(preprocessed_answers_df.index)]
    return mental_health_diagnostics