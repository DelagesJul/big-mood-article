import os
import glob
import pandas as pd
import numpy as np

def get_patients_with_mental_health_questionnaire(tsv_path):
    return pd.read_table(
            tsv_path, 
            index_col='participant_id'
        ).dropna(how='all').index.map(str).tolist()

def get_question_ids(question_names_by_dim, data_dict_df):
    # UNUSED
    listofdf = []
    # get question ids for questions of each dimension
    for dimension, name_list in question_names_by_dim.items():
        dimension_df = pd.DataFrame(data_dict_df[data_dict_df['Field'].isin(name_list)][['FieldID', 'Field']]).set_index('FieldID')
        listofdf.append(dimension_df)

    # Creation of a pd.Series with all questions and ids as index
    questions_df = pd.concat(listofdf)['Field']
    return questions_df

def get_items_id(item_list, data_dict_df):
    return pd.DataFrame(data_dict_df[data_dict_df['Field'].isin(item_list)][['FieldID', 'Field']]).set_index('FieldID')['Field']


def get_ses_answers(session, path, questions_df, participants) :
    '''
    Fonction pour extraire les phénotypes des sessions. Va dans les sessions, 
    concaténe tous les .tsv puis filtre pour garder ceux qui nous intéressent (
    défini par un dataframe comprenant le field des phénotypes d'intéret). 

    Parameters
    ----------
    session : int
        session from which to get answers
    path : str
        path to questionnaire answers folder
    questions_df : pandas.Series
        Series with relevant question name as values ans question ids as index
    participants : list of str
        list of relevant participants

    Returns
    -------
    session_answers : pandas.DataFrame
        Dataframe with question answers for each participants. participants ids as row and question names as columns

    Example :
        >>> get_ses([0], root, var_df, participants)
        
        processing session 0
        Out[46]:
                         When symbol digit substitution test completed  ...  Age at recruitment
          participant_id                                                ...                    
          6024941                                                  NaN  ...                 NaN
          6024959                                                  NaN  ...                 NaN
          1000016                                  2014-11-27T09:30:26  ...                51.0
          1000021                                                  NaN  ...                46.0
          1000033                                  2015-02-11T09:54:55  ...                69.0
                                                             ...  ...                 ...
          6024890                                                  NaN  ...                47.0
          6024906                                                  NaN  ...                60.0
          6024912                                                  NaN  ...                53.0
          6024923                                                  NaN  ...                52.0
          6024930                                                  NaN  ...                45.0
          
          [502411 rows x 223 columns]

    @author : Nathan Neu, adapted by Ulysse Boureau

    '''
    print('processing session ' + str(session))
    # get questionnaire answer files of session `ses`
    session_files = glob.glob(os.path.join(path, 'ses-%s/*'%session))

    list_of_answer_df = []
    # for each file, extract answers of specified questions and for specified participants
    for file_name in session_files :
        file = pd.read_table(file_name, index_col = 'participant_id',
                                        dtype = {'participant_id' : str})
        # filter questions to select specified questions only
        relevant_columns = [col for col in file.columns if col in questions_df.index.tolist()]
        # get relevant questions for relevant participants
        list_of_answer_df.append(file[relevant_columns].loc[participants]) #.loc[map(int,participants)]
    session_answers = pd.concat(list_of_answer_df, axis = 'columns') #TODO: replace by merge to deal with multiple columns having the same name
    session_answers.rename(columns=questions_df.to_dict(), inplace=True)

    return session_answers


def concatenate_sessions(sessions,dict_ses):
    # Ses-2 df used as a base to merge all the sessions
    answers_df = dict_ses['ses-2'].copy()

    # Concatenation to have variables from all the session
    list_of_df = [answers_df]
    for session in sessions:
        ses_df = dict_ses[f'ses-{session}']
        list_of_df.append(ses_df[list(set(ses_df.columns) - set(dict_ses['ses-2'].columns))])
        
    answers_df = pd.concat(list_of_df, axis='columns')

    # Replace NaN with value of other session (ordered by closesness of the 
    # session 2)
    closeness_order = [1, 0, 3]
    for question in answers_df.columns:
        for num in closeness_order:
            if question in dict_ses['ses-%s' % num].columns:
                answers_df[question].fillna(dict_ses['ses-%s' % num][question], inplace=True)
    
    return answers_df


def extract_raw_data(questionnaires_paths, participants_list, questions_df):

    sessions = [0, 1, 2, 3]
    answers_by_session = {}
    for session in sessions:
        answers_by_session[f"ses-{session}"] = get_ses_answers(session, questionnaires_paths, questions_df, participants_list)
        # session_questions = datadict.loc[datadict[datadict['FieldID'].isin(session_answers.columns.tolist())].index[0]].at['Field']
    
    answers_df = concatenate_sessions(sessions, answers_by_session)
    
    return answers_df
