import os
import pandas as pd
import numpy as np
import yaml
import configparser

import plotly
import plotly.graph_objects as go
import plotly.figure_factory as ff
import plotly.express as px

import seaborn as sns
import matplotlib.pyplot as plt

COLORS = sns.color_palette()[:3] + [sns.color_palette('dark')[3]]#[sns.color_palette('dark')[3]] #Blue, Orange, Green, Purple

def get_subgroups_scores(scores, diagnostics, case_col):
    control_ids = diagnostics[(diagnostics==0.0).all(axis=1)].index
    result = {'Controls' : scores[scores.index.isin(control_ids)].tolist()}
    for diagnostic in case_col:
        positive_diagnostic = diagnostics[diagnostics[diagnostic]==1.0].index
        result[diagnostic] = scores[scores.index.isin(positive_diagnostic)].tolist()
    return result

def categorize_subjects(diagnostic_bip, diagnostic_dep, diagnostic_man):
    categories = pd.Series('Controls',index=diagnostic_bip.index, name='Diagnostic')
    # The order matters :
    categories[(diagnostic_dep==1.0).any(axis=1)] = 'Depressive diagnostic' # Will only include patients that are depressive and not maniac nor bipolar
    categories[(diagnostic_man==1.0).any(axis=1)] = 'Maniac diagnostic' # Will include patients that are also depressive but not bipolar
    categories[(diagnostic_bip==1.0).any(axis=1)] = 'Bipolar diagnostic' # Will include patients that are also depressive and maniac
    return categories

def print_distribution_function_pyplot(scores_by_group, score_name, output_path):
    fig = ff.create_distplot(
        hist_data=list(scores_by_group.values()),
        group_labels=list(scores_by_group.keys()),
        bin_size=.08,
        curve_type='kde',
        histnorm='probability',
        show_hist=True)
    fig.update_layout(
        title_text=f'Latent {score_name} score distribution for individuals in each diagnose group and controls', # title of plot
        xaxis_title_text='Latent Score', # xaxis label
        yaxis_title_text='Percent', # yaxis label
        bargap=0.1, # gap between bars of adjacent location coordinates
        bargroupgap=0.1, # gap between bars of the same location coordinates
        #color_discrete_sequence=px.colors.sequential.Plasma_r
    )
    fig.write_image(os.path.join(output_path, f'{score_name}_distribution.png'))
    #plotly.offline.plot(fig, filename=os.path.join(output_path, f'{score_name}_distribution.html'))
    fig.show()

# def print_histogram(scores_by_group):
#     fig = go.Figure()
#     for key, value in scores_by_group.items():
#         fig.add_trace(go.Histogram(
#             x=value,
#             histnorm='percent',
#             name=key,
#             nbinsx=25,
#         ))
    
#     fig.update_layout(
#         title_text='Latent score distribution for individuals in each diagnose group and controls', # title of plot
#         xaxis_title_text='Latent Score', # xaxis label
#         yaxis_title_text='Percent', # yaxis label
#         bargap=0.15, # gap between bars of adjacent location coordinates
#         bargroupgap=0.01, # gap between bars of the same location coordinates
#         color_discrete_sequence=px.colors.sequential.Plasma_r
#     )

#     fig.show()

def plot_scores_scatter_pyplot(depressive_score, mania_score, diagnostic, output_path):
    #TODO:
    #   - annluer le bias sur l'ordre de superposition des points (depression cachent les contrôles)
    #   - remplacer les histogrammes par des distributions
    fig = px.scatter(
        x = depressive_score,
        y = mania_score, 
        color=diagnostic,
        opacity = 0.6,
        marginal_x='histogram',
        marginal_y='histogram',
        
    )
    fig.update_layout(
        title_text=f'IRT mania score as a function of depressive scores for all individuals according to their diagnostic', # title of plot
        xaxis_title_text='IRT Depressive score', # xaxis label
        yaxis_title_text='IRT mania score', # yaxis label
        #plot_bgcolor="rgba(0,0,0,0)",
        color_discrete_sequence=px.colors.sequential.Plasma_r
    )
    fig.update_traces(marker=dict(size=4), selector=dict(mode='markers'))

    def plotly_histograms_to_percent(fig):
        """ Modify marginal histograms from count to percent
        Args:
            fig(plotly.figure): plotly figure sns.kdeplot, common_norm=False, fill=True, bw_adjust=.7, palette=colors
            
        return plotly.figure
        """
        for i in len(fig.data):
            trace = fig.data[i]
            if type(trace) == plotly.graph_objects.Histogram:
                trace.histfunc = 'sum'
                trace.histnorm = 'percent'
                trace.nbinsx = 12
                trace.nbinsy = 12
                trace.opacity = 0.7
                trace.hovertemplate = trace.hovertemplate.replace('<br>count=%', '<br>percent=%')
        return fig

    fig = plotly_histograms_to_percent(fig)

    #plotly.offline.plot(fig, filename=os.path.join(output_path, 'scatter_plot_depressive_manic.html'))
    #fig.write_image(os.path.join(output_path, 'scatter_plot_depressive_manic.html'))
    fig.show()

def print_distribution_function_seaborn(scores_by_group, score_name, output_path, bw_adjust=2):
    groups = list(scores_by_group.keys())
    for i in range(len(groups)):
        group = groups[i]
        group_label = group + f' (n={len(scores_by_group[group])})'
        sns.distplot(scores_by_group[group], label=group_label, kde=True, hist=False, rug=False, kde_kws={'bw_adjust':bw_adjust, 'cut':0, 'gridsize':400, 'fill':True}, rug_kws={"alpha": 0.3, "linewidth": 1}) #, palette=COLORS[i])

    plt.xlabel(score_name.replace('_', ' ') + ' score')
    plt.title(score_name.replace('_', ' ') + ' distribution for each type of diagnostic')
    plt.legend()
    plt.savefig(os.path.join(output_path, f'{score_name}_distribution.png'), dpi=250)
    plt.show()

def plot_scores_scatter_seaborn(score_1, score_2, diagnostic, output_path):
    data = pd.concat([score_1, score_2, diagnostic], axis=1)

    #fig = sns.jointplot(x="depression_irt_score", y="mania_irt_score",  hue='Diagnostic', edgecolor="white", data=data)
    # setup the plot with JointGrid
    g = sns.JointGrid(data=data, x=score_1.name, y=score_2.name,  hue='Diagnostic', height=8, ratio=2, xlim=[-0.01,1.01], ylim=[-0.01,1.01])
    # add scatter plot
    g.plot_joint(sns.scatterplot, s=25, marker="x", palette=COLORS)
    # add marginal density plot layer
    g.plot_marginals(sns.kdeplot, common_norm=False, fill=True, bw_adjust=1, palette=COLORS)
    g.set_axis_labels(score_1.name.replace('_',' '), score_2.name.replace('_',' '))
    plt.savefig(os.path.join(output_path, f'scatter_plot_{score_1.name}_{score_2.name}.png'), dpi=250)

def main():
    print('Import parameters and data')
    # Get analysis parameters
    with open('config_parameters.yml', 'r') as file :
        config_parameters = yaml.safe_load(file)
        config_questionnaire_data = config_parameters["Questionnaire_data"]

    # Get configuration paths
    config_paths = configparser.ConfigParser() 
    config_paths.read('config_paths.ini')
    questionnaire_data_path = os.path.join(config_paths['USER_DATA']['DATA'],'questionnaire_data')
    scores_path = os.path.join(config_paths['USER_DATA']['RESULTS'],'symptom_scores')
    output_figures_path = os.path.join(config_paths['USER_DATA']['RESULTS'],'intermediate_figures')

    os.makedirs(output_figures_path, exist_ok = True)

    # Import scores
    #irt_scores_bip = pd.read_csv(os.path.join(scores_path, "irt_scores_bipolar.tsv"), sep='\t', index_col='participant_id')['bipolar_irt_score']
    irt_scores_dep = pd.read_csv(os.path.join(scores_path, "irt_scores_depression.tsv"), sep='\t', index_col='participant_id')['depression_irt_score']
    irt_scores_man = pd.read_csv(os.path.join(scores_path, "irt_scores_mania.tsv"), sep='\t', index_col='participant_id')['mania_irt_score']
    sum_scores_bip = pd.read_csv(os.path.join(scores_path, "sum_scores_bipolar.tsv"), sep='\t', index_col='participant_id')['bipolar_sum_score']
    sum_scores_dep = pd.read_csv(os.path.join(scores_path, "sum_scores_depression.tsv"), sep='\t', index_col='participant_id')['depression_sum_score']
    sum_scores_man = pd.read_csv(os.path.join(scores_path, "sum_scores_mania.tsv"), sep='\t', index_col='participant_id')['mania_sum_score']

    # Import medical diagnostics
    diagnostics = pd.read_csv(os.path.join(questionnaire_data_path, 'diagnostics.tsv'), sep='\t', index_col='participant_id')
    bipolar_diagnostics = ['Online follow-up bipolar status', 'Medical record bipolar disorder status', 'Self-reported manic or bipolar disorder status']
    depressive_diagnotics = ['Online follow-up depressive status', 'Self-reported depressive disorder status', 'Medical record depressive disorder status']
    maniac_diagnostic = ['Online follow-up manic status', 'Self-reported manic or bipolar disorder status', 'Medical record manic disorder status']
    diagnostic_bip = diagnostics[bipolar_diagnostics]
    diagnostic_dep = diagnostics[depressive_diagnotics]
    diagnostic_man = diagnostics[maniac_diagnostic]

    # Plot distributions of each type of diagnostic
    #print_distribution_function(get_subgroups_scores(patients_scores_bip, diagnostic_bip), 'bipolar', output_figures_path)
    print_distribution_function_seaborn(get_subgroups_scores(irt_scores_dep,  diagnostics, depressive_diagnotics), 'depression_irt', output_figures_path, bw_adjust=1.2)
    print_distribution_function_seaborn(get_subgroups_scores(irt_scores_man, diagnostics, diagnostic_man), 'mania_irt', output_figures_path, bw_adjust=1.2)
    print_distribution_function_seaborn(get_subgroups_scores(sum_scores_dep,  diagnostics, depressive_diagnotics), 'depression_sum', output_figures_path,bw_adjust=2.2)
    print_distribution_function_seaborn(get_subgroups_scores(sum_scores_man, diagnostics, diagnostic_man), 'mania_sum', output_figures_path, bw_adjust=2.2)

    # Plot the distribution of each mood disorder type on the 1D score
    cases_status = categorize_subjects(diagnostic_bip, diagnostic_dep, diagnostic_man).loc[sum_scores_bip.index]
    #TODO:cahnger les couleurs
    #print_distribution_function(get_subgroups_scores(patients_scores_bip, pd.get_dummies(cases_status).drop('Controls',axis=1)), 'Mood disorder', output_figures_path)
    print(np.unique(cases_status, return_counts=True))
    # Scatter plot 2 scores and diagnotics
    plot_scores_scatter_seaborn(irt_scores_dep, irt_scores_man, cases_status, output_figures_path)
    plot_scores_scatter_seaborn(sum_scores_dep, sum_scores_man, cases_status, output_figures_path)
    plot_scores_scatter_seaborn(irt_scores_dep, sum_scores_dep, cases_status, output_figures_path)
    plot_scores_scatter_seaborn(irt_scores_man, sum_scores_man, cases_status, output_figures_path)


if __name__ == '__main__':
    main()