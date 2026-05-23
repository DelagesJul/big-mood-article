import os
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import pandas as pd
import numpy as np
import plotly.figure_factory as ff
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import plotly.express as px
from plotly.offline import plot
import sys
sys.path.append('.')

from questionnaire_data.reduction_method.mca_utils import merge_columns, merge_same_diag

def scree_plot(var_exp, title, save=False, outdir=None):
    """
    Create a scree plot of variance explained by principal components.
    
    Parameters:
    var_exp (list): List of variance explained by each principal component.
    title (str): Title for the scree plot.
    save (bool): If True, save the plot as a file. Default is False.
    outdir (str): Directory to save the plot if save is True. Default is None.
    """
    PC_id = [*range(1, len(var_exp) + 1, 1)]
    plt.figure(figsize=(6, 4))
    plt.plot(PC_id, var_exp, 'o-', linewidth=2, color='blue')
    plt.xticks(PC_id)
    plt.title(f'Scree Plot of {title}')
    plt.xlabel('Principal components')
    plt.ylabel('Variance Explained')
    if save:
        plt.savefig(os.path.join(outdir, 'scree_plot.png'))
    else:
        plt.show()
        
def cumul_scree_plot(var_exp, title, save=False, outdir=None):
    """
    Create a cumulative scree plot of variance explained by principal components.
    
    Parameters:
    var_exp (list): List of variance explained by each principal component.
    title (str): Title for the cumulative scree plot.
    save (bool): If True, save the plot as a file. Default is False.
    outdir (str): Directory to save the plot if save is True. Default is None.
    """
    cum_var_exp = np.cumsum(var_exp)
    with plt.style.context('seaborn-whitegrid'):
        plt.figure(figsize=(6, 4))
        plt.bar(range(len(var_exp)), var_exp, alpha=0.5, align='center',
                label='Individual explained variance')
        plt.step(range(len(var_exp)), cum_var_exp, where='mid',
                label='Cumulative explained variance')
        plt.ylabel('Explained variance ratio')
        plt.xlabel('Principal components')
        plt.title(f'Cumulative Explained Variance of {title}')
        plt.legend(loc='best')
        plt.xticks(ticks=range(len(var_exp)), labels=range(1, len(var_exp) + 1))
        plt.tight_layout()
        if save:
            plt.savefig(os.path.join(outdir, 'cumul_scree_plot.png'))
        else:
            plt.show()

def plot_row_diagnostics_density(row_coord_df, inertia_explained_grncr, row_class_color_map, show_browser=True):
    """
    Plot row diagnostics density next to the scatter plot.
    Parameters:
    - row_coord_df (pandas.DataFrame): DataFrame containing row coordinates.
    - inertia_explained_grncr (list): List of two values representing the inertia explained by the reduction method components.
    - row_class_color_map (dict): Dictionary mapping row classes to colors.
    - show_browser (bool, optional): Whether to show the plot in a browser. Defaults to True.
    """
    colors = list(row_class_color_map.values())

    # Create fig1 (scatter plot)
    fig_scatter = px.scatter(row_coord_df, x=0, y=1, color=row_coord_df.index, color_discrete_map=row_class_color_map)

    # Extract unique diagnostic categories
    categories = list(row_class_color_map.keys())
    group_labels = [str(cat) for cat in categories]

    # Create fig2 (KDE plot for the x-axis distribution)
    hist_data_x = [row_coord_df[row_coord_df.index == cat][0].values for cat in categories]
    fig_density_x = ff.create_distplot(hist_data_x, group_labels, colors=colors, show_hist=False, show_rug=False)

    # Create fig3 (KDE plot for the y-axis distribution, rotated to align with y-axis)
    hist_data_y = [row_coord_df[row_coord_df.index == cat][1].values for cat in categories]
    fig_density_y = ff.create_distplot(hist_data_y, group_labels, show_hist=False, show_rug=False)

    # Create a subplot layout
    # 2 rows and 2 columns with specific row/column spans for the plots
    fig = make_subplots(
        rows=2, cols=2, 
        specs=[[{"type": "scatter"}, {"colspan": 0}], [{"type": "scatter"}, {"type": "scatter"}]], 
        row_heights=[0.3, 0.7], column_widths=[0.7, 0.3],
        shared_xaxes=True, shared_yaxes=True,
        vertical_spacing=0.05, horizontal_spacing=0.05
    )

    # Add fig2 (density plot for x-axis) in the first row, spanning 2 columns
    for trace in fig_density_x['data']:
        fig.add_trace(trace, row=1, col=1)

    # Add fig1 (scatter plot) in the second row, first column
    for trace in fig_scatter['data']:
        fig.add_trace(trace, row=2, col=1)

    # Add rotated fig3 (density plot for y-axis) in the second row, second column
    for i, trace in enumerate(fig_density_y['data']):
        # We need to swap x and y values to rotate the plot
        fig.add_trace(go.Scatter(x=trace['y'], y=trace['x'], mode='lines', marker_color=colors[i], name=trace['name']), row=2, col=2)

    # Update the layout for better appearance and to match the axes
    fig.update_layout(height=800, width=1200)  # Align density plot labels

    # Add explicit axis labels for the main plot (scatter plot)
    fig.update_xaxes(title_text=f"MCA PC1 — {inertia_explained_grncr[0]}", title_font=dict(size=25), row=2, col=1)
    fig.update_yaxes(title_text=f"MCA PC2 — {inertia_explained_grncr[1]}", title_font=dict(size=25), row=2, col=1)

    fig.update_traces(textposition='top center', showlegend=False, marker={'size': 5})
    fig.update_layout(
        legend = dict(font = dict(size = 20)),
        paper_bgcolor='rgba(0,0,0,0)',
        plot_bgcolor='rgba(0,0,0,0)',
    )

    for i in range(len(colors)):
        fig.add_trace(go.Scatter(x=[None], y=[None], mode='markers', marker=dict(color=colors[i], size=25), name=f"{categories[i]}"), row=1, col=2)
        # Update the layout to hide the axes for the empty subplot
        fig.update_xaxes(visible=False, row=1, col=2)
        fig.update_yaxes(visible=False, row=1, col=2)
    
    fig.update_xaxes(tickfont=dict(size=20), showgrid=False, showline=False)
    fig.update_yaxes(tickfont=dict(size=20), showgrid=False, showline=False)
    
    if show_browser:
        # Show the combined figure
        fig.show(renderer="browser")

def plot_row_diagnostics(
    mca,
    df,
    inertia_explained_grncr,
    row_class_labels,
    row_class_color_map,
    x_comp=0,
    y_comp=1,
    z_comp=2,
    three_dim=False,
    diag=None,
    show_browser=True,
    save_path=None,
    save_html=False,
    save_png=False
):
    """
    Plot diagnostics for row individuals in MCA analysis.
    
    Parameters:
    mca (object): MCA object containing analysis results.
    df (pd.DataFrame): DataFrame containing row data.
    row_class_labels (list): Labels for row classes.
    row_class_color_map (dict): Color map for row classes.
    diag (str): Diagnostic identifier.
    x_comp (int): X-axis component for plotting. Default is 0.
    y_comp (int): Y-axis component for plotting. Default is 1.
    z_comp (int): Z-axis component for 3D plotting. Default is 2.
    three_dim (bool): If True, create a 3D plot. Default is False.
    show_browser (bool): If True, show the plot in a web browser. Default is True.
    save_path (str): Path to save the plot if saving. Default is None.
    save_html (bool): If True, save the plot as an HTML file. Default is False.
    save_png (bool): If True, save the plot as a PNG file. Default is False.
    """
    row_coord_df = mca.row_coordinates(df)
    row_coord_df.index = row_class_labels

    str_3d = ''
    if not three_dim:
        fig = px.scatter(row_coord_df, x=x_comp, y=y_comp, color=row_coord_df.index, color_discrete_map=row_class_color_map)
        fig.update_layout(
            xaxis_title=f"Component {x_comp + 1} — {inertia_explained_grncr[x_comp]}",
            yaxis_title=f"Component {y_comp + 1} — {inertia_explained_grncr[y_comp]}",
            legend_title_text='Source of diagnostic',
            title=f'Scatter Plot of Row Individuals Projection on Components {x_comp + 1} & {y_comp + 1}'
        )
    else:
        fig = px.scatter_3d(row_coord_df, x=x_comp, y=y_comp, z=z_comp, color=row_coord_df.index, color_discrete_map=row_class_color_map)
        fig.update_layout(
            scene=dict(
                xaxis_title=f"Component {x_comp + 1} — {inertia_explained_grncr[x_comp]}",
                yaxis_title=f"Component {y_comp + 1} — {inertia_explained_grncr[y_comp]}",
                zaxis_title=f"Component {z_comp + 1} — {inertia_explained_grncr[z_comp]}"
            ),
            legend_title_text='Source of diagnostic',
            title=f'Scatter Plot of Row Individuals Projection on Components {x_comp + 1}, {y_comp + 1}, & {z_comp + 1}'
        )
        str_3d = '_3d'
    fig.update_traces(textposition='top center', showlegend=True, marker={'size': 5})
    fig.update_layout(
        legend = dict(font = dict(size = 20)),
        paper_bgcolor='rgba(0,0,0,0)',
        plot_bgcolor='rgba(0,0,0,0)',
    )
    if show_browser:
        fig.show(renderer="browser")
    if save_html:
        html_dir = os.path.join(save_path, 'html_plot')
        if not os.path.exists(html_dir):
            os.mkdir(html_dir)
        if save_path and diag:
            fig.write_html(os.path.join(html_dir, f'{diag}{str_3d}.html'))
        else:
            raise FileNotFoundError('Please specify an output path and a diagnosis name')
    if save_png:
        png_dir = os.path.join(save_path, 'png_plot')
        if not os.path.exists(png_dir):
            os.mkdir(png_dir)
        if save_path and diag:
            fig.write_image(os.path.join(png_dir, f'{diag}{str_3d}.png'))
        else:
            raise FileNotFoundError('Please specify an output path and a diagnosis name')

def build_mca_rows_diag_projection_plot(mca, diagnostics, df, inertia_explained_grncr, row_plot_dir, n_comp2keep = 4):
    #TODO Do this in a separate function
    dep_cols = ['CIDI_SF_depression', 'ICD_depression', 'MHQ_depression', 'AC_depression']
    bip_cols = ['CIDI_SF_maniac', 'CIDI_SF_bipolar', 'ICD_mania', 'ICD_bipolar', 'MHQ_bipolar', 'AC_bipolar']
    anx_cols = ['ICD_anxiety', 'MHQ_anxiety', 'AC_anxiety']
    sch_cols = ['ICD_schizophrenia', 'ICD_schizoaffective', 'MHQ_schizophrenia', 'AC_schizophrenia']
    dem_cols = ['ICD_dementia', 'AC_dementia']
    adhd_cols = ['ICD_adhd', 'MHQ_adhd']

    diag_cols = {
        'Depression' : dep_cols,
        'Bipolar' : bip_cols,
        'Anxiety' : anx_cols,
        'Schizophrenia' : sch_cols,
        'Dementia' : dem_cols,
        'ADHD' : adhd_cols
        }

    colormap = plt.get_cmap('Set3')
    # For each psychiatry condition, build the row projection
    for diag in diag_cols:
        diag_df = diagnostics[diag_cols[diag]]
        # Merge same type of diagnostics sources
        diag_df = merge_same_diag(diag_df, 'MHQ|AC', f'self_reported_{diag}')
        diag_df = merge_same_diag(diag_df, 'CIDI_SF', f'cidi_sf_{diag}')
        if diag != 'schizophrenia':
            diag_df = merge_same_diag(diag_df, 'ICD', f'icd_{diag}')
        # Build the plot for each pair of PC in range n_comp2keep
        for i in range(n_comp2keep):
            for j in range(i + 1, n_comp2keep):
                if i != j :
                    pc_dir = os.path.join(row_plot_dir, f'PC_{i+1}_{j+1}')
                    if not os.path.exists(pc_dir):
                        os.mkdir(pc_dir)
                    # Merge all columns in one with the combination of diagnostics sources
                    row_class_labels = diag_df.apply(merge_columns, axis=1, args=(diag_df.columns, f'Not {diag}'))
                    diag_count_map = {diag: f"{diag} (n={row_class_labels.value_counts().get(diag, 0)})" for diag in list(set(row_class_labels))}
                    row_class_labels_count = row_class_labels.replace(diag_count_map)
                    unique_diag = list(set(row_class_labels_count))
                    colors = [mcolors.to_hex(colormap(i)) for i in range(len(unique_diag))]
                    row_class_color_map = {string: color for string, color in zip(unique_diag, colors)}
                    row_class_color_map.update({key: '#808080' for key in row_class_color_map if f'Not {diag}' in key})
                    plot_row_diagnostics(
                        mca,
                        df,
                        inertia_explained_grncr,
                        row_class_labels_count,
                        row_class_color_map,
                        diag=diag,
                        x_comp=i,
                        y_comp=j,
                        three_dim=False,
                        show_browser=False,
                        save_path=pc_dir,
                        save_html=True,
                        save_png=True
                    )
                else:
                    pass
        plot_3d_dir = os.path.join(row_plot_dir, '3d_plot')
        if not os.path.exists(plot_3d_dir):
            os.mkdir(plot_3d_dir)
        plot_row_diagnostics(
            mca,
            df,
            inertia_explained_grncr,
            row_class_labels_count,
            row_class_color_map,
            diag=diag,
            three_dim=True,
            show_browser=False,
            save_path=plot_3d_dir,
            save_html=True,
            save_png=False
        )

def get_discrete_colors(colormap_name, num_colors):
    num_colors += 2
    colormap = plt.get_cmap(colormap_name, num_colors)
    norm = mcolors.Normalize(vmin=0, vmax=num_colors - 1)  # Adjust vmin to start slightly above 0
    colors = [mcolors.rgb2hex(colormap(norm(i))) for i in range(num_colors)]
    return colors[1:-1]

def plot_col_questionnaire(
    mca,
    df,
    inertia_explained_grncr,
    questionnaire_color_map,
    questionnaire_colors,
    x_comp=0,
    y_comp=1,
    z_comp=2,
    three_dim=False,
    show_browser=True,
    save_path=None,
    save_html=False,
    save_png=False
):
    """
    Plot projections of questionnaire dummies items on MCA components.
    
    Parameters:
    mca (object): MCA object containing analysis results.
    df (pd.DataFrame): DataFrame containing column data.
    questionnaire_color_map (dict): Color map for questionnaire items.
    questionnaire_colors (dict): Color definitions for questionnaire groups.
    x_comp (int): X-axis component for plotting. Default is 0.
    y_comp (int): Y-axis component for plotting. Default is 1.
    z_comp (int): Z-axis component for 3D plotting. Default is 2.
    three_dim (bool): If True, create a 3D plot. Default is False.
    show_browser (bool): If True, show the plot in a web browser. Default is True.
    save_path (str): Path to save the plot if saving. Default is None.
    save_html (bool): If True, save the plot as an HTML file. Default is False.
    save_png (bool): If True, save the plot as a PNG file. Default is False.
    """

    column_coord_df = mca.column_coordinates(df)

    str_3d = ''
    if not three_dim:
        fig = px.scatter(column_coord_df, x=x_comp, y=y_comp, color=column_coord_df.index, color_discrete_map=questionnaire_color_map)
        fig = fig.update_traces(showlegend=False)
        # Add custom legend
        for group, color_map in questionnaire_colors.items():
            fig.add_trace(go.Scatter(
                x=[None],
                y=[None],
                mode='markers',
                marker=dict(size=10, color=px.colors.sequential.__dict__[color_map][-2]),
                legendgroup=group,
                showlegend=True,
                name=group
            ))
        fig.update_layout(
            xaxis_title=f"Component {x_comp + 1} — {inertia_explained_grncr[x_comp]}",
            yaxis_title=f"Component {y_comp + 1} — {inertia_explained_grncr[y_comp]}",
            legend_title_text='Source of diagnostic',
            title=f'Scatter Plot of Questionnaires Sub-items Projection on Components {x_comp + 1} & {y_comp + 1}'
        )
    else:
        fig = px.scatter_3d(column_coord_df, x=x_comp, y=y_comp, z=z_comp, color=column_coord_df.index, color_discrete_map=questionnaire_color_map)
        fig.update_layout(
            scene=dict(
                xaxis_title=f"Component {x_comp + 1} — {inertia_explained_grncr[x_comp]}",
                yaxis_title=f"Component {y_comp + 1} — {inertia_explained_grncr[y_comp]}",
                zaxis_title=f"Component {z_comp + 1} — {inertia_explained_grncr[z_comp]}"
            ),
            legend_title_text='Source of diagnostic',
            title=f'Scatter Plot of Questionnaires Sub-items Projection on Components {x_comp + 1}, {y_comp + 1}, & {z_comp + 1}'
        )
        str_3d = '_3d'

    fig.update_layout(
        legend = dict(font = dict(size = 20)),
        paper_bgcolor='rgba(0,0,0,0)',
        plot_bgcolor='rgba(0,0,0,0)',
    )

    if show_browser:
        fig.show(renderer="browser")
    if save_html:
        if save_path:
            fig.write_html(os.path.join(save_path, f'questionnaire_items_projection{str_3d}.html'))
        else:
            raise FileNotFoundError('Please specify an output path')
    if save_png:
        if save_path:
            fig.write_image(os.path.join(save_path, f'questionnaire_items_projection{str_3d}.png'))
        else:
            raise FileNotFoundError('Please specify an output path')
        
def build_mca_col_projection_plot(mca, df, questionnaire_dict, inertia_explained_grncr, col_plot_dir):
    questionnaire_labels = questionnaire_dict.keys()
    colormaps = ['Reds', 'Blues', 'Greens', 'Purples']
    questionnaire_colors = {l:colormaps[i] for i, l in enumerate(questionnaire_labels)}

    questionnaire_color_map = {}
    for questionnaire in questionnaire_labels:
        questionnaire_items = questionnaire_dict[questionnaire]
        questionnaire_colormap = questionnaire_colors[questionnaire]
        for questionnaire_item in questionnaire_items:
            dummies_items = [s for s in df.columns if questionnaire_item in s]
            dummies_colors = get_discrete_colors(questionnaire_colormap, len(dummies_items))
            for i, dummies_item in enumerate(dummies_items):
                questionnaire_color_map[dummies_item] = dummies_colors[i]

    plot_col_questionnaire(
        mca,
        df,
        inertia_explained_grncr,
        questionnaire_color_map,
        questionnaire_colors,
        three_dim=False,
        show_browser=False,
        save_path=col_plot_dir,
        save_html=True,
        save_png=True
    )
    
    plot_col_questionnaire(
        mca,
        df,
        inertia_explained_grncr,
        questionnaire_color_map,
        questionnaire_colors,
        three_dim=True,
        show_browser=False,
        save_path=col_plot_dir,
        save_html=True,
        save_png=False
    )