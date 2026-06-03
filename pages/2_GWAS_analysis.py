import os
import numpy as np
import pandas as pd
import streamlit as st
import plotly.express as px
import plotly.io as pio
from pathlib import Path
from streamlit_plotly_events import plotly_events
from streamlit_utils import confirmation_box, filter_dataframe

from pages.utils.gwas_utils import (
    load_gwas_file, list_phenotypes, lead_snp, select_highest, get_vcf, locus_correlation
)

pio.templates.default = "simple_white"
st.set_page_config(
    page_title="MIKK Toolbox",
    page_icon="🐟",
    layout="wide",
)


# ---------------------------------------------------------------------------
# Session-state helpers
# ---------------------------------------------------------------------------

def update_selection(mode='a'):
    list_pos = [el for poslist in st.session_state['pos_ls'].values() for el in poslist]
    if mode == 'w':
        st.session_state['selected_points'] = list_pos
        st.session_state['gwas_df']['selected'] = False
        for key, val in st.session_state['pos_ls'].items():
            st.session_state['gwas_df'].loc[st.session_state['gwas_df']['pos'].isin(val), 'selected'] = key
    elif mode == 'a':
        st.session_state['selected_points'] = list(set(list_pos + st.session_state['selected_points']))
        for key, val in st.session_state['pos_ls'].items():
            st.session_state['gwas_df'].loc[st.session_state['gwas_df']['pos'].isin(val), 'selected'] = key
    elif mode == 'rm':
        st.session_state['selected_points'] = []
        st.session_state['pos_ls'] = dict(finemapping=[], highest=[], manual=[], loaded=[])
        st.session_state['gwas_df']['selected'] = False
    elif mode == 's':
        pd.Series(st.session_state['selected_points']).drop_duplicates().to_csv(
            st.session_state['list_pos_filename'], sep='\t', mode='w', index=False, header=False
        )


# ---------------------------------------------------------------------------
# UI functions
# ---------------------------------------------------------------------------

def plot_gwas_association(df, color='selected', selection=False, key='', cont=st):
    df = st.session_state['gwas_df'].copy()
    n = 1
    color_dict = {
        'False': '#949191', 'highest': 'red', 'finemapping': 'orange',
        'manual': 'blue', 'loaded': 'purple',
    }
    df['selected'] = df['selected'].astype(str)
    fig = px.scatter(
        data_frame=df, x='pos', y='log_p', color=color,
        color_discrete_map=color_dict, opacity=0.5,
        title='GWAS ' + st.session_state.get('gwas_phenotype', ''),
    )
    with cont:
        while selection:
            selected_points = plotly_events(
                fig, click_event=True, hover_event=False,
                select_event=True, key=key + str(n),
            )
            if selected_points:
                selected_points = pd.DataFrame(selected_points)
                st.session_state['pos_ls']['manual'] = selected_points['x'].tolist()
                selected_points = None
                n += 1
                df['selected'] = df['selected'].astype(str)
                fig = px.scatter(
                    data_frame=df, x='pos', y='log_p', color=color,
                    color_discrete_map=color_dict, opacity=0.5,
                    title='GWAS ' + st.session_state.get('gwas_phenotype', ''),
                )
        st.session_state['gwas_fig'] = fig
    return fig


def tab_function():
    st.markdown('## Select the SNPs to analyze')
    tabs = st.tabs([s.center(20, ' ') for s in ['Finemapping', 'Highest', 'Load list']])

    with tabs[0]:
        fmap_form = st.form('finemapping_form', border=False)
        fmap_cols = fmap_form.columns([1, 3, 2])
        fmap_cols[0].caption('Finemapping limit (bp)')
        finemapping = fmap_cols[1].slider('finemapping', 0, 10_000_000, 0, 100_000,
                                          label_visibility='collapsed')
        if fmap_cols[2].form_submit_button('Run Finemapping', use_container_width=True):
            st.session_state['pos_ls']['finemapping'] = lead_snp(
                st.session_state['gwas_df'], finemapping=finemapping
            )

    with tabs[1]:
        high_form = st.form('select_high_form', border=False)
        high_cols = high_form.columns([1, 2, 1, 2, 1])
        high_cols[0].caption('Number of SNPs')
        num = high_cols[1].slider('Number of SNPs', 0, 10, 0, label_visibility='collapsed')
        high_cols[2].caption('P-value threshold')
        thresh = high_cols[3].number_input('Threshold', 0.0, 1.0, step=0.05,
                                           label_visibility='collapsed')
        if high_cols[4].form_submit_button('Select highest', use_container_width=True):
            st.session_state['pos_ls']['highest'] = select_highest(
                st.session_state['gwas_df'], thresh, num
            )

    with tabs[2]:
        load_form = st.form('load_form', border=False)
        load_cols = load_form.columns([2, 1])
        load_cols[0].file_uploader('Choose a txt file', accept_multiple_files=False,
                                   key='load_file', label_visibility='collapsed')
        if (st.session_state.get('load_file') is not None) and \
                load_cols[1].form_submit_button('Load SNPs from file', use_container_width=True):
            st.session_state['pos_ls']['loaded'] = pd.read_table(
                st.session_state['load_file'], header=None
            )[0].tolist()

    option_cols = st.columns(4)
    if option_cols[0].button('Reset all', use_container_width=True):
        confirmation_box(update_selection, click_kwargs=dict(mode='rm'), container=st)
    if option_cols[1].button('Append selected', use_container_width=True):
        update_selection(mode='a')
    if option_cols[2].button('Replace selected', use_container_width=True):
        update_selection(mode='w')
    if option_cols[3].button('Save list of positions', use_container_width=True):
        with st.form('Save list', border=False):
            save_cols = st.columns([3, 1])
            save_cols[0].text_input(
                'Saving path',
                value=os.path.join(st.session_state.get('output_dir', '.'), 'list_snp.txt'),
                label_visibility='collapsed', key='list_pos_filename',
            )
            save_cols[1].form_submit_button(
                'Save', use_container_width=True,
                on_click=update_selection, kwargs=dict(mode='s'),
            )


def data_edit(df, cont=st):
    if df.shape[0] > 10:
        st.session_state['filtered_gwas'] = filter_dataframe(df, key='data_edit', cont=cont)
    else:
        df = df.copy()
        df['Selection'] = True
        st.session_state['filtered_gwas'] = st.data_editor(
            df[['chr', 'pos', 'lrt_p', 'log_p', 'selected', 'Selection']].dropna(),
            column_config={
                'chr': 'Chromosome', 'pos': 'Position',
                'lrt_p': 'P-value', 'log_p': '-log10(P-value)', 'selected': 'Method',
            },
            disabled=['pos', 'chr', 'lrt_p', 'log_p', 'ref', 'alt'],
            hide_index=True, use_container_width=True,
        )
    st.session_state['filtered_gwas'] = st.session_state['filtered_gwas'][
        st.session_state['filtered_gwas']['Selection'] == True
    ]
    st.session_state['pos_ls']['manual'] = st.session_state['filtered_gwas']['pos'].tolist()


def make_boxplots(vcf_df, params):
    """Render genotype × phenotype boxplots. params dict is not modified."""
    params = params.copy()                         # avoid mutating the caller's dict
    x_list = params.pop('x', [])
    polymorphic = params.pop('polymorphic', False)

    if params.get('facet_row') and polymorphic:
        row_gen = (
            vcf_df[vcf_df['genotype'] != '(None, None)']
            .groupby([params['facet_row']])['genotype'].nunique().reset_index()
        )
        row_pol = row_gen[row_gen['genotype'] >= 3][params['facet_row']]
        vcf_df = vcf_df[vcf_df[params['facet_row']].isin(row_pol)]

    replicates_n = (
        vcf_df.groupby(['genotype', 'variable', params['facet_col'], params['facet_row']])['id']
        .count().reset_index().rename(columns=dict(id='n'))
    )
    df = pd.merge(replicates_n, vcf_df,
                  on=['genotype', 'variable', params['facet_col'], params['facet_row']])
    df.sort_values(['pos', 'genotype', 'strain'], inplace=True)

    fig = px.box(
        df[df['variable'].isin(x_list)], x='variable', y='value',
        hover_data=df.drop('vcf_ID', axis=1).columns,
        facet_row_spacing=0.01, **params,
    )
    if params.get('facet_row'):
        n_row = df.loc[df['variable'].isin(x_list), params['facet_row']].nunique()
        fig.update_layout(height=200 * max(1, int(n_row)))

    st.plotly_chart(fig, use_container_width=True)
    st.session_state['box_fig'] = fig
    return fig


def save_page():
    with st.form('Html page saving', border=True):
        save_cols = st.columns([2, 1, 1])
        # Use output_dir if available, fall back to flexlmm_dir/output
        base_dir = (
            st.session_state.get('output_dir')
            or os.path.join(st.session_state.get('flexlmm_dir', '.'), 'output')
        )
        default_name = os.path.join(base_dir, f"page_gwasbox_graph_{st.session_state.get('chr', 0)}.html")
        name_file = save_cols[0].text_input('Save path', value=default_name,
                                            label_visibility='collapsed')
        saving = save_cols[1].form_submit_button('**Save HTML page**', use_container_width=True)

    if saving:
        os.makedirs(os.path.dirname(name_file), exist_ok=True)
        fig = plot_gwas_association(st.session_state['gwas_df'], color='selected',
                                    key='saving', cont=st.container())
        try:
            from markdown import markdown
            styles = [
                dict(selector='tr:hover', props=[('background', '#f4f4f4')]),
                dict(selector='th', props=[('color', '#fff'), ('border', '1px solid #eee'),
                                           ('padding', '12px 30px'), ('border-collapse', 'collapse'),
                                           ('background', '#343838'), ('text-transform', 'uppercase'),
                                           ('font-size', '14px'), ('font-family', 'Arial')]),
                dict(selector='td', props=[('color', '#999'), ('border', '1px solid #eee'),
                                           ('padding', '12px 30px'), ('border-collapse', 'collapse'),
                                           ('font-size', '12px'), ('font-family', 'Arial')]),
                dict(selector='table', props=[('font-family', 'Arial'), ('margin', '25px auto'),
                                              ('border-collapse', 'collapse'),
                                              ('border', '1px solid #eee'),
                                              ('border-bottom', '2px solid #343838')]),
            ]
            gwas_out = st.session_state['gwas_df'][
                st.session_state['gwas_df']['pos'].isin(st.session_state['selected_points'])
            ].drop('beta', axis=1, errors='ignore')

            with open(name_file, 'w') as f:
                f.write(markdown('''<style>
                    body {background-color: white;}
                    h1 {color: #1c205a; font-family: Arial, Helvetica, sans-serif;}
                    h2, h3 {color: #414452; font-family: Arial, Helvetica, sans-serif;}
                    p {color: black; font-family: Arial, Helvetica, sans-serif;}
                    </style>'''))
                f.write(markdown('# Report analysis'))
                f.write(markdown('### GWAS'))
                f.write(gwas_out.reset_index(drop=True)
                        .style.set_table_styles(styles).background_gradient()
                        .to_html(index=False, justify='center', border=1))
                f.write(fig.to_html(full_html=False, include_plotlyjs='cdn'))
                if 'box_fig' in st.session_state:
                    f.write(markdown('### Association Boxplots'))
                    f.write(st.session_state['box_fig'].to_html(full_html=False, include_plotlyjs='cdn'))
                if 'LD_fig' in st.session_state:
                    f.write(markdown('### Linkage Disequilibrium'))
                    f.write(st.session_state['LD_fig'].to_html(full_html=False, include_plotlyjs='cdn'))

            if os.path.exists(name_file):
                st.success(f'Saved: {name_file}')
            else:
                st.error(f'Could not save: {name_file}')
        except Exception as err:
            st.error('Could not save: ' + str(err))


# ---------------------------------------------------------------------------
# Initialisation
# ---------------------------------------------------------------------------

def initialization():
    st.session_state['submit_gwas'] = True

    df_gwas = load_gwas_file(
        flexlmm_dir=st.session_state.get('flexlmm_dir', ''),
        gwas_file=st.session_state.get('gwas_file', ''),
        phenotype=st.session_state['gwas_phenotype'],
        chr=st.session_state['chr'],
    )
    st.session_state['gwas_df'] = df_gwas

    pheno_df = pd.read_table(st.session_state['phenotype_file'])
    st.session_state['phenotypes'] = pheno_df.drop('#IID', axis=1).columns.tolist()
    cov_df = pd.read_table(st.session_state['covariate_file'])
    df = pd.merge(pheno_df, cov_df, on='#IID')
    st.session_state['covariates'] = cov_df.drop('#IID', axis=1).columns.tolist()
    df['vcf_ID'] = df['#IID'] + '_' + df['#IID']
    st.session_state['pheno_df'] = df

    st.session_state['pos_ls'] = dict(finemapping=[], highest=[], manual=[], loaded=[])
    st.session_state['selected_points'] = []
    st.session_state['selection_n'] = 0


def collect_data():
    status = st.status('Processing…', state='running', expanded=True)
    status.write('Downloading VCF…')
    vcf_df = get_vcf(
        st.session_state['vcf_file'],
        st.session_state['chr'],
        tuple(st.session_state['selected_points']),
    )
    if vcf_df.empty:
        status.update(label='No data found!', state='error', expanded=True)
        return
    status.write('VCF retrieved!')
    status.update(label='VCF retrieved!', state='complete', expanded=False)
    merge = pd.merge(vcf_df, st.session_state['pheno_df'], left_on='variable', right_on='#IID')
    merge = pd.merge(
        merge,
        st.session_state['gwas_df'][
            st.session_state['gwas_df']['pos'].isin(st.session_state['selected_points'])
        ][['pos', 'ref', 'alt', 'log_p', 'lrt_p', 'lrt_df', 'lrt_chisq']],
        on=['pos', 'ref', 'alt'],
    )
    merge.drop(['variable', '#IID'], axis=1, inplace=True)
    pheno_cols = st.session_state['pheno_df'].drop('#IID', axis=1).columns
    id_cols = merge.drop(st.session_state['phenotypes'], axis=1).columns
    melt = merge.melt(id_vars=id_cols, value_vars=pheno_cols)
    if melt.empty:
        status.update(label='Compilation failed', state='error', expanded=True)
    else:
        status.update(label='Combination complete', state='complete', expanded=False)
        melt['strain'] = melt['strain'].astype('category')
        st.session_state['vcf_df'] = melt


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    st.title('GWAS association study')

    if 'submit_gwas' not in st.session_state:
        st.session_state['submit_gwas'] = False

    # --- Parameter section ---
    has_flexlmm = bool(st.session_state.get('flexlmm_dir'))
    has_gwas_file = bool(st.session_state.get('gwas_file'))
    has_pheno = bool(st.session_state.get('phenotype_file'))
    has_cov = bool(st.session_state.get('covariate_file'))

    if not (has_flexlmm or has_gwas_file) or not has_pheno or not has_cov:
        with st.expander('⚙️ File parameters', expanded=True).form('General params', border=False):
            st.subheader('Enter paths manually')
            params = {}
            for var in ['output_dir', 'vcf_file', 'phenotype_file', 'covariate_file']:
                params[var] = st.text_input(
                    var.replace('_', ' ').replace('dir', 'directory').title(),
                    value=st.session_state.get(var, ''),
                )
            st.subheader('GWAS data source — provide one:')
            params['flexlmm_dir'] = st.text_input(
                'FLExlmm directory', value=st.session_state.get('flexlmm_dir', '')
            )
            params['gwas_file'] = st.text_input(
                'Direct GWAS file (any path/name, same column format)',
                value=st.session_state.get('gwas_file', ''),
            )
            if st.form_submit_button('Apply', use_container_width=True):
                st.session_state.update({k: v for k, v in params.items() if v})

    if 'pos_ls' not in st.session_state:
        st.session_state['pos_ls'] = dict(finemapping=[], highest=[], manual=[], loaded=[])

    # --- Sidebar: chromosome + phenotype selection ---
    has_flexlmm = bool(st.session_state.get('flexlmm_dir'))
    has_gwas_file = bool(st.session_state.get('gwas_file'))

    if has_flexlmm or has_gwas_file:
        with st.sidebar.form('params_selection', border=False):
            st.markdown('## Selection parameters')
            st.session_state['chr'] = st.slider('Chromosome', 1, 24, 1)

            if has_flexlmm:
                phenotype_ls = list_phenotypes(st.session_state['flexlmm_dir'])
                if phenotype_ls:
                    st.session_state['gwas_phenotype'] = st.selectbox(
                        'Phenotype', phenotype_ls, index=len(phenotype_ls) - 1
                    )
                else:
                    st.warning('No phenotypes found in flexlmm directory.')
            else:
                default_name = Path(st.session_state['gwas_file']).stem.split('.')[0]
                st.session_state['gwas_phenotype'] = st.text_input(
                    'Phenotype name', value=st.session_state.get('gwas_phenotype', default_name)
                )

            if st.form_submit_button('Submit', use_container_width=True):
                with st.spinner('Initializing…'):
                    initialization()

    # --- Main content ---
    if not st.session_state.get('submit_gwas'):
        st.info('Submit the data you want to analyse on the left-side sidebar.')
        return

    # Manhattan overview (only available with flexlmm)
    if has_flexlmm:
        try:
            st.image(
                os.path.join(st.session_state['flexlmm_dir'], 'plots', 'manhattan',
                             st.session_state['gwas_phenotype'] + '.png'),
                use_column_width=True,
            )
        except Exception:
            st.warning('Could not find full GWAS plot.')

    st.sidebar.write('Positions', st.session_state['pos_ls'])
    st.sidebar.write('Selected points', st.session_state['selected_points'])

    tab_function()
    placeholder_gwas = st.empty()
    try:
        st.session_state['gwas_fig'] = plot_gwas_association(
            st.session_state['gwas_df'], selection=True,
            key='selection' + str(st.session_state.get('selection_n', 0)),
            cont=placeholder_gwas,
        )
    except Exception:
        pass

    if 'vcf_df' not in st.session_state:
        st.session_state['vcf_df'] = pd.DataFrame()
    if 'filtered_vcf' not in st.session_state:
        st.session_state['filtered_vcf'] = pd.DataFrame()

    st.button('Download genotype data', type='primary', on_click=collect_data, use_container_width=True)

    if not st.session_state['vcf_df'].empty:
        st.session_state['boxplot_submit'] = False
        plot_tabs = st.tabs(['Boxplot Genotype × Phenotype', 'Linkage Disequilibrium'])

        with plot_tabs[0]:
            cont_box = st.container(border=True)
            cont_box.header('Boxplot parameters')
            filter_exp = cont_box.expander('Further Filtering')
            filter_dataframe(st.session_state['vcf_df'], key='boxplot_df',
                             cont=filter_exp, session_state_var='filtered_vcf')
            with cont_box.form('Parameters for the boxplots', border=False):
                x = st.multiselect('X-axis (phenotype)', st.session_state['phenotypes'],
                                   default=st.session_state.get('gwas_phenotype'))
                params_col = st.columns(2)
                facet_col = params_col[0].selectbox('Split column', ['pos', None])
                facet_row = params_col[1].selectbox('Split row', st.session_state['covariates'] + [None])
                dict_params = dict(x=x, facet_col=facet_col, facet_row=facet_row, color='genotype')
                if params_col[1].checkbox('Display all points'):
                    dict_params['points'] = 'all'
                dict_params['polymorphic'] = params_col[0].checkbox(
                    'Only polymorphic rows (with facet_row)'
                )
                if st.form_submit_button('Plot'):
                    st.session_state['boxplot_submit'] = True

            if st.session_state['boxplot_submit']:
                src = st.session_state['filtered_vcf'] if not st.session_state['filtered_vcf'].empty \
                    else st.session_state['vcf_df']
                make_boxplots(vcf_df=src, params=dict_params)

        with plot_tabs[1]:
            vcf_df = st.session_state['vcf_df'][
                st.session_state['vcf_df']['genotype'] != '(None, None)'
            ].copy()
            vcf_df = vcf_df[vcf_df['variable'] == st.session_state.get('gwas_phenotype')]
            vcf_df['gen_dum'] = (
                vcf_df['genotype'].str[1].astype(int) + vcf_df['genotype'].str[4].astype(int)
            )
            new_df = vcf_df.groupby(['pos', 'id'])['gen_dum'].first().unstack()
            corr = locus_correlation(new_df)
            labels = [str(c) for c in corr.columns]
            corr.columns = labels
            corr.index = labels
            corr_fig = px.imshow(corr, zmin=0, zmax=1)
            st.session_state['LD_fig'] = corr_fig
            st.plotly_chart(corr_fig, use_container_width=True)

        save_page()


if __name__ == '__main__':
    main()
