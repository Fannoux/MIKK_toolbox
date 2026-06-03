"""
region_utils.py
Business logic for genomic region visualisation and VEP annotation loading.
Debug st.write() calls have been removed; st.error() kept for legitimate failures.
"""
import re
import subprocess
import pandas as pd
import streamlit as st
import plotly.graph_objects as go
import plotly.express as px


def find_region_name(x):
    """Parse gene/region name from a GFF3 attributes string."""
    try:
        name = x.split(';')[0]
        name = re.sub(r'.*(ID|id).*:', '', name)
    except IndexError:
        name = re.sub(r'.*Parent', '', x)
    except Exception:
        name = ''
    return name


@st.cache_data()
def get_info(info_file, chr, start, end):
    """
    Fetch GFF3 records from a tabix-indexed file for a genomic region.

    Returns:
        DataFrame with GFF3 columns + name and type_name, or empty DataFrame.
    """
    import pysam
    df = pd.DataFrame()
    try:
        tbx = pysam.TabixFile(info_file)
        rows = {}
        for n, rec in enumerate(tbx.fetch(str(chr), start, end)):
            rows[n] = rec.split('\t')
        df = pd.DataFrame(rows).T
    except Exception as err:
        st.error(str(err))
        return pd.DataFrame()

    if df.shape[1] == 0:
        return pd.DataFrame()

    df.columns = ['seqid', 'source', 'type', 'start', 'end',
                  'score', 'strand', 'phase', 'attributes']
    df['name'] = df['attributes'].apply(find_region_name)
    df['type_name'] = df['type'] + '_' + df['name']
    return df


@st.cache_data()
def genomic_info_plot2(info_df, mark_ls=None, legend_type='color'):
    """
    Build a Plotly figure of genomic features with optional position markers.

    Args:
        info_df: DataFrame from get_info().
        mark_ls: list of genomic positions to mark with a vertical red line.
        legend_type: 'color' hides y-axis and shows legend by trace name.

    Returns:
        plotly Figure.
    """
    if mark_ls is None:
        mark_ls = []

    dict_height = {t: n + 10 for n, t in enumerate(info_df['type'].unique())}
    info_df = info_df.copy()
    info_df['height'] = info_df['type'].map(dict_height)

    info_df['coord-x'] = (
        info_df['start'].astype(str) + '_' +
        info_df['start'].astype(str) + '_' +
        info_df['end'].astype(str) + '_' +
        info_df['end'].astype(str) + '_' +
        info_df['start'].astype(str) + '_ '
    )
    info_df['coord-y'] = (
        info_df['height'].astype(str) + '_' +
        (info_df['height'] + 1).astype(str) + '_' +
        (info_df['height'] + 1).astype(str) + '_' +
        info_df['height'].astype(str) + '_' +
        info_df['height'].astype(str) + '_ '
    )

    fig = go.Figure()
    info_df.sort_values(['type', 'start', 'end'], inplace=True)

    for row in info_df.index:
        fig.add_trace(go.Scatter(
            x=info_df.loc[row, 'coord-x'].split('_'),
            y=info_df.loc[row, 'coord-y'].split('_'),
            name=info_df.loc[row, 'type_name'],
            text=info_df.loc[row, 'name'],
            fill='toself',
            textposition='middle center',
            opacity=0.5,
            customdata=info_df.loc[row].tolist(),
            showlegend=True,
        ))

    for mark in mark_ls:
        if mark is not None:
            fig.add_shape(go.layout.Shape(
                type='line',
                name='Marker position',
                x0=mark, x1=mark,
                y0=info_df['height'].min(),
                y1=info_df['height'].max() + 1,
                line=dict(color='red', width=2),
            ))

    if legend_type == 'color':
        fig.update_yaxes(visible=False)
        fig.update_layout(legend=dict(traceorder='reversed', x=1, y=0.5))

    return fig


@st.cache_data()
def get_df(file, chr, start, end):
    """Extract rows from a compressed TSV where the first field matches chr and positions."""
    res = subprocess.Popen(
        f"zcat {file} | awk -F_ '$1 == {chr} && $2 >= {start} && $2 <= {end}'",
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, shell=True
    )
    out = res.stdout.read().decode('utf8')
    rows = [row.split('\t') for row in out.split('\n') if row]
    return pd.DataFrame(rows)


@st.cache_data()
def load_vep(vep_file, chr, start, end):
    """
    Load VEP variant effect predictions for a genomic region.

    Returns:
        (df, fig): raw DataFrame and a rug-plot figure grouped by impact.
    """
    import plotly.figure_factory as ff

    df = get_df(vep_file, chr, start, end)
    if df.empty:
        return df, go.Figure()

    if df.iloc[:, 0].dtype == object:
        df[['chr', 'pos']] = df.iloc[:, 0].str.split('_', expand=True, n=3)[[0, 1]].astype(int)
    df['impact'] = df.iloc[:, 13].str[7:].str.split(';', n=1, expand=True)[0]
    df['gene_transc'] = df.iloc[:, 3] + '_' + df.iloc[:, 4] + '_' + df.iloc[:, 6]

    impact_order = ['HIGH', 'MODERATE', 'LOW', 'MODIFIER']
    colors_map = {
        'HIGH': '#e62c11', 'MODERATE': '#e6a311',
        'LOW': '#dce611', 'MODIFIER': '#11e6b6',
    }
    data_ls, rug_text, group_labels, colors = [], [], [], []
    for imp in impact_order:
        sub = df[df['impact'] == imp]
        if sub.shape[0] > 0:
            data_ls.append(sub['pos'].tolist())
            rug_text.append(sub['gene_transc'].tolist())
            group_labels.append(imp)
            colors.append(colors_map[imp])

    fig = ff.create_distplot(
        data_ls, group_labels=group_labels, colors=colors,
        show_curve=False, show_hist=False, rug_text=rug_text,
    )
    return df, fig
