import os
import streamlit as st

from pages.utils.region_utils import get_info, genomic_info_plot2, load_vep

st.set_page_config(
    page_title="MIKK Toolbox",
    page_icon="🐟",
    layout="wide",
)


def vep_filters():
    """Interactive filters for VEP annotation table."""
    vep_df = st.session_state['vep_df'].drop(
        [0, 1, 2, 7, 8, 9, 10, 11, 12, 13, 'chr', 'gene_transc'], axis=1, errors='ignore'
    )
    vep_df.rename(columns={3: 'gene', 4: 'transcript', 5: 'type', 6: 'variant'}, inplace=True)
    st.session_state['vep_cols'] = st.multiselect('Columns', vep_df.columns)
    ls_filt = vep_df.iloc[:, 0] == vep_df.iloc[:, 0]
    with st.form('vep_filt', border=False):
        for col in st.session_state.get('vep_cols', []):
            vals = st.multiselect(f'Filter {col}', vep_df[col].unique())
            ls_filt &= vep_df[col].isin(vals)
        if st.form_submit_button('Apply filters'):
            st.write(vep_df[ls_filt].drop_duplicates(), use_container_width=True)


def save_page(fig, name_file='region_graph.html'):
    with st.form('Html page saving', border=True):
        save_cols = st.columns([2, 1, 1])
        default_name = os.path.join(
            st.session_state.get('output_dir', '.'),
            'Region_plot_' + name_file + '.html',
        )
        name_file = save_cols[0].text_input(
            'Enter file path to save', value=default_name, label_visibility='collapsed'
        )
        saving = save_cols[1].form_submit_button('**Save Figure**', use_container_width=True)
    if saving:
        try:
            fig.write_html(name_file)
        except Exception as err:
            st.error(str(err))
            return
        if os.path.exists(name_file):
            st.success(f'Saved: {name_file}')
        else:
            st.error(f'Could not save: {name_file}')


def main():
    if 'submit_info' not in st.session_state:
        st.session_state['submit_info'] = False

    # Parameter section — show if required files are missing
    if not st.session_state.get('info_file'):
        with st.expander('⚙️ File parameters', expanded=True).form('General params', border=False):
            st.subheader('Enter paths manually')
            params = {}
            for var in ['output_dir', 'info_file']:
                params[var] = st.text_input(
                    var.replace('_', ' ').replace('dir', 'directory').title(),
                    value=st.session_state.get(var, ''),
                )
            if st.form_submit_button('Apply', use_container_width=True):
                st.session_state.update({k: v for k, v in params.items() if v})

    with st.sidebar.form('Genomic regions'):
        chr = st.number_input('Chromosome', min_value=1, max_value=24, step=1)
        start = st.number_input('Start', min_value=1, max_value=100_000_000, step=10_000)
        end = st.number_input('End', min_value=1, max_value=100_000_000, step=10_000)
        marker = st.number_input('Marker position', min_value=0, max_value=100_000_000, value=None)
        vep = st.checkbox('Load VEP information')
        if st.form_submit_button('Submit'):
            st.session_state.update({
                'chr': chr, 'start': start, 'end': end,
                'marker': marker, 'load_vep': vep,
                'submit_info': True,
            })

    if not st.session_state['submit_info']:
        st.info('Submit the data you want to analyse on the left-side sidebar.')
        return

    from plotly.subplots import make_subplots
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.02)
    title = f"{st.session_state['chr']}:"

    info_df = get_info(
        st.session_state['info_file'],
        st.session_state['chr'],
        st.session_state['start'],
        st.session_state['end'],
    )
    st.session_state['info_df'] = info_df

    if info_df.shape[0] != 0:
        fig1 = genomic_info_plot2(
            info_df, legend_type='color', mark_ls=[st.session_state['marker']]
        )
        st.session_state['fig1'] = fig1
        for trace in fig1.data:
            fig.add_trace(trace, row=1, col=1)
        title = (
            f"{st.session_state['chr']}:"
            f"{info_df['start'].min()}-{info_df['end'].max()}"
        )

        if st.session_state.get('vep_file') and st.session_state.get('load_vep'):
            st.header(f'Genomic plot for region {title}')
            vep_df, fig2 = load_vep(
                st.session_state['vep_file'],
                st.session_state['chr'],
                info_df['start'].min(),
                info_df['end'].max(),
            )
            st.session_state['vep_df'] = vep_df
            st.session_state['fig2'] = fig2
            for trace in fig2.data:
                fig.add_trace(trace, row=2, col=1)

    st.plotly_chart(fig, use_container_width=True)
    save_page(fig, name_file=title)

    with st.expander('More information'):
        st.write(info_df, use_container_width=True)
        if st.session_state.get('vep_file') and st.session_state.get('load_vep'):
            vep_filters()


if __name__ == '__main__':
    main()
