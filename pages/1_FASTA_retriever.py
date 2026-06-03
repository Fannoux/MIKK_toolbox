import os
import streamlit as st
import pandas as pd
from streamlit_dynamic_filters import DynamicFilters
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment

from pages.utils.fasta_utils import (
    samples_definition, get_vcf, recup_sequence, ref_sequence_at_pos, save_seqs_as_fasta
)
from pages.utils.alignment_utils import render_alignment, view_alignment, save_bokeh_figure

st.set_page_config(
    page_title="MIKK Toolbox",
    page_icon="🐟",
    layout="wide",
)


def alignement_res(dict_seqs, ref='HdR', start=0, title=''):
    """
    Run pairwise alignments and render a multiple-sequence alignment plot.

    Args:
        dict_seqs: {name: sequence} — modified in-place (ref is popped).
        ref: name of the reference sequence.
        start: genomic coordinate offset for axis labels.
        title: used for file names.
    """
    ref_seq = dict_seqs.pop(ref)
    dict_seqs = dict(sorted(dict_seqs.items(), key=lambda x: len(x[1]), reverse=True))

    # First pass: extend ref_seq to match longest aligned sequence
    for seq in dict_seqs.values():
        aligned = render_alignment(ref_seq, seq).replace(' ', '').split('\n')
        if len(aligned[0]) > len(ref_seq):
            ref_seq = aligned[0]

    # Second pass: build full alignment
    results = f'>{ref}\n{ref_seq}\n'
    list_seq = []
    dict_seqs = dict(sorted(dict_seqs.items(), key=lambda x: x[0], reverse=True))
    for key, seq in dict_seqs.items():
        aligned = render_alignment(ref_seq, seq).replace(' ', '').split('\n')
        results += f'>{key}_align-score:\n{aligned[1]}\n'
        list_seq.append(SeqRecord(Seq(aligned[1]), id=key))

    save_cols = st.columns(2)
    save_cols[1].download_button(
        'Download alignments (text format)', results,
        file_name=f'FastaMedakaPanel{title}_alignments.txt',
        use_container_width=True,
    )

    try:
        align = MultipleSeqAlignment(
            [SeqRecord(Seq(ref_seq), id=ref + '_REF')] + list_seq
        )
        p = view_alignment(align, plot_width=1100, start=start, ref=ref + '_REF')
        save_cols[0].button(
            'Download alignment figure (html format)',
            on_click=save_bokeh_figure,
            kwargs=dict(figure=p, filename=f'FastaMedakaPanel{title}_alignment_figure.html', title=title),
            use_container_width=True,
        )
        st.bokeh_chart(p)
    except Exception as err:
        st.exception(err)


def streamlit_params():
    """Render parameter inputs and sample filters. Updates st.session_state."""
    if 'submit_fasta' not in st.session_state:
        st.session_state['submit_fasta'] = False

    required = ['vcf_file', 'fasta_dir']
    missing = [v for v in required if not st.session_state.get(v)]
    if missing:
        with st.expander('⚙️ File parameters', expanded=True).form('General params', border=False):
            st.subheader('Enter paths manually')
            params = {}
            for var in ['output_dir', 'vcf_file', 'fasta_dir', 'sample_file']:
                params[var] = st.text_input(
                    var.replace('_', ' ').replace('dir', 'directory').title(),
                    value=st.session_state.get(var, ''),
                )
            if st.form_submit_button('Apply', use_container_width=True):
                st.session_state.update({k: v for k, v in params.items() if v})

    if not st.session_state.get('sample_dict'):
        st.session_state['sample_dict'] = {}

    if st.session_state.get('sample_file'):
        with st.sidebar.expander('Filter samples').form('Filter Form', border=False):
            sample_df = pd.read_table(st.session_state['sample_file'])
            dynamic_filters = DynamicFilters(sample_df, filters=sample_df.columns.tolist())
            dynamic_filters.display_filters(location='columns', num_columns=2)
            if st.form_submit_button('Apply filters'):
                st.session_state['sample_dict'] = samples_definition(dynamic_filters.filter_df())
                st.session_state['sample_ls'] = list(st.session_state['sample_dict'].keys())

    with st.sidebar.form('Genome browser for MIKK panel'):
        cols = st.columns(3)
        chr = cols[0].number_input('Chromosome', 1, 25, value=1)
        start = cols[1].number_input('Start position', 0, step=1000)
        end = cols[2].number_input('End position', 1000, step=1000)
        st.session_state['ref_line'] = 'HdR'
        if st.form_submit_button('Submit parameters'):
            st.session_state.update({
                'chr': chr, 'start_pos': start, 'end_pos': end,
                'samples_ls': list(st.session_state['sample_dict'].keys()),
                'submit_fasta': True,
            })


def main():
    st.header('FASTA retriever tool')
    streamlit_params()

    if not st.session_state.get('submit_fasta'):
        st.info('Submit the data you want to analyse on the left-side sidebar.')
        return

    # Ensure HdR is in sample_dict
    st.session_state['sample_dict'].setdefault('HdR', 'HdR')

    result = recup_sequence(
        chr=st.session_state['chr'],
        start_pos=st.session_state['start_pos'],
        end_pos=st.session_state['end_pos'],
        vcf_file=st.session_state['vcf_file'],
        fasta_dir=st.session_state['fasta_dir'],
        samples_ls=tuple(st.session_state.get('samples_ls', [])),
        sample_dict=st.session_state['sample_dict'],
    )
    if result[0] is None:
        return
    seqs, new_range, desc_dict, aligns = result

    if len(seqs) == 1 and st.session_state['ref_line'] in seqs:
        st.warning(
            f'No SNPs found in this region for those filters. '
            f'Displaying the reference sequence (HdR) for region '
            f'{new_range[0] + 1}–{new_range[1] + 1} bp.'
        )
        return

    title = f'_{st.session_state["chr"]}_{st.session_state["start_pos"]}_{st.session_state["end_pos"]}'
    tab_seq, tab_plot, tab_desc = st.tabs(['Sequences', 'Alignment plot', 'Descriptive table'])

    with tab_seq:
        st.success(
            f'Region between variants at {new_range[0] + 1} and {new_range[1] + 1} bp.'
        )
        for line, seq in seqs.items():
            st.markdown(f'### {line}')
            st.code(seq)
        st.download_button(
            'Download sequences (FASTA format)',
            save_seqs_as_fasta(seqs),
            file_name=f'FastaMedakaPanel{title}_sequences.fasta',
            use_container_width=True,
        )

    with tab_plot:
        st.success(
            f'Alignments in the region between variants at {new_range[0] + 1} and {new_range[1] + 1} bp.'
        )
        alignement_res(seqs.copy(), ref=st.session_state['ref_line'], start=new_range[0], title=title)
        st.header('New alignment')
        aligns_sorted = dict(sorted(aligns.items(), key=lambda x: x[0], reverse=True))
        p2 = view_alignment(aligns_sorted, plot_width=1100, start=new_range[0], ref=st.session_state['ref_line'])
        st.bokeh_chart(p2)

    with tab_desc:
        if desc_dict:
            desc_cols = st.columns(len(desc_dict))
            for n, (key, table) in enumerate(desc_dict.items()):
                desc_cols[n].markdown(f'##### {key}')
                desc_cols[n].table(table)


if __name__ == '__main__':
    main()
