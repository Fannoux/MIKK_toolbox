import os
import streamlit as st
import yaml

st.set_page_config(
    page_title="MIKK Toolbox",
    page_icon="🐟",
    layout="wide",
)

# All known parameter keys — only these are cleared when loading a new config,
# preserving any active analysis state (gwas_df, vcf_df, etc.).
PARAM_KEYS = [
    'output_dir', 'vcf_file', 'fasta_dir', 'sample_file',
    'flexlmm_dir', 'gwas_file', 'phenotype_file', 'covariate_file',
    'info_file', 'vep_file',
]


def _clear_params():
    """Remove only file-path parameters from session state, leaving analysis data intact."""
    for key in PARAM_KEYS:
        st.session_state.pop(key, None)


def save_yaml(dict_params, cont=st):
    try:
        with open(st.session_state['yml_filename'], 'w') as f:
            yaml.dump(dict_params, f)
        cont.success(st.session_state['yml_filename'] + ' saved successfully!')
    except Exception as e:
        cont.exception(e)


def main():
    st.header('Choose a YAML file')
    yaml_file = st.file_uploader('Choose a YAML file', key='yaml_file', label_visibility='collapsed')
    if yaml_file is not None:
        _clear_params()
        params = yaml.safe_load(yaml_file)
        st.session_state.update({k: v for k, v in params.items() if v is not None})
        st.success('Parameters loaded successfully!')

    st.header('OR')
    cont = st.container(border=True)
    with cont.form('General params', border=False):
        st.header('Enter paths manually')
        params = {}
        for var in PARAM_KEYS:
            params[var] = st.text_input(
                var.replace('_', ' ').replace('dir', 'directory').title(),
                value=st.session_state.get(var, ''),
            )
        submit_params = st.form_submit_button('Submit', use_container_width=True)

    if submit_params:
        _clear_params()
        st.session_state.update({k: v for k, v in params.items() if v})
        st.success('Parameters updated successfully!')

        with cont.form('Save config', border=False):
            save_param_cols = st.columns([3, 1])
            save_param_cols[0].text_input(
                'Saving path', value=os.path.join(os.getcwd(), 'config.yml'),
                label_visibility='collapsed', key='yml_filename',
            )
            save_param_cols[1].form_submit_button(
                'Save', use_container_width=True,
                on_click=save_yaml, args=({k: v for k, v in params.items() if v}, cont),
            )

if __name__ == '__main__':
    main()
