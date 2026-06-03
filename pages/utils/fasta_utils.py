"""
fasta_utils.py
Business logic for FASTA sequence retrieval and reconstruction.
All functions are pure computation or use st.cache_data / st.warning for legitimate errors only.
"""
import os
import numpy as np
import pandas as pd
import streamlit as st


def samples_definition(sample_df, samples_ls=[], new_name='sample'):
    """
    Translate VCF sample names to display names.
    Requires columns: `cram_file` and `line`.

    Args:
        sample_df: DataFrame with sample metadata.
        samples_ls: list of sample names to filter on (optional).
        new_name: column to use as display name (default 'sample').

    Returns:
        dict mapping cram_file → display name.
    """
    sample_df = sample_df.set_index('cram_file').copy()
    if samples_ls:
        samples = sample_df.loc[
            (sample_df['sample'].isin(samples_ls)) | (sample_df.index.isin(samples_ls))
        ].to_dict()
    else:
        samples = sample_df.to_dict()
    return samples[new_name]


@st.cache_data()
def get_vcf(vcf_file, chr, start, end):
    """
    Retrieve VCF variants for a genomic region.

    Returns:
        DataFrame with POS, REF, ALT and one column per sample.
    """
    vcf_df = pd.DataFrame()
    try:
        from pysam import VariantFile
        reader = VariantFile(vcf_file)
        for rec in reader.fetch(str(chr), max(0, int(start) - 1), int(end)):
            info_pos = {'POS': rec.pos, 'REF': rec.ref, 'ALT': '/'.join(rec.alts)}
            info_pos.update({
                rec.samples[s].name: str(rec.samples[s]['GT'])[1:-1].replace('None, None', '0, 0')
                for _, s in enumerate(rec.samples)
            })
            vcf_df = pd.concat([vcf_df, pd.DataFrame(info_pos, index=[rec.pos])])
    except ModuleNotFoundError:
        import vcf as pyvcf
        reader = pyvcf.Reader(filename=vcf_file)
        for rec in reader.fetch(str(chr), max(0, int(start) - 1), int(end)):
            info_pos = {'POS': rec.POS, 'REF': rec.REF, 'ALT': '/'.join(str(a) for a in rec.ALT)}
            info_pos.update({
                rec.samples[s].sample: str(rec.samples[s]['GT'])[1:-1]
                for s, _ in enumerate(rec.samples)
            })
            vcf_df = pd.concat([vcf_df, pd.DataFrame(info_pos, index=[rec.POS])])
    return vcf_df


def descriptive_info(vcf_df, sample_dict=None):
    """
    Compute variant-type statistics and genotype counts for a VCF region.

    Args:
        vcf_df: DataFrame from get_vcf(), with a POS+1 column added.
        sample_dict: mapping of VCF sample names → display names.

    Returns:
        dict of descriptive DataFrames.
    """
    if sample_dict is None:
        sample_dict = {}
    vcf = vcf_df.drop('POS+1', axis=1).melt(
        id_vars=['REF', 'POS', 'ALT'], var_name='Sample', value_name='Genotype'
    )
    vcf['type'] = 'None'
    vcf.loc[(vcf['REF'].isin(['A', 'T', 'G', 'C'])) & (vcf['ALT'].isin(['A', 'T', 'G', 'C'])), 'type'] = 'SNP'
    vcf.loc[vcf['REF'].str.len() > 1, 'type'] = 'DEL'
    vcf.loc[vcf['ALT'].str.len() > 1, 'type'] = 'INS'
    vcf['id'] = vcf['Sample'].map(sample_dict) if sample_dict else vcf['Sample']
    vcf.drop(['Sample'], axis=1, inplace=True)
    return {
        'Variants': (
            vcf_df[vcf_df != '0, 0']
            .set_index(['ALT', 'REF', 'POS'])
            .rename(columns=sample_dict)
            .dropna(how='all')
        ),
        'Genotypes per samples': (
            vcf.groupby(['id', 'Genotype'])['POS'].nunique().astype(int).unstack().round(0)
        ),
        'Genotypes per type of variants': (
            vcf.groupby(['POS', 'type', 'Genotype'])['id'].nunique().astype(int).unstack().round(0)
        ),
    }


@st.cache_data()
def ref_sequence_at_pos(fasta_dir, chr, start_pos, end_pos):
    """
    Extract reference sequence from a per-chromosome FASTA file.

    Returns:
        str — reference sequence between start_pos and end_pos.
    """
    fasta_file = os.path.join(fasta_dir, f'{chr}.fa')
    with open(fasta_file, 'r', encoding='utf-8') as fh:
        chr_read = fh.readlines(1)[0][1:-1]
        if chr_read != str(chr):
            st.warning(f'Wrong FASTA file! Reading chromosome {chr_read} instead of {chr}.')
        fasta = ''.join(line.rstrip('\n') for line in fh.readlines())
    if start_pos > len(fasta):
        st.error('Position does not exist for this chromosome!')
        return ''
    if end_pos > len(fasta):
        st.warning('End position out of bounds — truncating to chromosome end.')
        return fasta[start_pos:]
    return fasta[start_pos:end_pos]


@st.cache_data()
def alternative_sequence_table(vcf, start_pos, end_pos, ref_seq, sequence=True):
    """
    Build a long-format table of alternative allele sequences.
    Each row holds the sequence from a variant position to the next.

    Returns:
        DataFrame with columns POS, REF, ALT_num, single_alt, SEQ, align, …
    """
    alt = vcf['ALT'].astype(str).replace(' ', '', regex=True)
    alt = alt.str.split('[,/]', expand=True, regex=True)
    merged = pd.merge(vcf[['POS', 'REF', 'POS+1']], alt, left_index=True, right_index=True)
    merged['REF_copy'] = merged['REF'].copy()
    rename_dict = {n: str(n + 1) for n in range(alt.shape[1])}
    rename_dict['REF_copy'] = '0'
    merged.rename(columns=rename_dict, inplace=True)
    melted = pd.melt(
        merged, id_vars=['POS', 'POS+1', 'REF'], var_name='ALT_num', value_name='single_alt'
    )
    melted.dropna(axis=0, how='any', inplace=True)
    melted['ALT_POS'] = melted['POS'].astype(str) + '_' + melted['ALT_num'].astype(str)
    melted['len'] = melted['single_alt'].str.len()
    melted['len_pad'] = melted['POS'].map(melted.groupby('POS')['len'].max())
    melted['align'] = melted['single_alt'].fillna('-')
    for pad_len in melted['len_pad'].unique():
        mask = melted['len_pad'] == pad_len
        melted.loc[mask, 'align'] = melted.loc[mask, 'align'].str.pad(int(pad_len), fillchar='-', side='right')

    if sequence:
        seq_ls, aln_ls = [], []
        overlapping = False
        for idx in melted.index:
            alt_val = melted.at[idx, 'single_alt'].replace('*', '-')
            ref = melted.at[idx, 'REF']
            nxt = int(melted.at[idx, 'POS+1'])
            pos = int(melted.at[idx, 'POS'])
            aln = melted.at[idx, 'align']
            start = pos + 1 if len(ref) < len(alt_val) else pos + len(ref)
            if '*' in alt_val:
                seq_ls.append('')
                aln_ls.append(aln)
            elif start > nxt:
                overlapping = True
                seq_ls.append(alt_val[:nxt - pos])
                aln_ls.append(aln[:nxt - pos])
            else:
                seq_ls.append(alt_val + ref_seq[start - start_pos - 1:nxt - start_pos - 1])
                aln_ls.append(aln + ref_seq[start - start_pos - 1:nxt - start_pos - 1])
        melted['SEQ'] = seq_ls
        melted['align'] = aln_ls
        if overlapping:
            st.warning('Overlapping variants detected — sequences may be inaccurate.')
    return melted


@st.cache_data()
def variant_to_seq(pos, genot, alt_table, part_ref):
    """
    Reconstruct a sample's sequence from its allele numbers and the alternative table.

    Returns:
        (sequence_str, alignment_str)
    """
    alt_pos = pos.astype(str) + '_' + genot.astype(str)
    rows = alt_table[alt_table['ALT_POS'].isin(alt_pos)].copy()
    seq = ''.join(part_ref + rows['SEQ'])
    aln = ''.join(part_ref + rows['align'])
    return seq, aln


def save_seqs_as_fasta(dict_seqs):
    """Convert a {name: sequence} dict to a FASTA-formatted string."""
    return '\n'.join(f'>{key}\n{seq}' for key, seq in dict_seqs.items())


@st.cache_data()
def recup_sequence(chr, start_pos, end_pos, vcf_file, fasta_dir,
                   samples_ls=(), sample_dict=None):
    """
    Main sequence-retrieval pipeline.
    Fetches VCF variants, retrieves FASTA reference, reconstructs per-sample sequences.

    Args:
        chr: chromosome.
        start_pos, end_pos: genomic coordinates (1-based).
        vcf_file: path to indexed VCF.
        fasta_dir: directory of per-chromosome FASTA files.
        samples_ls: tuple of VCF sample names to include (tuple for cache hashability).
        sample_dict: dict mapping VCF names → display names.

    Returns:
        (dict_seq, (pos_before, end_pos), desc_dict, dict_align)
        or (None, None, None, None) on error.
    """
    if sample_dict is None:
        sample_dict = {}

    # Convert to 0-based indexing
    if start_pos > 0:
        start_pos -= 1
        end_pos -= 1
    if start_pos > end_pos:
        st.error('Start position is greater than end position.')
        return None, None, None, None

    # Look back to catch INDELs that start just before the region
    vcf_before = pd.DataFrame()
    before_pos = start_pos
    while vcf_before.empty:
        before_pos -= 1000
        if before_pos < 1:
            vcf_before = get_vcf(vcf_file, chr, 0, start_pos)
            break
        vcf_before = get_vcf(vcf_file, chr, before_pos, start_pos)

    vcf_df = get_vcf(vcf_file, chr, start_pos, end_pos)

    try:
        if not vcf_before.empty:
            pos_before = int(vcf_before[vcf_before['POS'].astype(int) < start_pos].iloc[-1]['POS']) - 1
            if start_pos <= pos_before + max(
                len(vcf_before.iloc[-1]['REF']) + 1,
                len(vcf_before.iloc[-1]['ALT']) + 1
            ):
                vcf_df = pd.concat(
                    [pd.DataFrame(vcf_before.iloc[-1]).T, vcf_df], ignore_index=True
                ).drop_duplicates()
            else:
                pos_before = start_pos
        else:
            pos_before = start_pos
    except Exception as err:
        st.exception(err)
        pos_before = start_pos

    # Filter to requested samples
    samples_ls = list(samples_ls)
    if not samples_ls:
        samples_ls = vcf_df.drop(['POS', 'REF', 'ALT'], axis=1).columns.tolist()
    missing = set(samples_ls) - set(vcf_df.columns)
    if missing:
        st.warning('Samples not found in VCF:\n' + '\n '.join(missing))
    samples_ls = [s for s in samples_ls if s in vcf_df.columns]
    if not samples_ls:
        st.error('No samples recognised in VCF.')
        return None, None, None, None

    vcf_df = vcf_df[['REF', 'ALT', 'POS'] + samples_ls]
    vcf_df.replace('./.', '0/0', inplace=True, regex=False)

    # No variants — return reference only
    non_ref = vcf_df[vcf_df != '0, 0'].drop(['POS', 'REF', 'ALT'], axis=1).dropna(how='all').dropna(how='all', axis=1)
    if non_ref.empty:
        ref_seq = ref_sequence_at_pos(fasta_dir, chr, start_pos, end_pos)
        ref_name = sample_dict.get('HdR', 'HdR')
        return {ref_name: ref_seq}, (start_pos, end_pos), None, {ref_name: ref_seq}

    vcf_df = vcf_df[
        (vcf_df['POS'].astype(int) >= pos_before) & (vcf_df['POS'].astype(int) < end_pos)
    ].copy()
    vcf_df.dropna(how='any', inplace=True)
    first_variant = vcf_df['POS'].sort_values().iloc[0]

    # Add reference line (HdR = all-ref alleles)
    vcf_df['HdR'] = '0, 0'
    samples_ref = samples_ls + ['HdR']
    vcf_df['POS+1'] = vcf_df['POS'].tolist()[1:] + [end_pos + 1]

    ref_seq = ref_sequence_at_pos(fasta_dir, chr, pos_before, end_pos)
    alt_table = alternative_sequence_table(vcf_df, pos_before, end_pos, ref_seq)
    alt_table.sort_values(by=['POS', 'ALT_num'], inplace=True)

    allele1 = vcf_df[samples_ref].replace(r', .', '', regex=True).astype(int)
    allele2 = vcf_df[samples_ref].replace(r'\., ', '', regex=True).astype(int)

    dict_seq, dict_align = {}, {}
    for sample in samples_ref:
        part_ref = ref_seq[:first_variant - pos_before - 1]
        seqs1 = variant_to_seq(vcf_df['POS'], allele1[sample], alt_table, part_ref)
        seqs2 = variant_to_seq(vcf_df['POS'], allele2[sample], alt_table, part_ref)
        name = sample_dict.get(sample, sample)
        dict_seq[name + '_all1'] = seqs1[0]
        dict_align[name + '_all1'] = seqs1[1]
        dict_seq[name + '_all2'] = seqs2[0]
        dict_align[name + '_all2'] = seqs2[1]
        if sample == 'HdR':
            dict_seq[name] = seqs1[0]
            dict_align[name] = seqs1[1]

    # Build the extended sample_dict that includes HdR (caller can read this back if needed)
    full_sample_dict = {**sample_dict, 'HdR': 'HdR'}
    return dict_seq, (pos_before, end_pos), descriptive_info(vcf_df, full_sample_dict), dict_align
