"""
gwas_utils.py
Business logic for GWAS analysis: data loading, SNP selection, LD computation.
"""
import os
import glob
import numpy as np
import pandas as pd
import streamlit as st
from pathlib import Path


def load_gwas_file(flexlmm_dir, gwas_file, phenotype, chr):
    """
    Load GWAS results from either a flexlmm directory structure or a direct file.

    Args:
        flexlmm_dir: path to flexlmm output directory
                     (expects gwas/{phenotype}/input_{chr}_{phenotype}.gwas.tsv.gz).
        gwas_file:   path to any GWAS results file with the same column format.
                     Takes priority over flexlmm_dir when non-empty.
        phenotype:   phenotype name (used for flexlmm_dir lookup).
        chr:         chromosome number (used to filter when gwas_file is provided
                     and contains a 'chr' column).

    Returns:
        DataFrame with columns chr, pos, ref, alt, lrt_p, lrt_df, lrt_chisq, beta,
        plus computed log_p and selected (='False').
    """
    if gwas_file:
        df = pd.read_table(gwas_file)
        if 'chr' in df.columns:
            df = df[df['chr'] == chr]
    else:
        path = os.path.join(
            flexlmm_dir, 'gwas', phenotype,
            f'input_{chr}_{phenotype}.gwas.tsv.gz'
        )
        df = pd.read_table(path)
    df['log_p'] = -np.log10(df['lrt_p'])
    df['selected'] = 'False'
    return df


def list_phenotypes(flexlmm_dir):
    """Return sorted list of phenotypes available in a flexlmm directory."""
    pattern = os.path.join(flexlmm_dir, 'gwas', '*', '*.gwas*')
    return sorted({Path(f).parent.name for f in glob.glob(pattern)})


@st.cache_data()
def lead_snp(df, finemapping=0):
    """
    Iterative finemapping: identify lead SNPs separated by at least `finemapping` bp.

    Returns:
        List of positions of lead SNPs.
    """
    if finemapping <= 0:
        return []
    df = df.copy()
    df['distance_lead'] = None
    df['lead'] = 'False'
    lead = df.loc[df['lrt_p'].idxmin(), 'pos']
    while df[df['distance_lead'].isna()].shape[0] != 0:
        try:
            df.loc[df['pos'] == lead, 'lead'] = 'True'
            window = (df['pos'] >= lead - finemapping) & (df['pos'] <= lead + finemapping) & df['distance_lead'].isna()
            df.loc[window, 'distance_lead'] = df.loc[window, 'pos'] - lead
            min_idx = df[df['distance_lead'].isna()]['lrt_p'].idxmin()
            lead = df.loc[min_idx, 'pos']
        except Exception:
            break
    return df[df['lead'] == 'True']['pos'].tolist()


@st.cache_data()
def select_highest(df, thresh, num):
    """
    Select the top `num` SNPs with p-value below `thresh`.

    Returns:
        List of positions.
    """
    if num > 0:
        return df[df['lrt_p'] < thresh].sort_values('lrt_p').head(num)['pos'].tolist()
    return []


@st.cache_data()
def get_vcf(vcf_file, chr, pos_ls):
    """
    Fetch genotypes for specific positions from a VCF file.

    Returns:
        Melted DataFrame with columns pos, ref, alt, variable (sample), genotype, id.
        Empty DataFrame if no data found.
    """
    pos_ls = list(pos_ls)
    vcf_df = pd.DataFrame(index=pos_ls)
    try:
        from pysam import VariantFile
        reader = VariantFile(vcf_file)
        for pos in pos_ls:
            for rec in reader.fetch(str(chr), int(pos) - 1, int(pos)):
                info = {'pos': rec.pos, 'ref': rec.ref, 'alt': rec.alts[0]}
                info.update({rec.samples[s].name: str(rec.samples[s]['GT'])
                              for _, s in enumerate(rec.samples)})
                vcf_df = pd.concat([vcf_df, pd.DataFrame(info, index=[pos])])
    except ModuleNotFoundError:
        import vcf as pyvcf
        reader = pyvcf.Reader(filename=vcf_file)
        for pos in pos_ls:
            for rec in reader.fetch(str(chr), int(pos) - 1, int(pos)):
                info = {'pos': rec.POS, 'ref': rec.REF, 'alt': rec.ALT[0]}
                info.update({rec.samples[s].sample: str(rec.samples[s]['GT'])
                              for s, _ in enumerate(rec.samples)})
                vcf_df = pd.concat([vcf_df, pd.DataFrame(info, index=[pos])])
    try:
        vcf_df.drop_duplicates(inplace=True)
        vcf_df.dropna(inplace=True, how='all')
        vcf_df = vcf_df.melt(id_vars=['pos', 'ref', 'alt'], value_name='genotype')
        vcf_df['id'] = vcf_df['variable'].str.rsplit('lane1', n=1, expand=True)[1]
        return vcf_df
    except Exception:
        return pd.DataFrame()


def locus_correlation(df):
    """
    Compute pairwise squared correlation (LD r²) between loci.

    Args:
        df: DataFrame with loci as rows and samples as columns (genotype scores).

    Returns:
        Correlation DataFrame (loci × loci).
    """
    return df.transpose().corr().pow(2)
