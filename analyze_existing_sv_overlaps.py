#!/usr/bin/env python3
"""Summarize existing BL36303/BL36304 expression-candidate and BEDTools -wao outputs.

Requires pandas and numpy. Does not run Snakemake, bedtools, or DESeq2.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

STRAINS = ('BL36303', 'BL36304')


def read_hits(path):
    # BED6 followed by VCF columns: CHROM is column 7 (0-based index 6),
    # POS column 8, ID column 9, ALT column 11. -wao adds overlap length last.
    t = pd.read_csv(path, sep='\t', header=None, dtype=str,
                    keep_default_na=False, usecols=[3, 6, 7, 8, 10])
    t.columns = ['Geneid', 'sv_chrom', 'sv_pos', 'sv_id', 'sv_alt']
    genes = set(t['Geneid'])
    hits = t.loc[(t.sv_chrom != '.') & (t.sv_chrom != '')].copy()
    hits['variant_key'] = (hits.sv_chrom + ':' + hits.sv_pos + ':'
                           + hits.sv_id + ':' + hits.sv_alt)
    by_gene = hits.groupby('Geneid')['variant_key'].agg(lambda x: set(x))
    return genes, by_gene.to_dict()


def read_data(expression, overlap_root):
    df = pd.read_csv(expression, sep='\t')
    required = {'Geneid', *STRAINS}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f'Expression TSV lacks columns: {sorted(missing)}')
    if df.Geneid.duplicated().any():
        raise ValueError('Expression Geneid must be unique')

    sets = {}
    covered = None
    for strain in STRAINS:
        for region, suffix in [('body', 'slop0'), ('padded', 'slop5000')]:
            file = Path(f'{overlap_root}_{suffix}') / f'{strain}.overlaps.tsv'
            if not file.is_file():
                raise FileNotFoundError(file)
            genes, hits = read_hits(file)
            covered = genes if covered is None else covered & genes
            sets[(strain, region)] = hits

    n_before = len(df)
    df = df.loc[df.Geneid.isin(covered)].copy()
    print(f'Candidate genes in expression table: {n_before}')
    print(f'Candidate genes present in all four overlap files: {len(df)}')
    print(f'Excluded for missing gene overlap data: {n_before - len(df)}')

    for strain in STRAINS:
        bod = sets[(strain, 'body')]
        pad = sets[(strain, 'padded')]
        df[f'body_n_{strain}'] = df.Geneid.map(lambda g: len(bod.get(g, set())))
        df[f'flank_n_{strain}'] = df.Geneid.map(
            lambda g: len(pad.get(g, set()) - bod.get(g, set())))
        df[f'near5kb_n_{strain}'] = df.Geneid.map(lambda g: len(pad.get(g, set())))
        df[f'body_sv_{strain}'] = (df[f'body_n_{strain}'] > 0).astype(int)
        df[f'near5kb_sv_{strain}'] = (df[f'near5kb_n_{strain}'] > 0).astype(int)
        df[f'flank_only_sv_{strain}'] = ((df[f'body_n_{strain}'] == 0)
                                             & (df[f'flank_n_{strain}'] > 0)).astype(int)
        df[f'category_{strain}'] = np.select(
            [df[f'body_sv_{strain}'].eq(1), df[f'flank_only_sv_{strain}'].eq(1)],
            ['gene_body', 'flank_only'], default='none')

        anomalous = sum(not bod.get(g, set()).issubset(pad.get(g, set()))
                        for g in df.Geneid)
        if anomalous:
            print(f'WARNING: {anomalous} genes in {strain} have body hits absent from padded hits')

    a, b = STRAINS
    for strain in STRAINS:
        df[strain] = pd.to_numeric(df[strain], errors='raise')
        if (df[strain] < 0).any():
            raise ValueError(f'Negative normalized expression in {strain}')
    df['log2FC_36303_vs_36304'] = np.log2((df[a] + 1) / (df[b] + 1))
    df['abs_log2FC'] = df['log2FC_36303_vs_36304'].abs()

    for type_ in ('body', 'near5kb'):
        x, y = df[f'{type_}_sv_{a}'], df[f'{type_}_sv_{b}']
        df[f'{type_}_discordant'] = (x != y).astype(int)
        df[f'{type_}_carrier_minus_noncarrier_log2'] = np.where(
            x != y, np.where(x == 1, df['log2FC_36303_vs_36304'],
                              -df['log2FC_36303_vs_36304']), np.nan)

    return df


def write_summary(df, target):
    a, b = STRAINS
    lines = [f'Genes included: {len(df):,}',
             'Source: previously selected BL36303 vs BL36304 expression candidates (not all genes).',
             'Zero = no SV call observed in original SVMU2 overlap, not confirmed reference genotype.',
             '']
    for kind in ('body', 'near5kb'):
        x, y = df[f'{kind}_sv_{a}'], df[f'{kind}_sv_{b}']
        carrier_effect = df.loc[df[f'{kind}_discordant'] == 1,
                                f'{kind}_carrier_minus_noncarrier_log2']
        lines.extend([
            f'{kind.upper()} BURDEN',
            f'  Neither: {int(((x==0)&(y==0)).sum()):,}',
            f'  Both: {int(((x==1)&(y==1)).sum()):,}',
            f'  {a} only: {int(((x==1)&(y==0)).sum()):,}',
            f'  {b} only: {int(((x==0)&(y==1)).sum()):,}',
            f'  Discordant genes: {len(carrier_effect):,}',
            f'  Median carrier-minus-noncarrier log2 expression: '
            + (f'{carrier_effect.median():.3f}' if len(carrier_effect) else 'NA'),
            f'  Fraction with higher expression in SV carrier: '
            + (f'{(carrier_effect > 0).mean():.3f}' if len(carrier_effect) else 'NA'),
            '',
        ])
    target.write_text('\n'.join(lines) + '\n')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--expression', type=Path,
                    default=Path('../dlpd_rna/results/expression/BL36303_vs_BL36304_candidates.tsv'))
    ap.add_argument('--overlap-root', type=Path,
                    default=Path('results/expression_variant_overlap/BL36303_vs_BL36304'))
    ap.add_argument('--outdir', type=Path,
                    default=Path('results/expression_variant_overlap/exploratory'))
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    df = read_data(args.expression, args.overlap_root)
    outfile = args.outdir / 'BL36303_vs_BL36304.sv_burden_candidates.tsv'
    summary = args.outdir / 'BL36303_vs_BL36304.sv_burden_summary.txt'
    df.to_csv(outfile, sep='\t', index=False, na_rep='NA')
    write_summary(df, summary)
    print(f'Wrote {outfile}')
    print(f'Wrote {summary}')
    print(summary.read_text())


if __name__ == '__main__':
    main()
