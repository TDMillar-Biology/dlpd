#!/usr/bin/env python3
"""Create ISO1-vs-strain wide tables from euchromatin_partition.py outputs."""
import argparse
import csv
from pathlib import Path

ARMS = ('X', '2L', '2R', '3L', '3R', '4')
METRICS = {
    'euchromatin_main_scaffold_sizes.tsv': 'euchromatin_bp',
    'outside_euchromatin_main_scaffold_sizes.tsv': 'outside_euchromatin_bp',
    'outside_euchromatin_nonN_main_scaffold_sizes.tsv': 'outside_euchromatin_nonN_bp',
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables', required=True, nargs='+')
    parser.add_argument('--outdir', required=True)
    args = parser.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    data = {}
    for filename in args.tables:
        with open(filename, newline='') as handle:
            for rec in csv.DictReader(handle, delimiter='\t'):
                strain, arm = rec['strain'], rec['chromosome']
                if (strain, arm) in data:
                    raise ValueError(f'Duplicate {strain}/{arm} in {filename}')
                data[(strain, arm)] = rec

    strains = ['ISO1'] + sorted({strain for strain, _ in data if strain != 'ISO1'})
    if 'ISO1' not in {strain for strain, _ in data}:
        raise ValueError('ISO1 reference table is required')

    for filename, metric in METRICS.items():
        header = ['chromosome'] + strains
        output_rows = []
        for arm in ARMS:
            row = [arm]
            for strain in strains:
                rec = data.get((strain, arm))
                val = rec.get(metric, 'NA') if rec and rec['status'] == 'ok' else 'NA'
                row.append(f'{int(val)/1e6:.3f}' if val != 'NA' else 'NA')
            output_rows.append(row)

        # Summarize only when all six chromosomes have valid measurements.
        total_row = ['TOTAL_6_ARMS']
        for strain in strains:
            vals = [data.get((strain, arm)) for arm in ARMS]
            if all(rec and rec['status'] == 'ok' and rec[metric] != 'NA' for rec in vals):
                total_row.append(f'{sum(int(rec[metric]) for rec in vals)/1e6:.3f}')
            else:
                total_row.append('NA')
        output_rows.append(total_row)

        with open(outdir / filename, 'w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t')
            writer.writerow(header)
            writer.writerows(output_rows)

        print(f'\n{filename}  (Mb)')
        print('\t'.join(header))
        for row in output_rows:
            print('\t'.join(row))

    # Explicit bp difference in assembled non-N sequence outside projected euchromatin.
    filename = outdir / 'outside_euchromatin_nonN_gain_vs_ISO1.tsv'
    with open(filename, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['strain', 'chromosome', 'ISO1_nonN_Mb', 'strain_nonN_Mb',
                         'gain_nonN_Mb'])
        for strain in strains[1:]:
            for arm in (*ARMS, 'TOTAL_6_ARMS'):
                arms = ARMS if arm == 'TOTAL_6_ARMS' else (arm,)
                ref = [data.get(('ISO1', c)) for c in arms]
                qry = [data.get((strain, c)) for c in arms]
                valid = all(r and q and r['status']=='ok' and q['status']=='ok'
                            for r, q in zip(ref, qry))
                if valid:
                    a = sum(int(r['outside_euchromatin_nonN_bp']) for r in ref)/1e6
                    b = sum(int(q['outside_euchromatin_nonN_bp']) for q in qry)/1e6
                    writer.writerow([strain, arm, f'{a:.3f}', f'{b:.3f}', f'{b-a:+.3f}'])
                else:
                    writer.writerow([strain, arm, 'NA', 'NA', 'NA'])
    print(f'\nWrote: {filename}')


if __name__ == '__main__':
    main()
