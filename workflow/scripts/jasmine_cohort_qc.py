#!/usr/bin/env python3
"""Validate Jasmine SUPP_VEC and summarize cohort SV sharing and TE association."""
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


def info_parse(raw):
    info = {}
    for field in raw.split(';'):
        if '=' in field:
            k, v = field.split('=', 1)
            info[k] = v
        elif field and field != '.':
            info[field] = True
    return info


def write_tsv(path, columns, rows):
    with open(path, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(columns)
        writer.writerows(rows)


def main(vcf, file_list, summary_path, private_path, te_path, report_path):
    sample_paths = [s.strip() for s in Path(file_list).read_text().splitlines() if s.strip()]
    samples = [Path(p).name.removesuffix('.svmu2.euchromatin.vcf') for p in sample_paths]
    if not samples or len(set(samples)) != len(samples):
        raise ValueError(f'Missing or repeated sample names in {file_list}: {samples}')
    n = len(samples)
    by_support = Counter()
    by_type = Counter()
    private = Counter()
    sample_total = Counter()
    te_counts = Counter()
    te_by_support = Counter()
    failures = []
    records = 0

    with open(vcf) as stream:
        for lineno, line in enumerate(stream, 1):
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 8:
                failures.append(f'line {lineno}: fewer than eight VCF columns')
                continue
            chrom, pos, vid = fields[:3]
            info = info_parse(fields[7])
            vec = str(info.get('SUPP_VEC', ''))
            try:
                supp = int(info['SUPP'])
            except (KeyError, ValueError, TypeError):
                failures.append(f'{chrom}:{pos}:{vid}: missing or invalid SUPP')
                continue
            if len(vec) != n or any(x not in '01' for x in vec):
                failures.append(f'{chrom}:{pos}:{vid}: invalid SUPP_VEC {vec!r} (expected {n} binary digits)')
                continue
            if vec.count('1') != supp:
                failures.append(f'{chrom}:{pos}:{vid}: SUPP={supp}, vector sum={vec.count("1")}')
                continue
            if not 1 <= supp <= n:
                failures.append(f'{chrom}:{pos}:{vid}: invalid support {supp}')
                continue
            records += 1
            svtype = str(info.get('SVTYPE', 'UNKNOWN'))
            by_support[supp] += 1
            by_type[svtype] += 1
            for i, bit in enumerate(vec):
                if bit == '1':
                    sample_total[(samples[i], svtype)] += 1
            if supp == 1:
                private[(samples[vec.index('1')], svtype)] += 1
            # Conservative, explicit representative-call marker interpretation.
            te = ('TE' in info or 'TE_PRESENCE' in info or
                  str(info.get('SVSUBTYPE', '')).upper() == 'POLYMORPHIC_TE' or
                  'RTE_PASS' in info or 'QTE_PASS' in info)
            if svtype in ('INS', 'DEL'):
                group = 'singleton' if supp == 1 else 'shared'
                te_counts[(svtype, group, te)] += 1
                te_by_support[(svtype, supp, te)] += 1

    if failures:
        raise ValueError(f'{len(failures)} malformed/inconsistent records (first 15):\n' + '\n'.join(failures[:15]))

    total = records
    summary_rows = [['total_clusters', 'ALL', total], ['samples', 'ALL', n],
                    ['invalid_support_vectors', 'ALL', 0]]
    summary_rows += [['support_count', str(k), by_support[k]] for k in range(1, n + 1)]
    summary_rows += [['svtype', typ, count] for typ, count in sorted(by_type.items())]
    write_tsv(summary_path, ['metric', 'category', 'count'], summary_rows)

    private_rows = []
    for sample in samples:
        for typ in sorted(by_type):
            p = private[(sample, typ)]
            detected = sample_total[(sample, typ)]
            private_rows.append([sample, typ, p, detected, f'{100*p/detected:.2f}' if detected else 'NA'])
        p = sum(private[(sample, typ)] for typ in by_type)
        detected = sum(sample_total[(sample, typ)] for typ in by_type)
        private_rows.append([sample, 'ALL', p, detected, f'{100*p/detected:.2f}' if detected else 'NA'])
    write_tsv(private_path,
              ['strain', 'SVTYPE', 'singleton_clusters', 'detected_clusters', 'singleton_pct_of_detected'],
              private_rows)

    te_rows = []
    for typ in ('INS', 'DEL', 'ALL_INS_DEL'):
        for group in ('singleton', 'shared'):
            if typ == 'ALL_INS_DEL':
                yes = sum(te_counts[(t, group, True)] for t in ('INS', 'DEL'))
                no = sum(te_counts[(t, group, False)] for t in ('INS', 'DEL'))
            else:
                yes = te_counts[(typ, group, True)]
                no = te_counts[(typ, group, False)]
            count = yes + no
            te_rows.append([typ, group, count, yes, no,
                            f'{100*yes/count:.2f}' if count else 'NA'])
    write_tsv(te_path,
              ['SVTYPE', 'sharing', 'clusters', 'TE_associated', 'not_TE_associated', 'TE_pct'], te_rows)

    with open(report_path, 'w') as report:
        report.write('# Jasmine 11-strain cohort QC\n\n')
        report.write(f'- Samples: **{n}** ({", ".join(samples)})\n')
        report.write(f'- Validated merged SV clusters: **{total:,}**\n')
        report.write(f'- Invalid support vectors: **0**\n')
        report.write(f'- Singleton clusters: **{by_support[1]:,}** ({100*by_support[1]/total:.1f}%)\n\n' if total else '- Singleton clusters: 0\n\n')
        report.write('## Sharing spectrum\n\n| Supporting strains | Clusters |\n|---:|---:|\n')
        for k in range(1, n+1):
            report.write(f'| {k} | {by_support[k]:,} |\n')
        report.write('\n## SV types\n\n| Type | Clusters |\n|---|---:|\n')
        for typ, count in sorted(by_type.items()):
            report.write(f'| {typ} | {count:,} |\n')
        report.write('\n## Representative-record TE association\n\n')
        report.write('| Type | Sharing | Total | TE-associated | TE % |\n|---|---|---:|---:|---:|\n')
        for typ, sharing, num, yes, no, pct in te_rows:
            report.write(f'| {typ} | {sharing} | {num:,} | {yes:,} | {pct} |\n')
        report.write('\n**Interpretation:** TE status reflects SVMU2 INFO annotations on the representative merged VCF record, not all original calls in each Jasmine cluster. A non-TE label means no marker was found, not proof that the event is unrelated to TEs. Singletons mean detected in one input callset, not verified population-private alleles.\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--vcf', required=True)
    parser.add_argument('--samples', required=True, help='Jasmine input file list in SUPP_VEC order')
    parser.add_argument('--summary', required=True)
    parser.add_argument('--private', required=True)
    parser.add_argument('--te', required=True)
    parser.add_argument('--report', required=True)
    args = parser.parse_args()
    main(args.vcf, args.samples, args.summary, args.private, args.te, args.report)
