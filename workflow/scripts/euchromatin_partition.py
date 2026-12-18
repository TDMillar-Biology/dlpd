#!/usr/bin/env python3
"""Extract projected euchromatin and measure the remainder of main scaffolds.

BED coordinates: 0-based, half-open (as output by project_euchromatin.py).
No third-party Python packages or FASTA index required.
"""
import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

ARMS = ('X', '2L', '2R', '3L', '3R', '4')
ARM_PATTERN = re.compile(r'^(?:chr)?(X|2L|2R|3L|3R|4)(?=$|[_:.\-])', re.I)
COLUMNS = ('strain', 'chromosome', 'scaffold', 'scaffold_bp',
           'euchromatin_bp', 'euchromatin_nonN_bp',
           'outside_euchromatin_bp', 'outside_euchromatin_nonN_bp',
           'outside_euchromatin_N_bp', 'intervals', 'status')


def arm_from_name(name):
    match = ARM_PATTERN.match(name)
    return match.group(1).upper() if match else None


def read_bed(path):
    result = defaultdict(list)
    with open(path) as handle:
        for lineno, line in enumerate(handle, 1):
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.split()
            if len(parts) < 3:
                raise ValueError(f'{path}:{lineno}: expected at least 3 BED columns')
            chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            if start < 0 or end <= start:
                raise ValueError(f'{path}:{lineno}: invalid interval {start}-{end}')
            result[chrom].append((start, end))
    return result


def merge_intervals(intervals, length, chrom):
    merged = []
    for start, end in sorted(intervals):
        if end > length:
            raise ValueError(f'{chrom}: BED end {end} exceeds scaffold size {length}')
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def read_fasta(path):
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(chunks)
                name, chunks = line[1:].split()[0], []
            elif name is not None:
                chunks.append(line.strip())
        if name is not None:
            yield name, ''.join(chunks)


def report_failed_boundaries(path):
    """Return arms for which projected boundaries did not map successfully."""
    bad = set()
    if not path:
        return bad
    with open(path, newline='') as handle:
        for record in csv.DictReader(handle, delimiter='\t'):
            arm = arm_from_name(record['ref_chr'])
            if arm and record['interval_status'] != 'mapped':
                bad.add(arm)
    return bad


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fasta', required=True)
    parser.add_argument('--bed', required=True)
    parser.add_argument('--strain', required=True)
    parser.add_argument('--out-fasta', required=True)
    parser.add_argument('--out-tsv', required=True)
    parser.add_argument('--boundaries', help='Optional projected boundaries TSV for validation')
    args = parser.parse_args()

    bed = read_bed(args.bed)
    failed_arms = report_failed_boundaries(args.boundaries)
    found_bed_names = set()
    records = []
    seen_names = set()

    for filename in (args.out_fasta, args.out_tsv):
        Path(filename).parent.mkdir(parents=True, exist_ok=True)

    with open(args.out_fasta, 'w') as out_fasta:
        for name, sequence in read_fasta(args.fasta):
            if name in seen_names:
                raise ValueError(f'Duplicate sequence ID in FASTA: {name}')
            seen_names.add(name)
            seq_len = len(sequence)
            intervals = merge_intervals(bed.get(name, []), seq_len, name)
            if intervals:
                found_bed_names.add(name)
            eu_bp = eu_nonN = 0
            for index, (start, end) in enumerate(intervals, 1):
                fragment = sequence[start:end]
                eu_bp += len(fragment)
                eu_nonN += len(fragment) - fragment.upper().count('N')
                out_fasta.write(f'>{name}|euchromatin_{index}|{start + 1}-{end}\n')
                for pos in range(0, len(fragment), 80):
                    out_fasta.write(fragment[pos:pos+80] + '\n')
            non_eu_bp = seq_len - eu_bp
            total_nonN = seq_len - sequence.upper().count('N')
            non_eu_nonN = total_nonN - eu_nonN
            non_eu_N = non_eu_bp - non_eu_nonN
            arm = arm_from_name(name)
            if arm:
                status = ('unmapped_boundary' if arm in failed_arms else
                          'ok' if intervals else 'missing_euchromatin_interval')
                records.append(dict(strain=args.strain, chromosome=arm, scaffold=name,
                                    scaffold_bp=seq_len,
                                    euchromatin_bp=eu_bp if status == 'ok' else 'NA',
                                    euchromatin_nonN_bp=eu_nonN if status == 'ok' else 'NA',
                                    outside_euchromatin_bp=non_eu_bp if status == 'ok' else 'NA',
                                    outside_euchromatin_nonN_bp=non_eu_nonN if status == 'ok' else 'NA',
                                    outside_euchromatin_N_bp=non_eu_N if status == 'ok' else 'NA',
                                    intervals=len(intervals), status=status))

    missing = set(bed) - found_bed_names
    if missing:
        raise ValueError(f'BED intervals on missing FASTA sequences: {sorted(missing)}')

    # Same definition as compare_scaffolds.py: largest sequence matching each arm.
    selected = {}
    for record in records:
        arm = record['chromosome']
        if arm not in selected or record['scaffold_bp'] > selected[arm]['scaffold_bp']:
            selected[arm] = record

    with open(args.out_tsv, 'w', newline='') as output:
        writer = csv.DictWriter(output, fieldnames=COLUMNS, delimiter='\t')
        writer.writeheader()
        for arm in ARMS:
            if arm not in selected:
                writer.writerow(dict(strain=args.strain, chromosome=arm,
                                     scaffold='NA', scaffold_bp='NA',
                                     euchromatin_bp='NA', euchromatin_nonN_bp='NA',
                                     outside_euchromatin_bp='NA', outside_euchromatin_nonN_bp='NA',
                                     outside_euchromatin_N_bp='NA', intervals=0,
                                     status='missing_main_scaffold'))
            else:
                writer.writerow(selected[arm])
                if selected[arm]['status'] != 'ok':
                    print(f"WARNING {args.strain} {arm}: {selected[arm]['status']}",
                          file=sys.stderr)

    print(f'{args.strain}: extracted euchromatin for {len(found_bed_names)} FASTA records')
    print(f'Main-arm table: {args.out_tsv}')


if __name__ == '__main__':
    main()
