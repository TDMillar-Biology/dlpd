
#!/usr/bin/env python3

import csv
import re
import subprocess
from pathlib import Path

fastas = {
    "ISO1": "data/reference_genomes/ISO1-r6/ISO1-r6.58.fasta",
    "BL25211": "results/BL25211/scaffold/BL25211.scaffolded.fasta",
    "BL3605": "results/BL3605/scaffold/BL3605.scaffolded.fasta",
    "BL36303": "results/BL36303/scaffold/BL36303.scaffolded.fasta",
    "BL36304": "results/BL36304/scaffold/BL36304.scaffolded.fasta",
    "BL54591": "results/BL54591/scaffold/BL54591.scaffolded.fasta",
    "BL5905": "results/BL5905/scaffold/BL5905.scaffolded.fasta",
    "BL5": "results/BL5/scaffold/BL5.scaffolded.fasta",
    "BL64349": "results/BL64349/scaffold/BL64349.scaffolded.fasta",
}

arms = ["X", "2L", "2R", "3L", "3R", "4", "Y"]
pattern = re.compile(
    r"^(?:chr)?(2L|2R|3L|3R|X|4|Y)(?=$|[_:.\-])",
    re.IGNORECASE
)

outdir = Path("results/aggregate/tables")
outdir.mkdir(parents=True, exist_ok=True)

all_rows = []
main = {}

for strain, fasta in fastas.items():
    fasta = Path(fasta)

    if not fasta.exists():
        raise FileNotFoundError(fasta)

    subprocess.run(
        ["samtools", "faidx", str(fasta)],
        check=True
    )

    with open(f"{fasta}.fai") as handle:
        for line in handle:
            name, length, *_ = line.rstrip("\n").split("\t")
            length = int(length)

            all_rows.append([
                strain, name, length, round(length / 1e6, 3)
            ])

            match = pattern.match(name)
            if not match:
                continue

            arm = match.group(1).upper()
            key = (strain, arm)

            # Retain largest sequence matching each chromosome arm.
            if key not in main or length > main[key][0]:
                main[key] = (length, name)

# Full sequence-length table
with open(outdir / "all_scaffold_sizes.tsv", "w") as f:
    writer = csv.writer(f, delimiter="\t")
    writer.writerow(["strain", "scaffold", "length_bp", "length_Mb"])
    writer.writerows(all_rows)

# Wide comparison table
header = ["chromosome"] + list(fastas)

rows = []
for arm in arms:
    row = [arm]
    for strain in fastas:
        record = main.get((strain, arm))
        row.append(f"{record[0] / 1e6:.3f}" if record else "NA")
    rows.append(row)

with open(outdir / "main_scaffold_sizes.tsv", "w") as f:
    writer = csv.writer(f, delimiter="\t")
    writer.writerow(header)
    writer.writerows(rows)

print("\t".join(header))
for row in rows:
    print("\t".join(row))

print(f"\nSaved tables to {outdir}")
