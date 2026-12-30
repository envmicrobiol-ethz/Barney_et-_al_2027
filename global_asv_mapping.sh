#!/bin/bash

module load python/3.11

set -euo pipefail

# Usage: bash map_global_asvs.sh /path/to/comparison_dir
COMP_DIR="${1:-.}"
OUT_DIR="${COMP_DIR}/asv_global"
mkdir -p "$OUT_DIR"

python3 - "$COMP_DIR" "$OUT_DIR" << 'PYEOF'
from collections import defaultdict
import csv
import glob
import os
import sys

comp_dir, out_dir = sys.argv[1:3]

def read_fasta(path):
    seqs = {}
    curr_id = None
    chunks = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if curr_id is not None:
                    seqs[curr_id] = "".join(chunks).upper().replace("U", "T")
                curr_id = line[1:].split()[0].split(";")[0]
                chunks = []
            else:
                chunks.append(line)
        if curr_id is not None:
            seqs[curr_id] = "".join(chunks).upper().replace("U", "T")
    return seqs

def find_matching_fasta(ds_dir, target_asvs):
    search_dirs = [os.path.join(ds_dir, "2_processed_updated"), ds_dir]
    candidates = []
    for d in search_dirs:
        if os.path.isdir(d):
            for ext in ("*.fa", "*.fasta", "*.fna"):
                candidates.extend(glob.glob(os.path.join(d, ext)))
    best_path = None
    best_overlap = 0
    for path in sorted(set(candidates)):
        seqs = read_fasta(path)
        overlap = len(target_asvs & set(seqs.keys()))
        if overlap > best_overlap:
            best_overlap = overlap
            best_path = path
    return best_path, best_overlap

# 1. Discover all post-filter integer count CSVs
csv_files = sorted(
    p for p in glob.glob(os.path.join(comp_dir, "*", "*_clean_counts*.csv"))
    if os.path.basename(os.path.dirname(p)) != "asv_global"
)
if not csv_files:
    raise FileNotFoundError(f"No *_clean_counts*.csv files found under {comp_dir}")

print(f"Found {len(csv_files)} post-filter count tables:")

all_samples = []                   # Ordered list of sample names
seq_counts = defaultdict(dict)     # seq -> {sample_name: int_count}
seq_tax = {}                       # seq -> [domain..species]
seq_local_ids = defaultdict(list)  # seq -> ["DatasetTag:ASV1", ...]
genus_counts = defaultdict(dict)   # genus_key -> {sample_name: int_count}
all_lengths = set()

tax_ranks = ["domain", "phylum", "class", "order", "family", "genus", "species"]

for csv_path in csv_files:
    ds_dir = os.path.dirname(csv_path)
    ds_tag = os.path.splitext(os.path.basename(csv_path))[0].replace("_clean_counts", "")

    with open(csv_path, "r", newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        sample_cols = header[8:]
        rows = [r for r in reader if r]

    local_asvs = {r[0].strip() for r in rows}
    fasta_path, overlap = find_matching_fasta(ds_dir, local_asvs)
    if fasta_path is None or overlap == 0:
        raise FileNotFoundError(f"Could not find an ASV FASTA matching {csv_path} in {ds_dir}")

    asv_seqs = read_fasta(fasta_path)
    lengths = sorted({len(asv_seqs[a]) for a in local_asvs if a in asv_seqs})
    all_lengths.update(lengths)

    print(
        f"  - {ds_tag}: {len(sample_cols)} samples, {len(rows)} ASVs | "
        f"FASTA={os.path.basename(fasta_path)} (seq lengths: {lengths[0]}..{lengths[-1]} bp)"
    )

    dup_cols = set(all_samples) & set(sample_cols)
    if dup_cols:
        raise ValueError(f"Duplicate sample names detected in {ds_tag}: {sorted(dup_cols)[:5]}")
    all_samples.extend(sample_cols)

    missing_seqs = 0
    for r in rows:
        local_id = r[0].strip()
        ranks = [x.strip() for x in r[1:8]]
        ranks += [""] * (7 - len(ranks))
        if any("chloroplast" in x.lower() or "mitochondri" in x.lower() for x in ranks):
            continue
        vals = [int(round(float(x))) for x in r[8:]]

        # Genus-level counts (Domain..Genus)
        g_key = tuple(ranks[:6])
        for s_col, val in zip(sample_cols, vals):
            if val > 0:
                genus_counts[g_key][s_col] = genus_counts[g_key].get(s_col, 0) + val

        seq = asv_seqs.get(local_id)
        if not seq:
            missing_seqs += 1
            continue

        seq_local_ids[seq].append(f"{ds_tag}:{local_id}")
        if seq not in seq_tax or sum(bool(x) for x in ranks) > sum(bool(x) for x in seq_tax[seq]):
            seq_tax[seq] = ranks

        for s_col, val in zip(sample_cols, vals):
            if val > 0:
                seq_counts[seq][s_col] = seq_counts[seq].get(s_col, 0) + val

    if missing_seqs:
        print(f"    WARNING: {missing_seqs} ASVs in {ds_tag} were missing from {fasta_path}")

# 2. Sort Global ASVs by total post-filter read count
sorted_seqs = sorted(
    seq_counts.keys(),
    key=lambda s: sum(seq_counts[s].values()),
    reverse=True,
)

shared_exact = sum(
    1 for s in sorted_seqs
    if len({item.split(":")[0] for item in seq_local_ids[s]}) >= 2
)
print(f"\nTotal unique exact Global ASVs: {len(sorted_seqs)}")
print(f"Exact Global ASVs shared across >=2 datasets: {shared_exact}")

# 3. Write exact Global ASV integer count matrix
global_counts_csv = os.path.join(out_dir, "global_asv_counts.csv")
with open(global_counts_csv, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["Global_ASV"] + tax_ranks + all_samples)
    for i, seq in enumerate(sorted_seqs, start=1):
        g_id = f"Global_ASV{i}"
        s_map = seq_counts[seq]
        writer.writerow([g_id] + seq_tax[seq] + [s_map.get(s, 0) for s in all_samples])

# 4. Write lookup table & Global ASV FASTA
lookup_tsv = os.path.join(out_dir, "global_asv_lookup.tsv")
global_fa = os.path.join(out_dir, "global_asv.fasta")
with open(lookup_tsv, "w", newline="") as f_tsv, open(global_fa, "w") as f_fa:
    writer = csv.writer(f_tsv, delimiter="\t")
    writer.writerow(["Global_ASV", "seq_length", "n_datasets", "datasets", "local_asv_ids", "sequence"])
    for i, seq in enumerate(sorted_seqs, start=1):
        g_id = f"Global_ASV{i}"
        ds_list = sorted({item.split(":")[0] for item in seq_local_ids[seq]})
        writer.writerow([
            g_id,
            len(seq),
            len(ds_list),
            ",".join(ds_list),
            ",".join(seq_local_ids[seq]),
            seq,
        ])
        f_fa.write(f">{g_id}\n{seq}\n")

# 5. Build a common-length trimmed count table if read lengths differ slightly
min_len = min(all_lengths)
max_len = max(all_lengths)
if min_len != max_len and min_len >= 150:
    trim_counts = defaultdict(dict)
    trim_tax = {}
    trim_ds = defaultdict(set)
    for seq in sorted_seqs:
        t_seq = seq[:min_len]
        if t_seq not in trim_tax or sum(bool(x) for x in seq_tax[seq]) > sum(bool(x) for x in trim_tax[t_seq]):
            trim_tax[t_seq] = seq_tax[seq]
        for item in seq_local_ids[seq]:
            trim_ds[t_seq].add(item.split(":")[0])
        for s_col, val in seq_counts[seq].items():
            trim_counts[t_seq][s_col] = trim_counts[t_seq].get(s_col, 0) + val

    shared_trimmed = sum(1 for t_seq in trim_counts if len(trim_ds[t_seq]) >= 2)
    print(f"Length-trimmed ({min_len} bp) Global ASVs shared across >=2 datasets: {shared_trimmed}")

    if shared_trimmed > shared_exact:
        trim_csv = os.path.join(out_dir, f"global_asv_trimmed_{min_len}bp_counts.csv")
        sorted_trim = sorted(trim_counts.keys(), key=lambda s: sum(trim_counts[s].values()), reverse=True)
        with open(trim_csv, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["Global_ASV"] + tax_ranks + all_samples)
            for i, t_seq in enumerate(sorted_trim, start=1):
                s_map = trim_counts[t_seq]
                writer.writerow([f"Global_TrimASV{i}"] + trim_tax[t_seq] + [s_map.get(s, 0) for s in all_samples])
        print(f"  -> Wrote length-harmonized count table: {trim_csv}")

# 6. Write Genus-level integer count matrix
genus_csv = os.path.join(out_dir, "global_genus_counts.csv")
sorted_genera = sorted(
    genus_counts.keys(),
    key=lambda g: sum(genus_counts[g].values()),
    reverse=True,
)
with open(genus_csv, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(tax_ranks[:6] + all_samples)
    for g_key in sorted_genera:
        s_map = genus_counts[g_key]
        writer.writerow(list(g_key) + [s_map.get(s, 0) for s in all_samples])

# 7. Sample depth summary (<20,000 post-filter reads)
print("\nSample retention at 20,000 post-filter reads:")
for s in all_samples:
    tot = sum(seq_counts[seq].get(s, 0) for seq in sorted_seqs)
    if tot < 20000:
        print(f"  - DROPPED (<20k): {s} ({tot} reads)")
PYEOF