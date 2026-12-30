#!/bin/bash

module load python/3.11
set -euo pipefail

# Usage: bash site_overlap_stats.sh /path/to/comparison_dir
COMP_DIR="${1:-.}"
OUT_DIR="${COMP_DIR}/asv_global"
IN_CSV="${OUT_DIR}/global_asv_trimmed_250bp_counts.csv"

python3 - "$IN_CSV" "$OUT_DIR" << 'PYEOF'
from collections import Counter, defaultdict
import csv
from itertools import combinations
import os
import random
import re
import statistics
import sys

in_csv, out_dir = sys.argv[1:3]
RARE_DEPTH = 20000
SEED = 42

SITE_ORDER = [
    "Entlebuch",
    "Värmland",
    "Schlöppnerbrunnen",
    "Stordalen Mire (Fen)",
    "Stordalen Mire (Bog)",
    "SPRUCE",
]

def classify_site(sample):
    s = sample.lower()
    if "entlebuch" in s:
        return "Entlebuch"
    if "varmland" in s or "värmland" in s:
        return "Värmland"
    if re.search(r"stordalen.*bog", s):
        return "Stordalen Mire (Bog)"
    if re.search(r"stordalen.*fen", s):
        return "Stordalen Mire (Fen)"
    if "spruce" in s:
        return "SPRUCE"
    if re.search(r"sch?l(o|ö|oe)ppner", s):
        return "Schlöppnerbrunnen"
    return "Other"

def parse_depth_group(sample):
    m = re.search(r"(\d+)(?=cm)", sample, re.IGNORECASE)
    if not m:
        return None, "Unknown"
    d = int(m.group(1))
    if d <= 15:
        return d, "Shallow"
    elif d <= 35:
        return d, "Mid"
    return d, "Deep"

# 1. Load trimmed global count matrix
with open(in_csv, "r", newline="") as f:
    reader = csv.reader(f)
    header = next(reader)
    all_samples = header[8:]
    rows = [r for r in reader if r]

asv_ids = [r[0] for r in rows]
asv_tax = {r[0]: ";".join(x for x in r[1:7] if x) for r in rows}
n_asvs = len(asv_ids)

# Build per-sample count vectors and filter to >= 20,000 reads
sample_raw = {s: [] for s in all_samples}
for idx, r in enumerate(rows):
    for s, val_str in zip(all_samples, r[8:]):
        v = int(val_str)
        if v > 0:
            sample_raw[s].append((idx, v))

kept_samples = []
dropped_samples = []
for s in all_samples:
    tot = sum(v for _, v in sample_raw[s])
    if tot >= RARE_DEPTH:
        kept_samples.append(s)
    else:
        dropped_samples.append((s, tot))

# Exact rarefaction without replacement to 20,000 reads (matches vegan::rrarefy)
rng = random.Random(SEED)
rare_counts = {}  # sample -> dict{asv_idx: rarefied_count}
for s in kept_samples:
    pool = []
    for idx, v in sample_raw[s]:
        pool.extend([idx] * v)
    sampled = rng.sample(pool, RARE_DEPTH)
    rare_counts[s] = dict(Counter(sampled))

sample_meta = {}
for s in kept_samples:
    site = classify_site(s)
    depth_cm, d_grp = parse_depth_group(s)
    sample_meta[s] = {"site": site, "depth_cm": depth_cm, "depth_group": d_grp}

def bray_curtis(s1, s2):
    d1, d2 = rare_counts[s1], rare_counts[s2]
    if len(d1) > len(d2):
        d1, d2 = d2, d1
    shared_min = sum(min(c, d2[k]) for k, c in d1.items() if k in d2)
    return 1.0 - (shared_min / RARE_DEPTH)

# Precompute all pairwise sample Bray-Curtis dissimilarities
bc_cache = {}
for i, s1 in enumerate(kept_samples):
    for s2 in kept_samples[i + 1 :]:
        d = bray_curtis(s1, s2)
        bc_cache[(s1, s2)] = d
        bc_cache[(s2, s1)] = d

def get_bc(s1, s2):
    return 0.0 if s1 == s2 else bc_cache[(s1, s2)]

# Aggregate rarefied ASV presence & read sums per site
site_samples = defaultdict(list)
for s in kept_samples:
    site_samples[sample_meta[s]["site"]].append(s)

site_asv_reads = {site: Counter() for site in SITE_ORDER}
for site, slist in site_samples.items():
    for s in slist:
        site_asv_reads[site].update(rare_counts[s])

site_asv_sets = {site: set(site_asv_reads[site].keys()) for site in SITE_ORDER}
total_rare_asvs = len(set().union(*site_asv_sets.values()))

report_lines = []
def log(line=""):
    print(line)
    report_lines.append(line)

log("=" * 88)
log("GLOBAL 250bp ASV OVERLAP, SITE UNIQUENESS & ENTLEBUCH OUTLIER SUMMARY")
log("=" * 88)
log(f"Input table       : {os.path.basename(in_csv)}")
log(f"Rarefaction depth : {RARE_DEPTH:,} reads/sample (seed={SEED})")
log(f"Kept samples      : {len(kept_samples)} (dropped {len(dropped_samples)} with <{RARE_DEPTH:,} reads)")
log(f"Active Global ASVs: {total_rare_asvs:,} across {len(SITE_ORDER)} sites")
for site in SITE_ORDER:
    slist = site_samples[site]
    n_sh = sum(1 for s in slist if sample_meta[s]["depth_group"] == "Shallow")
    n_md = sum(1 for s in slist if sample_meta[s]["depth_group"] == "Mid")
    log(f"  - {site:<22}: {len(slist):>2} samples (Shallow={n_sh:>2}, Mid={n_md:>2}) | {len(site_asv_sets[site]):>6,} ASVs")

# ==============================================================================
# 1. PAIRWISE ASV OVERLAP BETWEEN SITES (# and %)
# ==============================================================================
log("\n" + "=" * 88)
log("1. GREATEST PAIRWISE ASV OVERLAP BETWEEN SITES (Ranked by Jaccard %)")
log("=" * 88)
log(
    f"{'Site A':<21} {'Site B':<21} {'Shared#':>8} {'Jaccard%':>9} "
    f"{'%A_in_B':>8} {'%B_in_A':>8} {'Mean_BC_Sim':>11}"
)
log("-" * 88)

pair_rows = []
for a, b in combinations(SITE_ORDER, 2):
    set_a, set_b = site_asv_sets[a], site_asv_sets[b]
    inter = set_a & set_b
    union = set_a | set_b
    jacc = (len(inter) / len(union) * 100) if union else 0.0
    pct_a = (len(inter) / len(set_a) * 100) if set_a else 0.0
    pct_b = (len(inter) / len(set_b) * 100) if set_b else 0.0
    mean_sim = statistics.mean(
        1.0 - get_bc(sa, sb) for sa in site_samples[a] for sb in site_samples[b]
    )
    pair_rows.append({
        "Site_A": a,
        "Site_B": b,
        "Shared_ASVs": len(inter),
        "Union_ASVs": len(union),
        "Jaccard_Pct": round(jacc, 2),
        "Pct_A_ASVs_in_B": round(pct_a, 2),
        "Pct_B_ASVs_in_A": round(pct_b, 2),
        "Mean_BC_Similarity": round(mean_sim, 4),
    })

pair_rows.sort(key=lambda r: r["Jaccard_Pct"], reverse=True)
for r in pair_rows:
    log(
        f"{r['Site_A']:<21} {r['Site_B']:<21} {r['Shared_ASVs']:>8,} "
        f"{r['Jaccard_Pct']:>8.2f}% {r['Pct_A_ASVs_in_B']:>7.2f}% "
        f"{r['Pct_B_ASVs_in_A']:>7.2f}% {r['Mean_BC_Similarity']:>11.3f}"
    )

with open(os.path.join(out_dir, "pairwise_site_overlap.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(pair_rows)

# ==============================================================================
# 2. WHICH SITE IS THE MOST UNIQUE?
# ==============================================================================
log("\n" + "=" * 88)
log("2. SITE UNIQUENESS (Endemic ASVs & Mean Dissimilarity to All Other Sites)")
log("=" * 88)
log(
    f"{'Site':<22} {'Total_ASVs':>10} {'Unique#':>9} {'Unique_ASV%':>12} "
    f"{'Unique_Read%':>13} {'Mean_BC_vs_Others':>18}"
)
log("-" * 88)

uniq_rows = []
for site in SITE_ORDER:
    own_set = site_asv_sets[site]
    other_union = set().union(*(site_asv_sets[o] for o in SITE_ORDER if o != site))
    uniq_asvs = own_set - other_union
    tot_reads = sum(site_asv_reads[site].values())
    uniq_reads = sum(site_asv_reads[site][idx] for idx in uniq_asvs)

    other_samples = [s for o in SITE_ORDER if o != site for s in site_samples[o]]
    mean_bc_ext = statistics.mean(
        get_bc(sa, sb) for sa in site_samples[site] for sb in other_samples
    )

    uniq_rows.append({
        "Site": site,
        "Total_ASVs": len(own_set),
        "Unique_ASVs": len(uniq_asvs),
        "Unique_ASV_Pct": round(len(uniq_asvs) / len(own_set) * 100, 2),
        "Unique_Read_Pct": round(uniq_reads / tot_reads * 100, 2),
        "Mean_BC_vs_Other_Sites": round(mean_bc_ext, 4),
    })

uniq_rows.sort(key=lambda r: r["Unique_ASV_Pct"], reverse=True)
for r in uniq_rows:
    log(
        f"{r['Site']:<22} {r['Total_ASVs']:>10,} {r['Unique_ASVs']:>9,} "
        f"{r['Unique_ASV_Pct']:>11.2f}% {r['Unique_Read_Pct']:>12.2f}% "
        f"{r['Mean_BC_vs_Other_Sites']:>18.3f}"
    )

with open(os.path.join(out_dir, "site_uniqueness_summary.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(uniq_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(uniq_rows)

# ==============================================================================
# 3. WHICH SITES SHARE THE MOST WITH ENTLEBUCH (OVERALL, SHALLOW, MID)?
# ==============================================================================
log("\n" + "=" * 88)
log("3. ENTLEBUCH OVERLAP WITH OTHER SITES (Overall, Shallow <=15cm, Mid 16-35cm)")
log("=" * 88)

ent_share_rows = []
for d_label in ["All", "Shallow", "Mid"]:
    if d_label == "All":
        ent_samps = site_samples["Entlebuch"]
    else:
        ent_samps = [s for s in site_samples["Entlebuch"] if sample_meta[s]["depth_group"] == d_label]

    ent_reads = Counter()
    for s in ent_samps:
        ent_reads.update(rare_counts[s])
    ent_set = set(ent_reads.keys())
    ent_tot_reads = sum(ent_reads.values())

    log(f"\n--- Entlebuch [{d_label}] ({len(ent_samps)} samples, {len(ent_set):,} ASVs) ---")
    log(
        f"{'Comparison_Site':<22} {'Shared#':>8} {'%Ent_ASVs':>10} {'Jaccard%':>9} "
        f"{'%Ent_Reads_Shared':>18} {'Mean_BC_Sim':>12}"
    )
    log("-" * 88)

    sub_rows = []
    for other in [o for o in SITE_ORDER if o != "Entlebuch"]:
        other_set = site_asv_sets[other]
        inter = ent_set & other_set
        union = ent_set | other_set
        shared_ent_reads = sum(ent_reads[idx] for idx in inter)
        mean_sim = statistics.mean(
            1.0 - get_bc(se, so) for se in ent_samps for so in site_samples[other]
        )
        row = {
            "Entlebuch_Depth_Group": d_label,
            "Entlebuch_Samples": len(ent_samps),
            "Entlebuch_ASVs": len(ent_set),
            "Comparison_Site": other,
            "Shared_ASVs": len(inter),
            "Pct_Entlebuch_ASVs_Shared": round(len(inter) / len(ent_set) * 100, 2),
            "Jaccard_Pct": round(len(inter) / len(union) * 100, 2),
            "Pct_Entlebuch_Reads_in_Site": round(shared_ent_reads / ent_tot_reads * 100, 2),
            "Mean_BC_Similarity": round(mean_sim, 4),
        }
        sub_rows.append(row)

    sub_rows.sort(key=lambda r: r["Pct_Entlebuch_ASVs_Shared"], reverse=True)
    ent_share_rows.extend(sub_rows)
    for r in sub_rows:
        log(
            f"{r['Comparison_Site']:<22} {r['Shared_ASVs']:>8,} "
            f"{r['Pct_Entlebuch_ASVs_Shared']:>9.2f}% {r['Jaccard_Pct']:>8.2f}% "
            f"{r['Pct_Entlebuch_Reads_in_Site']:>17.2f}% {r['Mean_BC_Similarity']:>12.3f}"
        )

with open(os.path.join(out_dir, "entlebuch_site_sharing_by_depth.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(ent_share_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(ent_share_rows)

# ==============================================================================
# 4. IS THERE ONE ENTLEBUCH SAMPLE SET OFF BY ITSELF?
# ==============================================================================
log("\n" + "=" * 88)
log("4. ENTLEBUCH SAMPLE ISOLATION / OUTLIER CHECK (Ranked Most Isolated -> Most Typical)")
log("=" * 88)

ent_all = site_samples["Entlebuch"]
ent_iso_rows = []
for s in ent_all:
    d_grp = sample_meta[s]["depth_group"]
    d_cm = sample_meta[s]["depth_cm"]
    others_ent = [o for o in ent_all if o != s]
    same_d_ent = [o for o in others_ent if sample_meta[o]["depth_group"] == d_grp]

    mean_bc_ent = statistics.mean(get_bc(s, o) for o in others_ent)
    min_bc_ent = min(get_bc(s, o) for o in others_ent)
    nn_ent = min(others_ent, key=lambda o: get_bc(s, o))
    mean_bc_same_d = (
        statistics.mean(get_bc(s, o) for o in same_d_ent) if same_d_ent else float("nan")
    )

    # Check which external site this individual sample is closest to
    ext_means = {}
    for other_site in [o for o in SITE_ORDER if o != "Entlebuch"]:
        ext_means[other_site] = statistics.mean(
            get_bc(s, so) for so in site_samples[other_site]
        )
    closest_ext_site = min(ext_means, key=ext_means.get)
    closest_ext_bc = ext_means[closest_ext_site]

    ent_iso_rows.append({
        "Sample": s,
        "Depth_cm": d_cm,
        "Depth_Group": d_grp,
        "ASV_Richness": len(rare_counts[s]),
        "Mean_BC_to_Entlebuch": round(mean_bc_ent, 4),
        "Mean_BC_SameDepth_Ent": round(mean_bc_same_d, 4),
        "Nearest_Ent_Sample": nn_ent,
        "Nearest_Ent_BC": round(min_bc_ent, 4),
        "Closest_External_Site": closest_ext_site,
        "Closest_External_BC": round(closest_ext_bc, 4),
    })

# Compute robust modified Z-score using median and MAD of Mean_BC_to_Entlebuch
vals = [r["Mean_BC_to_Entlebuch"] for r in ent_iso_rows]
med = statistics.median(vals)
mad = statistics.median(abs(v - med) for v in vals) or 1e-6
for r in ent_iso_rows:
    mod_z = 0.6745 * (r["Mean_BC_to_Entlebuch"] - med) / mad
    r["Robust_Z"] = round(mod_z, 2)
    r["Flag"] = "OUTLIER" if mod_z >= 2.5 else ("Elevated" if mod_z >= 1.5 else "")

ent_iso_rows.sort(key=lambda r: r["Mean_BC_to_Entlebuch"], reverse=True)

log(
    f"{'Sample':<30} {'Depth':>5} {'Rich':>5} {'MeanBC_Ent':>10} {'SameD_BC':>9} "
    f"{'NN_Ent_BC':>9} {'Closest_Ext_Site':<20} {'Ext_BC':>7} {'Z':>5} {'Flag'}"
)
log("-" * 118)
for r in ent_iso_rows:
    log(
        f"{r['Sample']:<30} {str(r['Depth_cm'])+'cm':>5} {r['ASV_Richness']:>5} "
        f"{r['Mean_BC_to_Entlebuch']:>10.3f} {r['Mean_BC_SameDepth_Ent']:>9.3f} "
        f"{r['Nearest_Ent_BC']:>9.3f} {r['Closest_External_Site']:<20} "
        f"{r['Closest_External_BC']:>7.3f} {r['Robust_Z']:>5.2f} {r['Flag']}"
    )

with open(os.path.join(out_dir, "entlebuch_sample_isolation.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(ent_iso_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(ent_iso_rows)

report_path = os.path.join(out_dir, "site_overlap_and_outliers_report.txt")
with open(report_path, "w") as f:
    f.write("\n".join(report_lines) + "\n")

log("\nSaved TSV tables & full report in:")
log(f"  {out_dir}/")
PYEOF