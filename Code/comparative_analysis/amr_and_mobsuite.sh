#!/usr/bin/env bash
set -euo pipefail

# Module 2: Large-scale AMR/metal screening and replicon localization
# Tools: AMRFinderPlus (v3.12.8; DB 2026-05-15.1), MOB-suite (v3.1.9)

QC_DIR="data/assemblies_qc_pass"
AMRFINDER_DB="/path/to/amrfinder_db/2026-05-15.1"
AMR_OUT="results/amrfinder"
MOB_OUT="results/mobsuite"
THREADS=16

mkdir -p "${AMR_OUT}" "${MOB_OUT}"

# 1. Run AMRFinderPlus (v3.12.8) with --plus and Staphylococcus_aureus organism profile
for fna in "${QC_DIR}"/*.fna; do
    sample=$(basename "${fna}" .fna)
    amrfinder -n "${fna}" \
        -O Staphylococcus_aureus \
        --plus \
        --database "${AMRFINDER_DB}" \
        -o "${AMR_OUT}/${sample}_amr.tsv" \
        --threads 4
done

# 2. Build binary presence-absence matrix & trigger mob_recon (MOB-suite v3.1.9) on AMR+ assemblies
python3 - <<'EOF'
import glob, os, subprocess
import pandas as pd

target_loci = ["mecA", "mupA", "mupB", "arsR", "arsB", "arsC", "cadA", "copA"]
records = []
amr_positive_samples = []

for path in sorted(glob.glob("results/amrfinder/*_amr.tsv")):
    sample = os.path.basename(path).replace("_amr.tsv", "")
    df = pd.read_csv(path, sep="\t")
    genes = set(df["Gene symbol"].dropna().astype(str)) if not df.empty else set()
    
    row = {"Assembly": sample}
    for locus in target_loci:
        row[locus] = int(any(g.startswith(locus) for g in genes))
    row["arsRBC_complete"] = int(all(row[g] == 1 for g in ["arsR", "arsB", "arsC"]))
    records.append(row)
    
    if len(genes) > 0:
        amr_positive_samples.append(sample)

matrix = pd.DataFrame(records)
matrix.to_csv("results/amr_metal_presence_absence.tsv", sep="\t", index=False)

# Run mob_recon on assemblies carrying curated resistance determinants
for sample in amr_positive_samples:
    in_fna = f"data/assemblies_qc_pass/{sample}.fna"
    out_dir = f"results/mobsuite/{sample}"
    if not os.path.exists(out_dir):
        subprocess.run([
            "mob_recon",
            "--infile", in_fna,
            "--outdir", out_dir,
            "--num_threads", "8"
        ], check=True)
EOF

# 3. Map AMRFinderPlus contigs to MOB-suite replicon assignments (chromosome vs. plasmid cluster)
python3 - <<'EOF'
import glob, os
import pandas as pd

mapped = []
for amr_file in sorted(glob.glob("results/amrfinder/*_amr.tsv")):
    sample = os.path.basename(amr_file).replace("_amr.tsv", "")
    contig_rep = f"results/mobsuite/{sample}/contig_report.txt"
    if not os.path.exists(contig_rep):
        continue
    amr_df = pd.read_csv(amr_file, sep="\t")
    mob_df = pd.read_csv(contig_rep, sep="\t")
    if amr_df.empty or mob_df.empty:
        continue
    
    # Normalize contig IDs (first whitespace-delimited token)
    amr_df["contig_clean"] = amr_df["Contig id"].astype(str).str.split().str[0]
    mob_df["contig_clean"] = mob_df["contig_id"].astype(str).str.split().str[0]
    
    merged = pd.merge(
        amr_df[amr_df["Gene symbol"].isin(["mecA", "mupA", "mupB"])],
        mob_df[["contig_clean", "molecule_type", "primary_cluster_id", "rep_type(s)"]],
        on="contig_clean",
        how="left"
    )
    merged.insert(0, "Assembly", sample)
    mapped.append(merged)

if mapped:
    pd.concat(mapped, ignore_index=True).to_csv(
        "results/resistome_replicon_localization.tsv", sep="\t", index=False
    )
EOF
