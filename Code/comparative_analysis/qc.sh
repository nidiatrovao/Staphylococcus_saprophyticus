#!/usr/bin/env bash
set -euo pipefail

# Module 1: Cohort assembly retrieval and multi-tier quality control
# Tools: NCBI Datasets CLI, QUAST (v5.2.0), CheckM2 (v1.0.1)

ACCESSIONS_FILE="metadata/accessions.txt"   # List of 584 GCA_/GCF_ accessions retrieved 01/19/2026
RAW_DIR="data/assemblies_raw"
N50_PASS_DIR="data/assemblies_n50_pass"
FINAL_QC_DIR="data/assemblies_qc_pass"
THREADS=16

mkdir -p "${RAW_DIR}" "${N50_PASS_DIR}" "${FINAL_QC_DIR}" results/quast results/checkm2

# 1. Download genome assemblies from NCBI
datasets download genome accession --inputfile "${ACCESSIONS_FILE}" \
    --include genome --filename "${RAW_DIR}/ncbi_dataset.zip"
unzip -q "${RAW_DIR}/ncbi_dataset.zip" -d "${RAW_DIR}/extracted"

find "${RAW_DIR}/extracted/ncbi_dataset/data" -name "*.fna" | while read -r fna; do
    acc=$(basename "$(dirname "${fna}")")
    cp "${fna}" "${RAW_DIR}/${acc}.fna"
done

# 2. Evaluate contiguity with QUAST (v5.2.0) and retain N50 >= 100,000 bp
quast.py "${RAW_DIR}"/*.fna -o results/quast --threads "${THREADS}" --silent

python3 - <<'EOF'
import os, shutil
import pandas as pd

df = pd.read_csv("results/quast/transposed_report.tsv", sep="\t")
passed = df[df["N50"] >= 100000]["Assembly"].tolist()
for asm in passed:
    src = f"data/assemblies_raw/{asm}.fna"
    if os.path.exists(src):
        shutil.copy2(src, f"data/assemblies_n50_pass/{asm}.fna")
print(f"QUAST N50 >= 100,000 bp passed: {len(passed)} / {len(df)}")
EOF

# 3. Evaluate completeness (>95%) and contamination (<5%) with CheckM2 (v1.0.1)
checkm2 predict --threads "${THREADS}" \
    --input "${N50_PASS_DIR}" \
    --output-directory results/checkm2 \
    -x fna

python3 - <<'EOF'
import os, shutil
import pandas as pd

df = pd.read_csv("results/checkm2/quality_report.tsv", sep="\t")
passed = df[(df["Completeness"] > 95.0) & (df["Contamination"] < 5.0)]["Name"].tolist()
for name in passed:
    src = f"data/assemblies_n50_pass/{name}.fna"
    if os.path.exists(src):
        shutil.copy2(src, f"data/assemblies_qc_pass/{name}.fna")
print(f"CheckM2 (>95% completeness, <5% contamination) passed: {len(passed)} / {len(df)}")
EOF
