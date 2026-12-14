#!/usr/bin/env bash
set -euo pipefail

# Module 5: Comparative plasmid analysis (ISS AA098 vs. Terrestrial strain 1610592)
# Tools: Bakta (v1.12.2; light DB v6.0, metagenome mode), BLASTN (v2.17.0+), Biopython

BAKTA_DB="/path/to/bakta_db_v6.0_light"
ISS_PLASMID="data/plasmids/F11_3S_D3_EB2_AA098_18267bp.fna"
TER_PLASMID="data/plasmids/1610592_JARZKI010000014.1_20477bp.fna"
OUT_DIR="results/comparative_plasmid"

mkdir -p "${OUT_DIR}/bakta_iss" "${OUT_DIR}/bakta_terrestrial"

# 1. Annotate closed 18,267-bp ISS plasmid (AA098) and 20,477-bp terrestrial plasmid with Bakta (v1.12.2)
bakta --db "${BAKTA_DB}" \
    --meta \
    --output "${OUT_DIR}/bakta_iss" \
    --prefix F11_3S_D3_EB2_AA098 \
    --threads 8 \
    "${ISS_PLASMID}"

bakta --db "${BAKTA_DB}" \
    --meta \
    --output "${OUT_DIR}/bakta_terrestrial" \
    --prefix 1610592_JARZKI010000014 \
    --threads 8 \
    "${TER_PLASMID}"

# 2. Whole-plasmid nucleotide alignment via BLASTN (v2.17.0+)
blastn -query "${ISS_PLASMID}" \
    -subject "${TER_PLASMID}" \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs" \
    -out "${OUT_DIR}/plasmid_pairwise_blastn.tsv"

# 3. Direct pairwise nucleotide and translated amino-acid comparison of predicted mupA CDS
python3 - <<'EOF'
from Bio import SeqIO
from Bio.Align import PairwiseAligner

def extract_mupa(ffn_path, faa_path):
    nt_rec = next(r for r in SeqIO.parse(ffn_path, "fasta") if "mupA" in r.description or "ileS" in r.description)
    aa_rec = next(r for r in SeqIO.parse(faa_path, "fasta") if r.id == nt_rec.id)
    return nt_rec.seq, aa_rec.seq

iss_nt, iss_aa = extract_mupa(
    "results/comparative_plasmid/bakta_iss/F11_3S_D3_EB2_AA098.ffn",
    "results/comparative_plasmid/bakta_iss/F11_3S_D3_EB2_AA098.faa"
)
ter_nt, ter_aa = extract_mupa(
    "results/comparative_plasmid/bakta_terrestrial/1610592_JARZKI010000014.ffn",
    "results/comparative_plasmid/bakta_terrestrial/1610592_JARZKI010000014.faa"
)

aligner = PairwiseAligner()
aligner.mode = "global"
nt_aln = aligner.align(iss_nt, ter_nt)[0]
aa_aln = aligner.align(iss_aa, ter_aa)[0]

nt_matches = sum(a == b for a, b in zip(nt_aln[0], nt_aln[1]))
aa_matches = sum(a == b for a, b in zip(aa_aln[0], aa_aln[1]))

nt_id = (nt_matches / len(nt_aln[0])) * 100
aa_id = (aa_matches / len(aa_aln[0])) * 100

with open("results/comparative_plasmid/mupA_pairwise_identity.txt", "w") as out:
    out.write(f"mupA Nucleotide Length: ISS={len(iss_nt)} bp, Terrestrial={len(ter_nt)} bp\n")
    out.write(f"mupA Nucleotide Identity: {nt_id:.2f}% ({nt_matches}/{len(nt_aln[0])})\n")
    out.write(f"mupA Amino Acid Identity: {aa_id:.2f}% ({aa_matches}/{len(aa_aln[0])})\n")

print(f"mupA pairwise identity -> NT: {nt_id:.2f}%, AA: {aa_id:.2f}%")
EOF
