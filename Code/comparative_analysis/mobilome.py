#!/usr/bin/env python3
"""
Module 3: Multi-method mecA flanking mobilome extraction and coordinate deduplication.
- Extracts 20 kb upstream/downstream flanking sequences anchored to mecA start/stop codons.
- Runs Prokka (v1.14.6) and BLASTn (v2.15.0) against ISfinder (E-value < 1e-5, qcov > 80%).
- Merges overlapping/contiguous IS coordinates to restore truncated elements (e.g., IS431mec)
  and measures edge-to-edge distances from mecA boundaries to furthest IS flanks.
"""

import glob
import os
import subprocess
from Bio import SeqIO
import pandas as pd

QC_DIR = "data/assemblies_qc_pass"
AMR_DIR = "results/amrfinder"
FLANK_DIR = "results/mecA_flanks_20kb"
PROKKA_DIR = "results/prokka_flanks"
BLAST_DIR = "results/isfinder_blast"
ISFINDER_DB = "/path/to/isfinder_db/ISfinder"
FLANK_LEN = 20000

os.makedirs(FLANK_DIR, exist_ok=True)
os.makedirs(PROKKA_DIR, exist_ok=True)
os.makedirs(BLAST_DIR, exist_ok=True)


def extract_meca_flanks():
    flank_manifest = []
    for amr_path in sorted(glob.glob(f"{AMR_DIR}/*_amr.tsv")):
        sample = os.path.basename(amr_path).replace("_amr.tsv", "")
        df = pd.read_csv(amr_path, sep="\t")
        meca_hits = df[df["Gene symbol"] == "mecA"]
        if meca_hits.empty:
            continue

        fna_path = os.path.join(QC_DIR, f"{sample}.fna")
        seq_dict = {rec.id: rec for rec in SeqIO.parse(fna_path, "fasta")}

        for idx, hit in meca_hits.iterrows():
            contig_id = str(hit["Contig id"]).split()[0]
            if contig_id not in seq_dict:
                continue
            rec = seq_dict[contig_id]
            start_1based = int(hit["Start"])
            stop_1based = int(hit["Stop"])
            strand = str(hit["Strand"]).strip()

            # Orient sequence so mecA is on the '+' strand (5' -> 3')
            if strand == "-":
                sub_start = max(0, start_1based - 1 - FLANK_LEN)
                sub_end = min(len(rec.seq), stop_1based + FLANK_LEN)
                extracted_seq = rec.seq[sub_start:sub_end].reverse_complement()
                meca_rel_start = sub_end - stop_1based
                meca_rel_end = sub_end - (start_1based - 1)
            else:
                sub_start = max(0, start_1based - 1 - FLANK_LEN)
                sub_end = min(len(rec.seq), stop_1based + FLANK_LEN)
                extracted_seq = rec.seq[sub_start:sub_end]
                meca_rel_start = (start_1based - 1) - sub_start
                meca_rel_end = stop_1based - sub_start

            out_fa = os.path.join(FLANK_DIR, f"{sample}_mecA_flank20kb.fna")
            with open(out_fa, "w") as fh:
                fh.write(f">{sample}_mecA_flank\n{str(extracted_seq)}\n")

            flank_manifest.append({
                "Assembly": sample,
                "Contig": contig_id,
                "Flank_FASTA": out_fa,
                "Flank_Length": len(extracted_seq),
                "mecA_Start_0based": meca_rel_start,
                "mecA_End_0based": meca_rel_end
            })
    return pd.DataFrame(flank_manifest)


def run_prokka_and_isfinder(manifest_df):
    for _, row in manifest_df.iterrows():
        sample = row["Assembly"]
        flank_fa = row["Flank_FASTA"]

        # 1. Prokka (v1.14.6) CDS annotation
        p_out = os.path.join(PROKKA_DIR, sample)
        if not os.path.exists(p_out):
            subprocess.run([
                "prokka", "--outdir", p_out, "--prefix", sample,
                "--cpus", "8", "--quiet", flank_fa
            ], check=True)

        # 2. BLASTn (v2.15.0) against ISfinder (E-value < 1e-5, query coverage > 80%)
        b_out = os.path.join(BLAST_DIR, f"{sample}_isfinder.tsv")
        if not os.path.exists(b_out):
            subprocess.run([
                "blastn", "-query", flank_fa, "-db", ISFINDER_DB,
                "-evalue", "1e-5", "-qcov_hsp_perc", "80",
                "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen",
                "-out", b_out
            ], check=True)


def parse_prokka_is(gff_path):
    intervals = []
    if not os.path.exists(gff_path):
        return intervals
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or "\tCDS\t" not in line:
                continue
            parts = line.strip().split("\t")
            start, end, attrs = int(parts[3]) - 1, int(parts[4]), parts[8].lower()
            if any(k in attrs for k in ["transposase", "insertion sequence", "is431", "is257", "is6"]):
                label = "IS_CDS"
                for token in parts[8].split(";"):
                    if token.startswith("product="):
                        label = token.split("=", 1)[1]
                intervals.append((start, end, label, "Prokka"))
    return intervals


def parse_blast_is(blast_path):
    intervals = []
    if not os.path.exists(blast_path) or os.path.getsize(blast_path) == 0:
        return intervals
    cols = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
            "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen"]
    df = pd.read_csv(blast_path, sep="\t", names=cols)
    df = df[df["evalue"] < 1e-5]
    for _, r in df.iterrows():
        s = min(int(r["qstart"]), int(r["qend"])) - 1
        e = max(int(r["qstart"]), int(r["qend"]))
        intervals.append((s, e, str(r["sseqid"]), "ISfinder_BLASTn"))
    return intervals


def merge_and_measure_distances(manifest_df, merge_gap_bp=50):
    summary_rows = []
    for _, row in manifest_df.iterrows():
        sample = row["Assembly"]
        meca_s = row["mecA_Start_0based"]
        meca_e = row["mecA_End_0based"]

        raw_hits = (
            parse_prokka_is(os.path.join(PROKKA_DIR, sample, f"{sample}.gff")) +
            parse_blast_is(os.path.join(BLAST_DIR, f"{sample}_isfinder.tsv"))
        )
        # Exclude hits overlapping mecA itself
        filtered = [h for h in raw_hits if h[1] <= meca_s or h[0] >= meca_e]
        filtered.sort(key=lambda x: (x[0], x[1]))

        # Coordinate-based deduplication & merging of overlapping/contiguous fragments
        merged = []
        for s, e, label, source in filtered:
            if not merged:
                merged.append([s, e, {label}, {source}])
            else:
                prev = merged[-1]
                if s <= prev[1] + merge_gap_bp:
                    prev[1] = max(prev[1], e)
                    prev[2].add(label)
                    prev[3].add(source)
                else:
                    merged.append([s, e, {label}, {source}])

        upstream_loci = [m for m in merged if m[1] <= meca_s]
        downstream_loci = [m for m in merged if m[0] >= meca_e]

        # Edge-to-edge distances from mecA boundaries to nearest and furthest IS flanks
        nearest_up_dist = (meca_s - upstream_loci[-1][1]) if upstream_loci else None
        furthest_up_dist = (meca_s - upstream_loci[0][0]) if upstream_loci else None
        nearest_down_dist = (downstream_loci[0][0] - meca_e) if downstream_loci else None
        furthest_down_dist = (downstream_loci[-1][1] - meca_e) if downstream_loci else None

        summary_rows.append({
            "Assembly": sample,
            "Dedup_IS_Count": len(merged),
            "Upstream_IS_Count": len(upstream_loci),
            "Downstream_IS_Count": len(downstream_loci),
            "Nearest_Upstream_IS_bp": nearest_up_dist,
            "Furthest_Upstream_IS_bp": furthest_up_dist,
            "Nearest_Downstream_IS_bp": nearest_down_dist,
            "Furthest_Downstream_IS_bp": furthest_down_dist,
            "Upstream_Labels": ";".join(sorted(upstream_loci[0][2])) if upstream_loci else "None",
            "Downstream_Labels": ";".join(sorted(downstream_loci[-1][2])) if downstream_loci else "None"
        })

    out_df = pd.DataFrame(summary_rows)
    out_df.to_csv("results/mecA_mobilome_deduplicated_distances.tsv", sep="\t", index=False)


if __name__ == "__main__":
    manifest = extract_meca_flanks()
    manifest.to_csv("results/mecA_flank_manifest.tsv", sep="\t", index=False)
    run_prokka_and_isfinder(manifest)
    merge_and_measure_distances(manifest)
