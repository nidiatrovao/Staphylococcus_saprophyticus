# Methicillin-resistant *Staphylococcus saprophyticus* aboard the International Space Station reveals a rare dual-resistance genotype

Reproducible bioinformatics workflows accompanying the study of dual methicillin (`mecA`) and high-level mupirocin (`mupA`) resistance across 584 *Staphylococcus saprophyticus* genomes (83 ISS spaceflight isolates and 501 terrestrial isolates).

## Pipeline Overview

1. **`scripts/01_cohort_qc.sh`**: Cohort retrieval from NCBI (`01/19/2026`), assembly contiguity filtering via `QUAST v5.2.0` (`N50 >= 100,000 bp`), and taxonomic completeness/contamination filtering via `CheckM2 v1.0.1` (`completeness > 95%`, `contamination < 5%`).
2. **`scripts/02_amr_and_mobsuite.sh`**: Population-wide resistome and heavy-metal operon (`arsRBC`, `cadA`, `copA`) screening with `AMRFinderPlus v3.12.8` (`--plus -O Staphylococcus_aureus`, DB `2026-05-15.1`), binary presence–absence matrix generation, and chromosomal vs. plasmid contig localization using `MOB-suite v3.1.9` (`mob_recon`).
3. **`scripts/03_extract_and_dedup_mobilome.py`**: Extraction of 20-kb upstream/downstream flanking regions anchored to `mecA` start/stop codons, dual IS annotation via `Prokka v1.14.6` and `BLASTn v2.15.0` against `ISfinder` (`E-value < 1e-5`, `query coverage > 80%`), coordinate-based deduplication/merging of fragmented IS loci (e.g., truncated `IS431mec`), and edge-to-edge distance calculation.
4. **`scripts/04_ccr_typing_and_raincloud.R`**: Visualization of IS6-family (`IS431`/`IS257`) boundary distances across terrestrial and ISS SCC*mec* elements using raincloud plots (`R 4.3.2`, `ggplot2`, `ggdist`), paired with amino-acid typing of `ccrA5B5` recombinases.
5. **`scripts/05_comparative_plasmid_analysis.sh`**: Metagenome-mode annotation (`Bakta v1.12.2`, light DB `v6.0`), whole-plasmid `BLASTN v2.17.0+` alignment, and pairwise nucleotide/amino-acid `mupA` comparison between ISS plasmid `AA098` (`18,267 bp`, strain `F11_3S_D3_EB2`) and terrestrial draft plasmid `JARZKI010000014.1` (`20,477 bp`, strain `1610592`).

## Installation

```bash
mamba env create -f environment.yml
conda activate ssap_resistome
