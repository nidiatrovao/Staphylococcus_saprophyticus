# TreeTime analysis of *Staphylococcus saprophyticus*

This file documents the two TreeTime commands used for the time-scaled phylogeny and ancestral reconstruction of the sampling system (`System`). It supplements the repository's main `README.md`.

## Requirements and input files

The analysis was run with **TreeTime v0.11.4**. Before running the commands, place these three input files in the working directory:

- `Nidia_Staph_saprophyticus_metadata_subset_493_wOut.fas.treefile` — maximum-likelihood tree in Newick format.
- `Nidia_Staph_saprophyticus_metadata_subset_493_wOut.fas` — sequence alignment.
- `Nidia_Staph_saprophyticus_TreeTime_metadata.tsv` — tab-delimited metadata.

The metadata file must include these columns:

- `name` — sequence identifier matching the identifiers in the tree and alignment.
- `date` — sequence collection date.
- `System` — sampling system (`Earth`, `ISS_Surface`, or `ISS_Control`).

The commands below assume that the TreeTime executable is named `treetime` and is available as `./treetime` in the working directory. Run the commands from the directory containing the input files and executable.

## 1. Infer the time-scaled tree

```bash
./treetime \
  --tree Nidia_Staph_saprophyticus_metadata_subset_493_wOut.fas.treefile \
  --dates Nidia_Staph_saprophyticus_TreeTime_metadata.tsv \
  --aln Nidia_Staph_saprophyticus_metadata_subset_493_wOut.fas \
  --name-column name \
  --date-column date \
  --clock-rate 0.0001916 \
  --reroot least-squares \
  --time-marginal never \
  --keep-polytomies \
  --coalescent opt \
  --outdir TreeTime_Staph_saprophyticus/fixed_clock_1916_wCoalescent_joint
```

The clock rate (`0.0001916` substitutions per site per year) was estimated from the TempEst root-to-tip regression and supplied to TreeTime. The `--time-marginal never` option requests a joint maximum-likelihood time tree; `--keep-polytomies` retains unresolved polytomies.

The main output used in the next step is:

`TreeTime_Staph_saprophyticus/fixed_clock_1916_wCoalescent_joint/timetree.nexus`

## 2. Reconstruct ancestral sampling-system states

Run this command after the time-scaled tree has been generated:

```bash
./treetime mugration \
  --tree TreeTime_Staph_saprophyticus/fixed_clock_1916_wCoalescent_joint/timetree.nexus \
  --states Nidia_Staph_saprophyticus_TreeTime_metadata.tsv \
  --name-column name \
  --attribute System \
  --confidence \
  --outdir TreeTime_Staph_saprophyticus/fixed_clock_1916_wCoalescent_joint/mugration
```

This step reconstructs ancestral `System` states on the time-scaled tree. The `--confidence` option requests marginal probabilities for the ancestral states. These are not Bayesian posterior probabilities and are not confidence intervals for node dates.

## Note on the analysis

The time-tree command intentionally does not include `--confidence`. In this dataset, a separate marginal node-dating run produced negative branches in the exported tree, so the joint maximum-likelihood time tree was used for the ancestral-state reconstruction. The `--confidence` option is used in the mugration step for ancestral-state probabilities.

## Reference

Sagulenko P, Puller V, Neher RA. TreeTime: Maximum-likelihood phylodynamic analysis. *Virus Evolution*. 2018;4(1):vex042. https://doi.org/10.1093/ve/vex042
