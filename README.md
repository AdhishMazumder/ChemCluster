# ChemCluster

**A reproducible RDKit workflow for molecular similarity analysis, Morgan fingerprinting, hierarchical clustering, and chemical-space visualisation.**

[![Open in Colab](https://img.shields.io/badge/Open%20in-Google%20Colab-F9AB00?logo=googlecolab&logoColor=white)](https://colab.research.google.com/github/AdhishMazumder/ChemCluster/blob/main/notebooks/ChemCluster_Colab.ipynb)
[![Python](https://img.shields.io/badge/Python-3.9%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![RDKit](https://img.shields.io/badge/Cheminformatics-RDKit-2B7A78)](https://www.rdkit.org/)
[![Analysis](https://img.shields.io/badge/Analysis-Molecular%20Similarity%20%7C%20Clustering-8A5CF6)](#features)
[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Notebook validation](https://github.com/AdhishMazumder/ChemCluster/actions/workflows/notebook-check.yml/badge.svg)](https://github.com/AdhishMazumder/ChemCluster/actions/workflows/notebook-check.yml)

## Overview

ChemCluster is a notebook-based cheminformatics workflow for exploring structural similarity and grouping small molecules using RDKit Morgan fingerprints. It converts input SMILES into molecular fingerprints, calculates pairwise Tanimoto similarity, identifies nearest neighbours, performs average-linkage hierarchical clustering, and visualises the resulting chemical-space structure.

The notebook is designed for exploratory analysis, reproducibility, and transparent interpretation. It includes structure-level quality control, configurable fingerprint parameters, cluster visualisations, and downloadable CSV outputs.

> **Important:** ChemCluster is not a QSAR, bioactivity-prediction, target-identification, or pharmacological inference platform. Similarity and cluster membership depend on the selected molecular representation and analysis parameters.

## Features

- SMILES parsing and structure-level quality-control summary.
- Canonical isomeric SMILES generation.
- Morgan fingerprint generation with configurable radius, bit length, and chirality handling.
- Pairwise Tanimoto similarity matrix.
- Similarity heatmap.
- Nearest-neighbour analysis for every molecule.
- Extraction of pairs above a user-defined similarity threshold.
- Average-linkage hierarchical clustering using `1 - Tanimoto` distance.
- Dendrogram and cluster-size visualisations.
- Two-dimensional chemical-space projection using multidimensional scaling.
- Molecular structure gallery grouped by cluster.
- Interactive nearest-neighbour explorer.
- CSV export of QC, cluster, similarity, nearest-neighbour, and parameter results.
- Reproducibility record with software versions and analysis settings.

## Workflow

```mermaid
flowchart TD
    A[Input SMILES CSV] --> B[RDKit parsing and QC]
    B --> C[Canonical isomeric SMILES]
    C --> D[Morgan fingerprints]
    D --> E[Pairwise Tanimoto similarity]
    E --> F[Nearest-neighbour analysis]
    E --> G[Similarity heatmap]
    E --> H[Fingerprint distance: 1 - similarity]
    H --> I[Average-linkage hierarchical clustering]
    I --> J[Dendrogram and cluster assignments]
    I --> K[Chemical-space projection]
    J --> L[Structure gallery and CSV exports]
```

## Repository structure

```text
ChemCluster/
├── .github/
│   └── workflows/
│       └── notebook-check.yml
├── examples/
│   └── example_smiles.csv
├── notebooks/
│   └── ChemCluster_Colab.ipynb
├── CITATION.cff
├── LICENSE
├── README.md
└── requirements.txt
```

## Getting started

### Option 1: Google Colab

Use the **Open in Colab** badge above, or open:

`notebooks/ChemCluster_Colab.ipynb`

Run the notebook cells from top to bottom. The first installation cell installs the required packages.

### Option 2: Run locally

Clone the repository:

```bash
git clone https://github.com/AdhishMazumder/ChemCluster.git
cd ChemCluster
```

Install dependencies:

```bash
python -m pip install -r requirements.txt
```

Launch Jupyter:

```bash
jupyter lab
```

Open `notebooks/ChemCluster_Colab.ipynb` and run the cells sequentially.

## Input format

The input should be a comma-separated CSV file containing at least one SMILES column. An optional `Compound_ID` column is used to label records. If identifiers are absent, the notebook generates row-based identifiers.

Example:

| Compound_ID | SMILES |
|---|---|
| CMPD_001 | `CCO` |
| CMPD_002 | `CCCO` |
| CMPD_003 | `c1ccccc1` |

The notebook includes a demonstration dataset with valid structures, a duplicate, and an invalid SMILES string. Change `USE_DEMO_DATA` to `False` and set `INPUT_CSV` to use your own file.

## Fingerprint and similarity methodology

The default fingerprint is a fixed-length Morgan bit vector with radius 2 and 2048 bits, with chirality enabled. This is commonly described as ECFP4-like, but it should not be assumed to be identical to every implementation of ECFP4.

For binary fingerprints A and B, Tanimoto similarity is:

\[
T(A,B) = \frac{|A \cap B|}{|A| + |B| - |A \cap B|}
\]

The clustering distance is defined as:

\[
d(A,B) = 1 - T(A,B)
\]

Hierarchical clustering uses average linkage. The similarity reporting threshold and dendrogram cut distance are configurable independently.

## Visual analytics

| Visualisation | Purpose |
|---|---|
| Pairwise similarity heatmap | Reveals similarity patterns across the dataset |
| Nearest-neighbour bar chart | Compares the closest fingerprint matches for a selected compound |
| Hierarchical dendrogram | Displays cluster merging and distance thresholds |
| Cluster-size bar chart | Summarises the number of compounds per cluster |
| MDS projection | Provides an exploratory two-dimensional view of fingerprint distances |
| Structure gallery | Supports qualitative inspection of cluster members |

## Output files

The notebook writes results to `chemcluster_results/`:

- `chemcluster_qc.csv`
- `chemcluster_molecule_clusters.csv`
- `chemcluster_similarity_matrix.csv`
- `chemcluster_nearest_neighbours.csv`
- `chemcluster_high_similarity_pairs.csv`
- `chemcluster_parameters.csv`

## Interpretation and limitations

1. Fingerprint similarity is representation-dependent. Radius, bit length, chirality handling, and software implementation affect results.
2. Hashed fingerprints can contain bit collisions.
3. No tautomer enumeration, protonation-state normalisation, salt removal, or expert structure curation is performed.
4. Tanimoto similarity does not establish shared biological activity, mechanism, target engagement, or toxicity.
5. Cluster membership depends on the distance threshold and linkage method. Average-linkage clusters do not require every pair of members to exceed the same pairwise similarity threshold.
6. MDS is a low-dimensional approximation. Its axes do not have direct physicochemical meaning, and some pairwise distances are inevitably distorted.
7. The workflow is intended for exploratory analysis and should not replace expert chemical review.

For sensitivity analysis, compare multiple Morgan radii, fingerprint sizes, and clustering thresholds. Report all settings with any downstream interpretation.

## Requirements

- Python 3.9+
- RDKit
- NumPy
- pandas
- SciPy
- scikit-learn
- Matplotlib
- Seaborn
- ipywidgets
- Jupyter

See [`requirements.txt`](requirements.txt) for package constraints.

## Citation

If you use or adapt this workflow, cite the repository version used in your analysis. For archival citation, create a release and connect the repository to Zenodo to obtain a DOI.

```bibtex
@software{mazumder_chemcluster,
  author = {Mazumder, Adhish},
  title = {ChemCluster: Molecular Similarity and Chemical Space Clustering},
  year = {2026},
  version = {0.1.0},
  url = {https://github.com/AdhishMazumder/ChemCluster}
}
```

## Author

**Adhish Mazumder**

- GitHub: [AdhishMazumder](https://github.com/AdhishMazumder)
- Google Scholar: [Profile](https://scholar.google.com/citations?user=gkdwT58AAAAJ&hl=en)
- ResearchGate: [Profile](https://www.researchgate.net/profile/Adhish-Mazumder-2)
