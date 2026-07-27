Autoencoder vs. PCA for breast cancer subtype separation

This project ests whether a nonlinear autoencoder learns a latent
representation of TCGA-BRCA RNA-seq expression data that separates PAM50
molecular subtypes (Luminal A/B, HER2-enriched, Basal-like) better than
linear PCA.

Research question:

Can a nonlinear autoencoder trained on TCGA-BRCA RNA-seq expression data
learn a compressed latent representation that separates breast cancer
molecular subtypes better than PCA, and does that latent space capture
biologically meaningful structure?

Pipeline:

1. Pre-rpocessing (vst_normalize.R) — variance-stabilizing
   transform on raw counts (DESeq2), filter to the top N most variable
   genes.
2. PCA, autoencoder creation and training, and evaluation (pipeline.py) —
   one script covering gene filtering, train and test splitting, linear PCA
   reduction, a single-layer autoencoder,
   and a side-by-side silhouette score table comparing the two
   representations against the known PAM50 labels.
3. Notebook (analysis.ipynb) — ties the full pipeline
   together with figures and results, calling the functions in
   pipeline.py.


Data

This repo does not redistribute TCGA data. Raw counts and PAM50 labels
were retrieved via TCGAbiolinks (R), using GDCquery/GDCdownload/GDCprepare
for expression data and TCGAquery_subtype() for subtype labels.



Install

```bash
conda env create -f environment.yml
conda activate rnaseq-ae
```

R with `DESeq2` and `TCGAbiolinks` installed is required for data
retrieval and normalization (run separately, in R or RStudio, not part
of the conda env above):

```r
install.packages("BiocManager")
BiocManager::install("DESeq2")
BiocManager::install("TCGAbiolinks")
```

Run

1. Normalize counts in R:
```bash
   Rscript vst_normalize.R
```

2. Launch the notebook:
```bash
   jupyter notebook
```
   Open analysis.ipynb and run all cells top to bottom; figures will be in the figures/ subdirectory



Repo structure

```
.
├── README.md
├── environment.yml
├── vst_normalize.R      # DESeq2 VST normalization (R)
├── pipeline.py           # preprocessing, PCA, autoencoder, evaluation — all in one
├── analysis.ipynb        # main pipeline notebook
├── data/                  # place raw_counts.csv, pam50_labels.csv here (not committed)
└── figures/               # output figures (not committed)
```