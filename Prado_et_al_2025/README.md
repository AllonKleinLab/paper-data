# Prado *et al.*: single-cell RNA-seq analysis

Code for the single-cell RNA-seq (scRNA-seq) analysis in:

> Prado, M. A.\*, Seguinot, B. O., Jiang, S., Wu, Q. C., Schmidt, P. J., *et al.*, Klein, A. M., Fleming, M. D.\* & Finley, D.\*
> **Programmed elimination of RNA-regulatory systems during erythroid differentiation.**
> *Nature* (2027). DOI: *to be added on publication*

Mouse bone marrow scRNA-seq (10x Genomics) compares a *Ube2h*<sup>fl/fl</sup> (WT) mouse with a *Ube2h*<sup>fl/fl</sup> *EpoR-Cre* (*Ube2h* cKO) mouse. The notebooks here cover:
- quality control and annotation of cell states along erythroid differentiation;
- transfer of the WT cell states to the cKO cells;
- differential expression between cKO and WT in each cell state;
- pseudotime ordering of WT erythropoiesis and clustering of gene expression dynamics.

They make **Fig. 2c, d, f**, **Extended Data Fig. 4a–q** and **Extended Data Fig. 5a, c, d**, and **Extended Data Tables 6–8**.

| Resource | Link |
|---|---|
| Paper | *Nature* (2027), DOI to be added |
| This code | https://github.com/AllonKleinLab/paper-data/tree/master/Prado_et_al_2025 |
| Raw sequencing data and count matrices | GEO [GSE261601](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261601) |
| Interactive viewer (SPRING) | [kleintools.hms.harvard.edu](https://kleintools.hms.harvard.edu/tools/springViewer_1_6_dev.html?client_datasets/Finley_Data/Finley_Data) |
| Processed AnnData file (`.h5ad`) | Zenodo [10.5281/zenodo.24993739](https://doi.org/10.5281/zenodo.24993739) (see [Data](#data)) |
| Proteomics analysis code | https://github.com/prado-lab/CTLH-proteomic-analysis |

---

## Repository contents

```
Prado_et_al_2025/
├── README.md
├── helper_functions.py                       # Klein lab functions (see "Attribution")
├── data/
│   ├── curated_cell_annotations.csv          # final cell state of every cell (5,252 cells)
│   ├── Marker_Genes_and_CellCycle.xlsx       # literature marker genes and cell cycle gene sets
│   └── wt_gene_dynamics_1e6.csv              # smoothed WT gene trajectories along pseudotime
├── Preprocessing - Raw Data and Genotype Concatenation.ipynb
├── Preprocessing - qc and doublets.ipynb.ipynb
├── Preprocessing - cell annotation.ipynb
├── Preprocessing - cell cycle scoring.ipynb
├── Figures - WT embedding, KO label transfer and ED Fig 4a-h_.ipynb
├── Figures - WT embedding, KO label transfer and ED Fig 4a-h.ipynb
├── Supp Table - Bulk Retic DGE Analysis.ipynb
├── Figures - Pseudotime and gene trajectories (ED Fig 4j-k).ipynb
└── Figures - Gene trajectories.ipynb
```

## Notebooks, in the order they were run

| # | Notebook | Input → output | What it does | Panels / tables |
|---|---|---|---|---|
| 1 | `Preprocessing - Raw Data and Genotype Concatenation` | Cell Ranger matrices (GEO) → `220209_ube2h_test_rawdata_NO_INTRONS.h5ad` | Loads the WT and cKO Cell Ranger matrices, labels the genotype, concatenates them, keeps cells with ≥ 500 UMIs and genes with ≥ 5 UMIs | – |
| 2 | `Preprocessing - qc and doublets` | → `220209_singlet_ube2h_test_NO_INTRONS.h5ad` | QC metrics (mitochondrial, ribosomal, hemoglobin), removal of cells with ≥ 20 % mitochondrial UMIs, Scrublet doublet scores, coarse Leiden clusters and UMAP | – |
| 3 | `Preprocessing - cell annotation` | → `220302_CellAnotations_NO_INTRONS.h5ad` | Mapping to the Tusi *et al.* (2018) bone marrow reference, Leiden sub-clustering, marker-gene evidence, and the final curated cell states (`data/curated_cell_annotations.csv`) | – |
| 4 | `Preprocessing - cell cycle scoring` | adds cell cycle columns | Cell cycle program scores and phase for every cell | – |
| 5 | `Figures - WT embedding, KO label transfer and ED Fig 4a-h_` | annotated dataset (notebooks 3–4) → `241231_{wt,ko,combined}_adata.h5ad` | Original WT embedding notebook: removes Dying/Ambiguous cells, embeds the WT cells (PCA, kNN, Leiden, UMAP), Scrublet scores, first KO label transfer. Its last run also redrew the box plots from the final `250101wt_adata.h5ad` | ED4g–h |
| 6 | `Figures - WT embedding, KO label transfer and ED Fig 4a-h` | `241231_combined_adata.h5ad` → **`250101_{wt,ko,combined}_adata.h5ad`** | Final cell states (Retic-0 merged into Retic-1), final WT embedding, transfer of the WT cell states to the cKO cells, figure panels. **Writes the dataset used by every later notebook** | Fig. 2c, 2d; ED4a–f, ED4i; ED5a, 5c, 5d |
| 7 | `Supp Table - Bulk Retic DGE Analysis` | `250101_combined_adata.h5ad` → DEG table | cKO vs WT differential expression in each cell state and in all reticulocytes pooled ("Retic_Bulk") | Fig. 2f; ED Table 8 |
| 8 | `Figures - Pseudotime and gene trajectories (ED Fig 4j-k)` | `250101_combined_adata.h5ad` → `wt_gene_dynamics_1e6.csv` | Diffusion pseudotime of WT erythroid cells, cell-state transitions along pseudotime, smoothed expression trajectory of every gene | ED4j–k |
| 9 | `Figures - Gene trajectories` | `wt_gene_dynamics_1e6.csv` → figures and tables | Clustering of the gene trajectories (Ward linkage, 17 clusters) and GO enrichment (Enrichr) | ED4l–q; ED Tables 6, 7 |

Each notebook starts with a markdown cell describing its input, steps and outputs. Panels not made by this code: Fig. 2a, b, e (imaging), Fig. 2g, and ED5e (qPCR).

### Notes on the notebooks
- **Notebooks 1–4 and 8** were cleaned for this release: their paths point to a data folder (`data_dir`), and each writes new files with a `_rerun` suffix so the original files are not overwritten.
- **Notebooks 5, 6, 7 and 9** are the notebooks that made the published figures. They were annotated with markdown and comments, but their code and outputs are unchanged. Their file paths point to the computers they were run on (the O2 cluster at Harvard Medical School, or a laptop), so set the paths to your copy of the data before rerunning them.
- **Changes not in the code.** Comparing the input and output files of notebook 6 shows three steps whose cells are no longer in the notebook. All are described in its first cell:
  - the 60 WT Retic-0 cells were relabelled Retic-1;
  - one WT cell was relabelled from EBI to Non-Erythroid;
  - 9 cKO cells with an *Ambiguous* transferred label were removed (2,831 → 2,822 cKO cells).
- **Doublets.** Scrublet doublet scores are recorded (`obs['doublet_score']`), but doublets were not removed from the final dataset.
- **Run order:** notebook 8 must run before notebook 9.

---

## Data

GitHub cannot store files larger than 100 MB, so the final processed dataset is deposited on Zenodo: [10.5281/zenodo.24993739](https://doi.org/10.5281/zenodo.24993739).

| File | Size | Read by | Where |
|---|---|---|---|
| `250101_combined_adata.h5ad`: final WT + cKO dataset (5,182 cells; layers `raw`, `cp10k`, `log1p`, `z_score`; `obs['cell_annotations']`, `obs['Genotype']`, QC metrics, `obsm['X_umap']`) | 740 MB | notebooks 5 (ED4g–h), 7, 8, 9 | Zenodo ([10.5281/zenodo.24993739](https://doi.org/10.5281/zenodo.24993739)) |
| `data/wt_gene_dynamics_1e6.csv`: smoothed trajectories (101 pseudotime points × 6,590 genes) | 9 MB | notebook 9 | this repository |
| `data/curated_cell_annotations.csv`: final cell state of every cell | 0.2 MB | notebook 3 | this repository |
| `data/Marker_Genes_and_CellCycle.xlsx`: literature marker genes (Extended Data Table 5) and cell cycle gene sets | 24 KB | notebooks 3, 4, 6 | this repository |
| Cell Ranger count matrices (`raw_feature_bc_matrix`) | – | notebook 1 | GEO GSE261601 |

**Which steps can be rerun from the deposited data:**
- **All scRNA-seq figure panels and tables** (notebooks 7–9, and the ED4g–h box plots) can be regenerated from `250101_combined_adata.h5ad` and the files in `data/`.
- **Notebook 5's ED4g–h box plots** read `250101wt_adata.h5ad`. This is the WT subset of the combined file (identical cells, UMAP, cell states, QC metrics and expression values), so you can make it with `adata[adata.obs.Genotype == 'WT']`.
- **The preprocessing (notebooks 1–6)** is included as a record of how the dataset was made. It can be started from the Cell Ranger matrices on GEO. The intermediate files are not deposited, and the Leiden clustering and UMAP steps do not reproduce exactly on other computers. The final cell state of every cell is in `data/curated_cell_annotations.csv`.

The processed file on GEO (`240313_intron_included_Adata.h5ad`, 5,191 cells) was made from counts that include intronic reads. The figures use the intron-excluded data above (`250101_combined_adata.h5ad`, 5,182 cells).

### External reference files
| File | Used in | Source |
|---|---|---|
| `bBM_reference_QW-adj.h5ad` | notebook 3 (reference mapping) | Published mouse bone marrow scRNA-seq from Tusi *et al.*, *Nature* 555, 54–60 (2018), available from GEO [GSE89754](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89754). The notebook expects it as an AnnData file with the reference cell states in `obs['leiden_label']`. |
| `regev_lab_cell_cycle_genes.txt` | notebook 2 (S and G2/M scores) | Tirosh *et al.*, *Science* 352, 189–196 (2016), mouse gene symbols |

---

## Software

Sequencing reads were aligned with Cell Ranger v6.0.1 to the mm10-2020 (GRCm38) reference.

The Methods list the versions used for the original analysis (Python 3.7.12): scanpy 1.9.1, numpy 1.21.6, scipy 1.7.3, pandas 1.3.5, csaps 1.1.0, matplotlib 3.5.0, Scrublet 0.2.3.

To rerun the notebooks on a current computer, we recommend this environment. It reproduces the published pseudotime ordering and Scrublet scores:

```bash
conda create -n prado2025 python=3.10
conda activate prado2025
pip install scanpy==1.10.4 anndata==0.11.1 numpy==1.26.4 scipy==1.14.1 pandas==2.2.3 \
            scikit-learn==1.5.2 umap-learn==0.5.7 pynndescent==0.5.13 numba==0.60.0 \
            csaps==1.2.0 scrublet==0.2.3 leidenalg seaborn openpyxl gseapy jupyter
```

**Use numpy < 2.** With numpy ≥ 2 the diffusion map changes, so the pseudotime ordering (ED4j–q) no longer matches. Scrublet 0.2.3 also returns all-zero doublet scores without an error.

GO enrichment (ED4q, Extended Data Table 7) uses the Enrichr web service through `gseapy.enrichr`, so it needs an internet connection. Enrichr libraries change over time, so a rerun may differ slightly from the published results.

---

## Methods summary

- **Cell states.** Leiden clusters of the WT cells were annotated with literature marker genes (Extended Data Table 5), checked against the Tusi *et al.* (2018) bone marrow reference, and curated by hand:
  - erythroblastic island macrophages (EBI): macrophage markers (*Vcam1*, *C1qc*, *Fcer1g*);
  - pyrenocytes (extruded nuclei): high *Malat1*/*Neat1* and a low fraction of hemoglobin transcripts.
- **cKO cell states.** cKO cells were projected into a PCA space learned from the WT cells, and each took the cell state of the majority (≥ 5) of its 10 nearest WT cells. Two cKO clusters were corrected by hand to EBI.
- **Differential expression.** In each cell state, and in all reticulocytes pooled, cKO cells were compared with WT cells using `scanpy.tl.rank_genes_groups` on log(1 + CP10K) values, with three tests: *t*-test, *t*-test with overestimated variance, and Wilcoxon. A gene is differentially expressed if its Benjamini–Hochberg adjusted *P* < 0.05 with at least one test. No fold-change cutoff was used.
- **Pseudotime.** WT erythroid cells (CEP to Retic-2) were ordered by diffusion pseudotime (50 diffusion components) from a CEP root cell. Ranks were scaled to 0–1. The transition between consecutive cell states is where 80 % of the earlier state's cells have been passed.
- **Gene dynamics.**
  - For every gene detected in ≥ 20 cells, CP10K values along the ordering were median-filtered (10 cells) and fitted with a cubic smoothing spline (`csaps`, smoothing 10<sup>−6</sup>) at 101 points.
  - Each trajectory was min-max scaled.
  - Trajectories were clustered by Ward linkage on Euclidean distances, cut at height 9.75 (17 clusters).

Full details are in the Methods of the paper.

---

## Attribution

`helper_functions.py` comes from the Klein lab **klunctions** repository: https://github.com/AllonKleinLab/klunctions/tree/master/sam/Analysis/scBasics. It provides the PCA projection and nearest-neighbour functions used for the reference mapping (notebook 3) and the cKO label transfer (notebooks 5 and 6). The only change is a one-line conversion (`Z = np.asarray(Z)`) in `classifier_learn_pca_projection` and `classifier_apply_pca_projection`, needed for scikit-learn ≥ 1.6.

## Contact

Questions about this code: Qiu C. Wu (Klein Lab, Department of Systems Biology, Harvard Medical School), or open an issue. Questions about the paper: the corresponding authors, Miguel A. Prado, Mark D. Fleming and Daniel Finley.
