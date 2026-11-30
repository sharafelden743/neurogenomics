# A Single-Cell RNA-seq Clustering and Cell-Type Annotation Workflow for Exploring Sex-Associated Effects of Plcg2 Deficiency in Mouse Brain

This project uses publicly available single-cell RNA sequencing data from the Gene Expression Omnibus (GEO) database.

- **GEO Accession:** GSE313890
- **Organism:** *Mus musculus*
- **Data type:** Single-cell RNA sequencing (scRNA-seq)
- **Data source:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313890
**Analysis Tools used:** Seurat (R) , singleR , celldex
## Dataset Selection

A subset of four samples was selected from the original 14 samples available in the GSE313890 dataset for exploratory analysis and practical implementation of a Seurat-based scRNA-seq workflow.

The selected samples represent four experimental groups:

| Sample | Experimental Group |
|---|---|
| GSM9377137 | Male WT |
| GSM9377135 | Male HET |
| GSM9377132 | Female WT |
| GSM9377128 | Female HET |

**Note:** This project represents an exploratory analysis of a selected subset of the original dataset, rather than a comprehensive analysis of all 14 samples.

## Project Objective

The main objective is to explore cellular heterogeneity in mouse brain tissue using single-cell transcriptomic data, identify cell clusters, detect cluster-specific marker genes, and perform preliminary cell-type annotation.

## Workflow

1. Data loading
2. Quality control
3. Data normalization
4. Highly variable feature selection
5. PCA and UMAP
6. Clustering
7. Marker gene identification
8. Cell-type annotation and final umap
9. some explorations in clusters 
