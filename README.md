spatialNAc
================

<!-- README.md is generated from README.Rmd. Please edit that file -->


<img src="https://github.com/LieberInstitute/spatial_NAc/blob/main/project_overview.png?raw=true" width="1000px" align="left" />


## Overview

Welcome to the `spatialNAc` project! This project involves paired
snRNA-seq and SRT (10x Visium) data as well as several interactive
websites, all of which are publicly accessible for you to browse and
download.

In this project we studied spatially resolved and single nucleus
transcriptomics data from the human Nucleus Accumbens (NAc) from
postmortem human brain samples. From 10 neurotypical controls we
generated spatially-resolved transcriptomics data using using [10x
Genomics
**Visium**](https://www.10xgenomics.com/products/spatial-gene-expression)
across the anterior, intermediate, and posterior NAc. We also generated
single nucleus RNA-seq (**snRNA-seq**) data using [10x Genomics
**Chromium**](https://www.10xgenomics.com/products/single-cell-gene-expression)

This project involves the GitHub repository
[LieberInstitute/NAc](https://github.com/LieberInstitute/spatialNAc)

If you tweet about this website, the data or the R package please use
the <code>\#spatialNAc</code> hashtag. You can find previous tweets that
way as shown
<a href="https://twitter.com/search?q=%23spatialDLPFC&src=typed_query">here</a>.

Thank you for your interest in our work!

## Study Design

**Generation of paired single nucleus RNA-sequencing
(snRNA-seq) and spatially-resolved transcriptomic data across NAc**.
Tissue blocks containing the NAc were dissected from 10 neurotypical
adult donors (6 male, 4 female). Paired single-nucleus RNA sequencing
(snRNA-seq) and spatially-resolved transcriptomics (SRT) data were
generated from adjacent tissue sections using 10x Genomics Chromium and
Visium platforms. To capture the complete NAc, tissue blocks were scored
to align with the width of the Visium capture array and spatial
profiling was performed across 2–5 capture arrays per donor (n = 38
total). snRNA-seq was performed on the same tissue blocks on PI sorted
(PI+) and neuron-enriched (PI+ NeuN+) nuclei. Downstream analyses
included (i) Identification of transcriptionally distinct cell clusters
from snRNA-seq, (ii) Mapping spatial domains in SRT data, (iii)
Integration of snRNA-seq and SRT data via cell-type deconvolution to
resolve spatially-localized populations, (iv) Inference of disease
relevant ligand-receptor (LR)–based cell–cell communication networks,
and (v) Cross-species drug-response mapping by integrating
transcriptional programs derived from rodent datasets with human SRT
data.

## Interactive Websites

All of these interactive websites are powered by open source software,
namely:

- 🔍 [`spatialLIBD`](https://doi.org/10.1186/s12864-022-08601-w)
- 👀 [`iSEE`](https://doi.org/10.12688%2Ff1000research.14966.1)

We provide the following interactive websites, organized by dataset with
software labeled by emojis:

- Visium 
  - 🔍 [spatial NAC](https://interactive.libd.org/spatial_NAC/)
- iSEE
  - 👀 [snRNA_NAC](https://interactive.libd.org/snRNA_NAC/)

## Data Availability  

### Zenodo Archive

There is a Zenodo archive for this repository available at [10.5281/zenodo.17089020](https://doi.org/10.5281/zenodo.17089020)

### Processed Data  

A public globus endpoint was created and contains objects too large for github. It is available at [https://app.globus.org/file-manager?origin_id=1d521cdd-4319-4719-acae-69d9d1ddc843&origin_path=%2F](https://app.globus.org/file-manager?origin_id=1d521cdd-4319-4719-acae-69d9d1ddc843&origin_path=%2F). 

- A processed SpatialExperiment object with the SRT data which includes the spatial domain annotations, RCTD deconvolution weights, and NMF factor projections is located in the spe_shiny directory. 

- A processed SingleCellExperiment object containing cell type labels is located in the sce_isee directory. 

### Raw Data

Sequencing data has been uploaded to GEO with accession numbers [GSE307586](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307586) for spatial data and [GSE307587](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307587) for single nucleus data. Data from Xenium has also been uploaded to GEO with accession number [GSE325489](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325489).

## Contact

We value public questions, as they allow other users to learn from the
answers. If you have any questions, please ask them at
[LieberInstitute/spatialNAc/issues](https://github.com/LieberInstitute/spatialNAc/issues)
and refrain from emailing us. Thank you again for your interest in our
work!

## Citing our work  

We hope that this repository will be useful for your research. Please use the following [BibTeX](https://en.wikipedia.org/wiki/BibTeX) information to cite this code repository as well as the data released by this project. Thank you!

> **Spatiomolecular mapping reveals anatomical organization of heterogeneous cell types in the human nucleus accumbens.**

> Prashanthi Ravichandran, Svitlana V. Bach, Robert A. Phillips, Madeline R. Valentine, Nicholas J. Eagles, Yufeng Du, Ishbel del Rosario, Haya A. AlGrain, Sarah E. Maguire, Ryan A. Miller, Heena R. Divecha, Madhavi Tippani, Kelsey D. Montgomery, Joel E. Kleinman, Shizhong Han, Stephanie C. Page, Thomas M. Hyde, Leonardo Collado-Torres, Alexis Battle, Keri Martinowich, Stephanie C. Hicks, Kristen R. Maynard.

> Neuron 114(23), 4370–4392.e18 (2026); doi: <https://doi.org/10.1016/j.neuron.2026.06.002>

```
@article{Ravichandran2026,
	author = {Prashanthi Ravichandran and Svitlana V. Bach and Robert A. Phillips and Madeline R. Valentine and Nicholas J. Eagles and Yufeng Du and Ishbel del Rosario and Haya A. AlGrain and Sarah E. Maguire and Ryan A. Miller and Heena R. Divecha and Madhavi Tippani and Kelsey D. Montgomery and Joel E. Kleinman and Shizhong Han and Stephanie C. Page and Thomas M. Hyde and Leonardo Collado-Torres and Alexis Battle and Keri Martinowich and Stephanie C. Hicks and Kristen R. Maynard},
	title = {Spatiomolecular mapping reveals anatomical organization of heterogeneous cell types in the human nucleus accumbens},
	journal = {Neuron},
	volume = {114},
	number = {23},
	pages = {4370--4392.e18},
	year = {2026},
	month = {dec},
	doi = {10.1016/j.neuron.2026.06.002},
	url = {https://doi.org/10.1016/j.neuron.2026.06.002},
	publisher = {Elsevier BV}
}
```

Zenodo Archive for this project - Ravichandran, P., Bach, S. V., Phillips III, R. A., Valentine, M. R., Eagles, N. J., Du, Y., del Rosario, I., et al. (2025). LieberInstitute/spatial_NAc Zenodo Archive. Zenodo. [10.5281/zenodo.17089020](https://doi.org/10.5281/zenodo.17089020)

## Internal

- JHPCE locations:
  - `/dcs04/lieber/marmaypag/spatialNac_LIBD4125/spatial_NAc`
