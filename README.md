# Pan-Genome Analysis of Immune Gene Copy Number Variation

## Overview

This repository contains scripts and data for comparative genomic analysis of defense-related genes across wild and domesticated crop species. The analysis focuses on copy number variation (CNV) of immune-related gene families using pan-genome datasets from barley and Solanum species.

## Key Findings

- Wild accessions show systematic expansion of immune gene families compared to domesticated varieties
- Pattern is conserved across both barley and Solanum genera
- Results support strengthened immune surveillance in undomesticated germplasm

## Environments

This analysis uses conda environments defined in:
- `2025pearl-python.yml` - Python environment for data analysis and visualization
- `2025pearl-R.yml` - R environment for statistical analysis

Setup:
```bash
# Python environment
conda env create -f 2025pearl-python.yml
conda activate 2025pearl-python

# R environment  
conda env create -f 2025pearl-R.yml
conda activate 2025pearl-R
```

## Notebooks

Analysis workflows are documented in Jupyter notebooks:
- `finals/Figure_optimizations_on_python.ipynb` - Figure generation and optimization
- `finals/Figure_optimizations_on_python_long.ipynb` - Extended figure analysis
- `reverse-blaster.ipynb` - Reverse gene mapping analysis
- `finals/last-blaster.ipynb` - Final gene identification workflow

## Methods

### Data Sources
- **Barley**: 76 accessions (23 wild, 53 domesticated)
- **Solanum**: 24 species (8 wild, 16 domesticated)
- **Orthology**: OrthoFinder hierarchical orthogroups (HOGs)
- **Functional annotation**: Mercator4 gene annotations

### Analysis Pipeline
1. **Gene Selection**: Curated immune-related gene families
2. **Ortholog Mapping**: N0 (broad taxonomic) → N2 (clade-specific) gene tracing
3. **Copy Number Quantification**: Gene copies per species/accession
4. **Statistical Testing**: Wild vs domesticated enrichment analysis
5. **Visualization**: PLOS-compliant heatmaps with hierarchical clustering

### Key Features
- **Dual orthofinder file handling**: Separates gene lookup (N0) from copy counting (N2)
- **Reverse gene tracing**: Maps HOG IDs back to Arabidopsis orthologs
- **Wild-enrichment filtering**: Focus on significantly expanded gene families
- **Publication-ready outputs**: PLOS Pathogens compliant figures

## Figure

![finals/Figure 1.png](https://gitlab.lrz.de/ge46ban/2025plospathogens-pearl/-/blob/main/finals/Figure1.png?ref_type=heads)

**Fig. 1. Comparative genomic analysis of defense-related genes in wild and domesticated barley (A) and Solanum (B).** Barley: 76 accessions (23 wild, 53 domesticated). Solanum: 24 species (8 wild, 16 domesticated). Gene copy numbers are shown as heat maps, with color intensity indicating abundance. Wild accessions are shown in green, domesticated in brown. All displayed genes are significantly enriched in wild accessions.

## Citation

If you use this analysis pipeline, please cite:

```
[Your Paper Citation Here]
```

## License

This project is licensed under the MIT License - see the LICENSE file for details.

## Contact

For questions about the analysis pipeline or data interpretation, please contact:
Amit Fenn amitfenn@tum.de

## Acknowledgments

- OrthoFinder developers for orthology inference tools
- Mercator4 team for functional annotation pipeline
- Pan-genome consortium contributors for sequence data
