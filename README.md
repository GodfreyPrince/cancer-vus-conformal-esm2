# Zero-Shot Hereditary Cancer VUS Reclassification and Conformal Abstention with ESM‑2 650M and 3B: A Prospective 2023–2026 ClinVar Study of 39,458 Missense Variants

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25845756.svg)](https://doi.org/10.5281/zenodo.25845756)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Dr. Godfrey Prince  
**Affiliation:** Department of AI & Analytics, Apollo Hospitals, Chennai, Tamil Nadu 600008, India  
**ORCID:** [0009-0000-0746-7947](https://orcid.org/0009-0000-0746-7947)  
**Preprint (Zenodo):** [10.5281/zenodo.25845756](https://doi.org/10.5281/zenodo.25845756)  
**Contact:** drgodfreyprince_a@apollohospitals.com

## Abstract

A zero-shot protein-language-model benchmark for hereditary cancer variant reclassification built from 9,372,437 ClinVar rows, filtered to 39,458 canonical GRCh38 missense variants across 12 genes with 100% canonical UniProt reference-amino-acid match. Definitive labels were split by LastEvaluated year into 961 calibration variants (≤2022) and 2,706 prospective test variants (2023–2026) with zero VariationID overlap; 35,787 variants are current VUS. On the prospective test, ESM-2 650M achieved AUROC 0.917 (95% CI 0.905–0.928) and AUPRC 0.886 (0.865–0.904), versus ESM-2 3B at 0.909 / 0.866, BLOSUM62+position at 0.858 / 0.837, and BLOSUM62 at 0.703 / 0.565. Scale was gene-specific: 3B improved APC (+0.142), MLH1 (+0.042), TP53 (+0.019) and BRCA1 (+0.012), while 650M held ATM, MSH2, PALB2 and PTEN. Safe per-gene class-conditional conformal abstention at 95% (ESM-2 650M) achieved 91.5% pathogenic precision (518 calls), 37.8% coverage, a 2.7% false-pathogenic rate among benign variants, and resolved 5,604 of 35,787 current VUS (15.7%); CRC at 95% resolved 14,140 (39.5%) at 94.0% precision. Five sparse genes abstained 100%. ClinVar temporal drift was significant by KS test (650M benign D=0.084, p=0.0045; pathogenic D=0.160, p=8.6e-7), and nominal 99% class-conditional coverage fell to 98.68% for pathogenic variants on pooled thresholds. Total compute was approximately $0.95 on one A100-80GB GPU, with zero LLM calls. The release includes the manuscript, 300 DPI figures, interactive zero-CDN dashboard, verified evaluation JSON, cohort audit, and reproducible source code.

## Included Release Artifacts

| File | Size |
| --- | ---: |
| `CITATION.cff` | 2,529 B |
| `LICENSE` | 1,071 B |
| `README.md` | 4,017 B |
| `fig1_per_gene_auroc_scaling.png` | 363,268 B |
| `fig2_conformal_vus_resolution.png` | 612,003 B |
| `fig3_temporal_drift_and_abstention.png` | 441,637 B |
| `p5_cancer_vus_dashboard.html` | 144,046 B |
| `paper.pdf` | 639,075 B |
| `project_05_cancer_vus.md` | 51,220 B |
| `vus_eval_results.json` | 2,951,036 B |

## Citation

See [`CITATION.cff`](CITATION.cff) or cite the Zenodo preprint:

> Prince, G. (2026). *Zero-Shot Hereditary Cancer VUS Reclassification and Conformal Abstention with ESM‑2 650M and 3B: A Prospective 2023–2026 ClinVar Study of 39,458 Missense Variants*. Zenodo. https://doi.org/10.5281/zenodo.25845756

## License

Code and repository release metadata are released under the [MIT License](LICENSE). The preprint manuscript (`paper.pdf`) follows the terms on Zenodo ([https://doi.org/10.5281/zenodo.25845756](https://doi.org/10.5281/zenodo.25845756)).
