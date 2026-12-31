# Zero-Shot Hereditary Cancer VUS Reclassification and Conformal Abstention with ESM‑2 650M and 3B: A Prospective 2023–2026 ClinVar Study of 39,458 Missense Variants

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25845756.svg)](https://doi.org/10.5281/zenodo.25845756)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0000--0746--7947-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0009-0000-0746-7947)
[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![Preprint: CC-BY-4.0](https://img.shields.io/badge/Preprint-CC--BY--4.0-lightgrey.svg)](https://zenodo.org/records/25845756)

**Author:** Godfrey Prince (Independent Researcher · [ORCID: 0009-0000-0746-7947](https://orcid.org/0009-0000-0746-7947))  
**Preprint (Zenodo):** [10.5281/zenodo.25845756](https://zenodo.org/records/25845756)  
**Release Date:** 2026-12-31 · **Version:** 1.0.0

## Abstract

A zero-shot protein-language-model benchmark for hereditary cancer variant reclassification built from 9,372,437 ClinVar rows, filtered to 39,458 canonical GRCh38 missense variants across 12 genes with 100% canonical UniProt reference-amino-acid match. Definitive labels were split by LastEvaluated year into 961 calibration variants (≤2022) and 2,706 prospective test variants (2023–2026) with zero VariationID overlap; 35,787 variants are current VUS. On the prospective test, ESM-2 650M achieved AUROC 0.917 (95% CI 0.905–0.928) and AUPRC 0.886 (0.865–0.904), versus ESM-2 3B at 0.909 / 0.866, BLOSUM62+position at 0.858 / 0.837, and BLOSUM62 at 0.703 / 0.565. Scale was gene-specific: 3B improved APC (+0.142), MLH1 (+0.042), TP53 (+0.019) and BRCA1 (+0.012), while 650M held ATM, MSH2, PALB2 and PTEN. Safe per-gene class-conditional conformal abstention at 95% (ESM-2 650M) achieved 91.5% pathogenic precision (518 calls), 37.8% coverage, a 2.7% false-pathogenic rate among benign variants, and resolved 5,604 of 35,787 current VUS (15.7%); CRC at 95% resolved 14,140 (39.5%) at 94.0% precision. Five sparse genes abstained 100%. ClinVar temporal drift was significant by KS test (650M benign D=0.084, p=0.0045; pathogenic D=0.160, p=8.6e-7), and nominal 99% class-conditional coverage fell to 98.68% for pathogenic variants on pooled thresholds. Total compute was approximately $0.95 on one A100-80GB GPU, with zero LLM calls. The release includes the manuscript, 300 DPI figures, interactive zero-CDN dashboard, verified evaluation JSON, cohort audit, and reproducible source code.

## Keywords

`hereditary cancer`, `variants of uncertain significance`, `VUS`, `ClinVar`, `ESM-2`, `protein language models`, `zero-shot`, `conformal prediction`, `selective abstention`, `BRCA1`, `BRCA2`, `TP53`, `clinical genomics`

## Preprint & Artifacts

- **Full Manuscript PDF:** Available on Zenodo at [https://zenodo.org/records/25845756](https://zenodo.org/records/25845756)
- **Code Repository:** [https://github.com/GodfreyPrince/cancer-vus-conformal-esm2](https://github.com/GodfreyPrince/cancer-vus-conformal-esm2)

> Note: Code and reproducibility scripts in this repository are being staged alongside the Zenodo preprint release. Third-party clinical datasets and model weights are not redistributed.

## Citation

```bibtex
@article{prince_2026_25845756,
  author  = {Prince, Godfrey},
  title   = {Zero-Shot Hereditary Cancer VUS Reclassification and Conformal Abstention with ESM‑2 650M and 3B: A Prospective 2023–2026 ClinVar Study of 39,458 Missense Variants},
  year    = {2026},
  month   = {12},
  publisher = {Zenodo},
  doi     = {10.5281/zenodo.25845756},
  url     = {https://doi.org/10.5281/zenodo.25845756},
  keywords = {hereditary cancer, variants of uncertain significance, VUS, ClinVar, ESM-2, protein language models, zero-shot, conformal prediction, selective abstention, BRCA1, BRCA2, TP53, clinical genomics},
  note    = {Preprint}
}
```

## License

- **Code:** [MIT License](LICENSE)
- **Manuscript & Figures:** Creative Commons Attribution 4.0 International (CC-BY-4.0)
