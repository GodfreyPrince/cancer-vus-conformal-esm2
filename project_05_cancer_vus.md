# Zero-Shot Hereditary Cancer VUS Reclassification and Conformal Abstention with ESM‑2 650M and 3B: A Prospective 2023–2026 ClinVar Study of 39,458 Missense Variants

**Project 5 · Clinical AI Under Pressure**  
**Report date:** 31 December 2026  
**Data freeze / JSON generation:** `results/vus_eval_results.json` generated `2026-12-31T16:59:05Z`; cohort audit `results/clinvar_audit.json` generated `2026-12-31T16:12:42Z`  
**Design:** Zero-shot protein-language-model benchmark with strict temporal validation (calibration ≤2022, prospective test 2023–2026) and conformal selective abstention on current, unlabeled ClinVar variants of uncertain significance (VUS).  
**Clinical status:** Research evaluation only. No prospective clinical deployment, external-site validation, or clinical-benefit claim. The scores are research evidence, not a validated ACMG/AMP classification.

---

## Abstract

**Background.** Hereditary cancer genetics is limited by variants of uncertain significance (VUS): in this ClinVar extract, 90.7% of retained missense variants are VUS. Protein language models can score missense variants zero-shot, but their ranking performance, calibration, and safe behavior under temporal label drift are not established prospectively.

**Methods.** We streamed 9,372,437 rows from ClinVar `variant_summary.txt.gz` (GRCh38, 460.5 MB compressed) and retained 39,458 canonical single-nucleotide missense variants across 12 hereditary cancer genes (BRCA1, BRCA2, TP53, MLH1, MSH2, MSH6, PMS2, PALB2, ATM, CHEK2, APC, PTEN) with ≥1 review star, non-conflicting classifications, germline origin, canonical RefSeq transcripts, and an exact canonical UniProt reference residue match (100%; 0 mismatches). Definitive labels were split by `LastEvaluated` year: 961 calibration variants (≤2022; 384 P/LP, 577 B/LB) and 2,706 prospective test variants (2023–2026; 1,063 P/LP, 1,643 B/LB), with zero VariationID overlap. We scored every variant zero-shot with masked-marginal ESM-2 650M and 3B likelihood ratios and compared them with BLOSUM62 and a cross-fitted BLOSUM62+position baseline. Prospective AUROC and AUPRC used 2,000-replicate bootstrap 95% intervals (master seed 2026). Selective abstention used class-conditional split conformal, conformal risk control (CRC), and precision-empirical thresholds calibrated only on ≤2022 labels, evaluated under a safe per-gene policy on the prospective test and on 35,787 current VUS.

**Results.** On the 2023–2026 prospective test (n=2,706), ESM-2 650M achieved AUROC 0.917 (95% CI 0.905–0.928) and AUPRC 0.886 (0.865–0.904), versus ESM-2 3B at 0.909 (0.897–0.920) and 0.866 (0.844–0.886), BLOSUM62+position at 0.858 (0.843–0.873) and 0.837 (0.817–0.856), and BLOSUM62 at 0.703 (0.683–0.723) and 0.565 (0.535–0.593). Scale helped gene-specifically: 3B improved APC (+0.142), MLH1 (+0.042), TP53 (+0.019), and BRCA1 (+0.012) AUROC, while 650M remained higher on ATM (−0.019 for 3B), MSH2 (−0.037), PALB2 (−0.024), and PTEN (−0.041). Under the safe per-gene policy with ESM-2 650M, class-conditional conformal at 95% achieved 91.5% pathogenic precision (518 calls), 37.8% coverage, 2.7% false-pathogenic rate among benign variants, and resolved 5,604 of 35,787 current VUS (15.7%; 1,717 pathogenic, 3,887 benign), keeping 30,183 as VUS. CRC at 95% was less conservative: 94.0% precision, 67.5% coverage, 2.1% false-pathogenic rate, and 14,140 VUS resolved (39.5%). Five sparse genes (APC, CHEK2, PALB2, PMS2, PTEN) abstained 100%. Both true-class score distributions shifted between calibration and test (benign KS D=0.084, p=0.0045; pathogenic KS D=0.160, p=8.6×10⁻⁷), and nominal 99% class-conditional coverage on pooled thresholds fell prospectively for pathogenic variants (99.48% calibration → 98.68% test; 3B held at 99.53%). Compute cost was approximately $0.95 on one A100-80GB GPU (15.2 minutes of scoring).

**Conclusions.** Zero-shot ESM-2 is a strong ranking baseline for hereditary cancer missense variants and beats a fitted sequence baseline, but model scale is not uniformly better across genes. Conformal abstention can safely triage a fraction of real VUS, with the choice of rule trading resolution against false calls. ClinVar temporal drift breaks exchangeability; nominal guarantees must be paired with prospective monitoring, and achieved prospective metrics should drive clinical interpretation.

---

## 1. Introduction

Variant interpretation in hereditary cancer requires distinguishing pathogenic from benign sequence changes to guide surveillance, risk-reducing surgery, and family testing. The ACMG/AMP framework codifies evidence into pathogenic and benign criteria, including computational evidence for missense variants (Richards et al., 2015; Tavtigian et al., 2018). Despite this framework, a large and growing fraction of observed missense variants remain classified as variants of uncertain significance (VUS). VUS are clinically actionable only as uncertainty: they cannot justify a change in care, yet they consume review capacity and are frequently reclassified as evidence accumulates (Landrum et al., 2018).

Protein language models offer a zero-shot route to functional effect prediction. ESM-2 models trained on evolutionary-scale sequence data can score a masked amino-acid substitution by comparing the likelihood of the mutant and wild-type residues at that position (Rives et al., 2021; Lin et al., 2023). Brandes et al. (2023) showed that such likelihood ratios predict disease variant effects genome-wide, motivating their use as a computational component of missense interpretation. For hereditary cancer specifically, zero-shot scores are attractive because they require no gene-specific labeled training data and can be computed for every possible missense change. Yet the operational question is not only whether a model ranks variants, but whether its thresholded calls are safe enough to resolve a real VUS, and whether that safety survives the label evolution that is endemic to ClinVar.

Two statistical issues complicate the translation. First, any threshold selected to achieve a target precision or false-call rate must be calibrated on representative data. Split conformal prediction provides distribution-free coverage guarantees under exchangeability (Vovk et al., 2005; Angelopoulos & Bates, 2021), and conformal risk control extends the idea to bounded expected loss (Angelopoulos et al., 2024). Selective classification formalizes the abstention tradeoff (Chow, 1970; Geifman & El-Yaniv, 2017). For clinical VUS triage, a procedure must say “keep as VUS” when evidence is insufficient, not force a binary call. Second, ClinVar labels and variant mix evolve over time. A calibration set from ≤2022 is not exchangeable with a 2023–2026 prospective slice, so nominal conformal guarantees should be understood as calibration-set statements, not promises about future clinical performance. Prospective achieved metrics under a strict temporal split are the appropriate evidence.

In this study, we build a leakage-free ClinVar benchmark for 12 hereditary cancer genes, score 39,458 canonical missense variants zero-shot with ESM-2 650M and 3B at 1,022-aa resolution, and evaluate three families of selective abstention procedures on a strict prospective temporal test set and on 35,787 current VUS. We ask four questions:

1. How well do zero-shot ESM-2 scores rank prospective 2023–2026 ClinVar labels compared with simple sequence baselines?
2. Does scale from 650M to 3B improve discrimination uniformly across genes?
3. Can conformal or precision-controlled thresholds resolve real VUS with acceptable achieved pathogenic precision and low false-call rates?
4. How strongly does ClinVar temporal drift affect nominal coverage and what does that imply for deployment?

The answers are intentionally reported alongside their failure modes: ESM-2 is a strong ranking model but not uniformly improved by scale; safe per-gene abstention resolves a useful subset of VUS while leaving sparse genes untouched; and temporal drift makes nominal guarantees unreliable in the direction of optimism for some classes.

---

## 2. Methods

### 2.1 Data source and cohort construction

ClinVar `variant_summary.txt.gz` was downloaded from the NCBI FTP mirror at the documented URL (`https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz`). The compressed file was 460.5 MB (SHA-256 `69756f2a5db943e6653b281ccc4ab70cd178e4628cd3b6404f65f36c4467bcdb`); it was streamed directly in Python without writing an uncompressed copy. The audit scanned 9,372,437 rows in 43.7 seconds.

Retention criteria were prespecified in the audit and applied in one pass:

- **Assembly:** GRCh38.
- **Variant type:** single nucleotide variant.
- **Review status:** at least one gold star; allowed categories were single submitter, multiple submitters without conflicts, expert-panel reviewed, and practice guideline; conflicting classifications and no-assertion entries were excluded.
- **Origin:** somatic-only variants were excluded; germline variants were kept.
- **Transcript:** canonical RefSeq transcript only.
- **HGVS:** clean missense protein change `p.Xxx123Yyy` with wild-type ≠ mutant and both among the standard 20 amino acids.
- **Reference check:** the wild-type amino acid must match the canonical UniProt sequence at that position (`seq[pos-1] == wt_aa`). This check passed for all 39,458 retained variants (0 mismatches); 143 APC isoform mismatches were excluded before retention.
- **Deduplication:** VariationID uniqueness was enforced; duplicates were merged or excluded with conflict logging.

The audit records 35,787 current VUS (`ClinicalSignificance` starting with “Uncertain significance”), 2,220 definitive benign/likely benign variants, and 1,451 definitive pathogenic/likely pathogenic variants. VUS-High and VUS-Mid subtypes were retained within the VUS cohort and itemized per gene in the audit JSON; they are not given a binary label. Review-star distribution was 20,096 one-star, 18,211 two-star, and 1,151 three-star variants.

The 12 genes were selected as a core panel of 10 (BRCA1, BRCA2, TP53, MLH1, MSH2, MSH6, PMS2, PALB2, ATM, CHEK2) plus APC and PTEN, which passed the same filters. Table 1 gives per-gene counts.

**Table 1. Retained ClinVar cohort by gene, label counts, temporal split sizes, and prospective AUROC.**

| Gene | Total | P/LP | B/LB | VUS | Calibration P/B | Prospective test P/B | 650M AUROC | 3B AUROC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| APC | 7,607 | 19 | 68 | 7,520 | 1/14 | 18/54 | 0.709 | 0.851 |
| ATM | 7,638 | 102 | 202 | 7,334 | 17/25 | 85/177 | 0.885 | 0.866 |
| BRCA1 | 2,598 | 228 | 456 | 1,914 | 72/160 | 155/296 | 0.948 | 0.960 |
| BRCA2 | 4,387 | 125 | 732 | 3,530 | 23/157 | 102/575 | 0.891 | 0.889 |
| CHEK2 | 1,779 | 8 | 12 | 1,759 | 0/3 | 8/9 | 0.986 | 1.000 |
| MLH1 | 1,995 | 193 | 37 | 1,765 | 113/31 | 80/6 | 0.935 | 0.977 |
| MSH2 | 2,143 | 149 | 301 | 1,693 | 61/99 | 88/202 | 0.938 | 0.901 |
| MSH6 | 4,124 | 71 | 83 | 3,970 | 27/33 | 44/50 | 0.988 | 0.988 |
| PALB2 | 2,609 | 11 | 82 | 2,516 | 0/7 | 11/75 | 0.910 | 0.886 |
| PMS2 | 2,576 | 35 | 80 | 2,461 | 4/19 | 31/61 | 0.980 | 0.972 |
| PTEN | 1,038 | 274 | 10 | 754 | 51/0 | 220/10 | 0.992 | 0.951 |
| TP53 | 964 | 236 | 157 | 571 | 15/29 | 221/128 | 0.923 | 0.942 |
| **Total** | **39,458** | **1,451** | **2,220** | **35,787** | **384/577** | **1,063/1,643** | — | — |

### 2.2 Temporal split and leakage control

Each variant with a definitive label was assigned using the `LastEvaluated` year:

- **Calibration:** LastEvaluated year ≤2022 (range 2012–2022; n=961; 384 P/LP, 577 B/LB).
- **Prospective test:** LastEvaluated year 2023–2026 (range 2023–2026; n=2,706; 1,063 P/LP, 1,643 B/LB).
- **Unassigned labeled:** 4 variants with a definitive label but no usable evaluation year; they were excluded from calibration and test.

Zero VariationID overlap between calibration and prospective test was verified (`calibration_vs_prospective_overlap = 0`), VUS were disjoint from labeled variants (`vus_vs_labeled_overlap = 0`), and all calibration and prospective test variants were labeled. No 2023–2026 label was used to fit a baseline, choose a feature, or select a threshold. Current VUS were never used for calibration or threshold selection.

### 2.3 Protein sequences and variant windows

Canonical UniProt sequences were fetched for the 12 genes and verified for expected length and sequence SHA-256. The protein lengths range from 393 aa (TP53) to 3,418 aa (BRCA2); the sequence audit confirms every length matches the expected UniProt length.

ESM-2 was run with a maximum window of 1,022 amino acids. For proteins of length ≤1,022, the full sequence was used (10,495 variants). For longer proteins, a centered 1,022-aa window was taken around the mutated position and clamped at the N- and C-termini, always containing the exact mutated position (28,963 variants); no silent truncation or residue shifting was allowed. The scoring metadata records the window start, end, length, position within window, and terminal clamping for every variant.

### 2.4 Zero-shot ESM-2 scoring

We used Hugging Face checkpoints `facebook/esm2_t33_650M_UR50D` and `facebook/esm2_t36_3B_UR50D`. For each variant, the wild-type residue at the mutated position was masked in the input sequence, and the model produced log-probabilities for the wild-type and mutant amino acids. The raw masked-marginal likelihood ratio is

$$\mathrm{LLR} = \log P(\text{mut} \mid \text{masked sequence}) - \log P(\text{wt} \mid \text{masked sequence}).$$

Because a deleterious substitution is less likely than the wild-type residue, the evaluation score is oriented as

$$s = -\mathrm{LLR} = \log P(\text{wt} \mid \text{masked}) - \log P(\text{mut} \mid \text{masked}),$$

so higher scores mean more pathogenic for every model. Scores were computed in BF16 on an A100-80GB with batch size 64 for 650M and 32 for 3B. Scoring 39,458 variants required 15,438 unique masked requests and 6,191 unique sequence windows. The 650M run took 239.6 s (164.7 variants/s); the 3B run took 672.4 s (58.7 variants/s). Each output row records the mutation, wild-type and mutant log-probabilities, the raw LLR, window coordinates, model identifier, and a checked identity `llr == logp_mut - logp_wt`.

### 2.5 Baselines

**BLOSUM62.** The standard BLOSUM62 substitution matrix (Henikoff & Henikoff, 1992) was used as a baseline, oriented as −BLOSUM62(wt, mut) so that higher means more pathogenic.

**BLOSUM62+position.** This cross-fitted logistic-regression baseline combines the BLOSUM62 score, relative protein position, a calibration-only Dirichlet-smoothed per-residue pathogenicity prior, and gene indicators. All features are fit using ≤2022 calibration labels only. Calibration scores are out-of-fold across 5 folds, so a calibration variant's position prior and logistic model exclude its own label; prospective test and VUS scores use the model fit on all calibration rows. This prevents optimistic self-leakage that would invalidate conformal thresholds.

### 2.6 Prospective discrimination metrics

AUROC and AUPRC were computed on the 2,706 prospective test variants. Confidence intervals use 2,000 bootstrap replicates; per-slice bootstrap seeds were drawn once from `numpy.default_rng(2026)` in sorted slice order and reused across models for paired comparisons. AUPRC is also reported relative to the test prevalence (39.28% P/LP); for ESM-2 650M, AUPRC was 2.25× prevalence.

### 2.7 Conformal and precision-controlled selective abstention

All selective thresholds were calibrated exclusively on the 961 ≤2022 labeled variants. Let scores be oriented so higher is more pathogenic. A decisive Pathogenic call requires the score to clear the pathogenic threshold and not be captured by the benign rule; a decisive Benign call requires the score to clear the benign threshold and not be captured by the pathogenic rule. Any score in the overlap region is abstained (kept as VUS). Formally, with thresholds $\tau_P$ and $\tau_B$, the prediction is Pathogenic if $s \ge \tau_P$ and $s > \tau_B$, Benign if $s \le \tau_B$ and $s < \tau_P$, and abstain otherwise.

We evaluated four method families at nominal 95% and 99% levels:

1. **Class-conditional split conformal** (`class_conditional_conformal_{95,99}`): For the pathogenic threshold, let $j = \lfloor (n_P+1)\alpha \rfloor$ and take the $j$-th smallest positive calibration score (with the natural boundary conventions for small counts); for the benign threshold, take the $(n_B-j+1)$-th smallest benign calibration score. With continuous scores this yields $P(s \ge \tau_P \mid \text{P/LP}) \ge 1-\alpha$ and $P(s \le \tau_B \mid \text{B/LB}) \ge 1-\alpha$. Because a decisive call also excludes the opposite class, the false-Pathogenic rate among benign variants is bounded by $\alpha$ under exchangeability.
2. **Conformal risk control (CRC)** (`conformal_risk_control_fpr_{95,99}`): Following Angelopoulos et al. (2024), choose thresholds for the binary marginal losses $1\{s \ge \tau \text{ and benign}\}$ and $1\{s \le \tau \text{ and pathogenic}\}$ so that each false-call probability is bounded by $\alpha$ under exchangeability. The implementation checks feasibility with $k_{\max} = \lfloor \alpha(n+1) - 1 \rfloor$ on the calibration set.
3. **Precision-empirical** (`precision_empirical_{95,99}`): Choose thresholds on ≤2022 data so that empirical calibration precision among selected calls is at least the target (95% or 99%), with at least 30 calibration calls per side; if no threshold meets the target, that side makes no calls.
4. **Precision-CP-certified** (`precision_cp_certified_{95,99}`): Same as precision-empirical but additionally requiring a one-sided 95% Clopper-Pearson lower confidence bound on calibration precision to be at least the target. This is intentionally conservative and often returns no calls.

**Safe per-gene policy (primary).** Each gene's thresholds were calibrated on that gene's ≤2022 labeled variants. A gene is eligible only if it has at least 10 calibration variants in each class; for class-conditional conformal, at least one class must additionally reach the order-statistic requirement. Ineligible genes (APC, CHEK2, PALB2, PMS2, PTEN) abstain every variant and keep it as VUS. This per-gene policy avoids applying a pooled score threshold across genes with different score scales. The pooled global-threshold results are also stored as a diagnostic, not the primary clinical interpretation.

### 2.8 Current VUS resolution

The 35,787 current VUS are unlabeled. We report only the counts and fractions resolved to Pathogenic or Benign and the fraction abstained (kept as VUS), under the safe per-gene policy and, for diagnosis, the pooled global-threshold policy. Resolution of an unlabeled VUS is not evidence that the call is correct; the prospective labeled test is the source of achieved precision and error rates.

### 2.9 Temporal distribution-shift diagnostics

For each model and true class (benign and pathogenic), the ≤2022 calibration score distribution was compared with the 2023–2026 prospective test distribution using a two-sample Kolmogorov-Smirnov test. We report the KS statistic, p-value, class means, and quantiles (1st, 5th, 10th, 50th, 90th, 95th, 99th). Significant differences indicate violation of the exchangeability assumption behind split-conformal coverage, and motivate reporting achieved prospective metrics alongside nominal guarantees. We also report nominal versus achieved class-conditional coverage for pooled thresholds at 95% and 99%.

### 2.10 Reproducibility and software

The cohort build, scoring, baseline fitting, evaluation, and audit are separate scripts (`data/build_clinvar_dataset.py`, `src/score_esm2.py`, `src/baselines.py`, `src/evaluate_vus.py`). An offline synthetic smoke test validates window indexing, conformal math, bootstrap behavior, and zero-overlap splitting without GPU access. The evaluation JSON includes full threshold metadata, calibration confusion counts, Wilson intervals, per-gene calibrated records, and a verification block confirming zero overlap and reference-AA identity. The environment used PyTorch 2.15.0+cu132 and Transformers 5.27.1.

---

## 3. Results

### 3.1 Cohort verification

The final cohort contains 39,458 variants across 12 genes: 35,787 current VUS (90.7%), 2,220 B/LB, and 1,451 P/LP. The temporal split is strict: 961 calibration variants from 2012–2022 and 2,706 prospective test variants from 2023–2026, with 0 overlapping VariationIDs and 0 VUS-labeled overlap. Reference amino-acid matching passed for all 39,458 retained variants (0 mismatches). All 12 gene sequences match expected UniProt lengths. Four labeled variants with missing evaluation year remain unassigned and were excluded from both calibration and test.

### 3.2 Overall prospective discrimination

Table 2 and Figure 1A show overall prospective discrimination. ESM-2 650M achieved AUROC 0.917 (95% CI 0.905–0.928) and AUPRC 0.886 (0.865–0.904). ESM-2 3B was slightly lower overall at AUROC 0.909 (0.897–0.920) and AUPRC 0.866 (0.844–0.886). BLOSUM62+position was a strong fitted baseline at AUROC 0.858 (0.843–0.873) and AUPRC 0.837 (0.817–0.856), far above raw BLOSUM62 at AUROC 0.703 (0.683–0.723) and AUPRC 0.565 (0.535–0.593).

The 650M model's AUROC advantage over 3B is 0.0085 with overlapping bootstrap intervals; the nested CIs do not establish superiority for ranking overall. The clearer signal is that both ESM-2 models outperform raw BLOSUM62 by more than 0.20 AUROC and outperform the fitted BLOSUM62+position baseline by approximately 0.05–0.06 AUROC. Calibration-set reference AUROC was 0.921 for 650M, 0.908 for 3B, 0.893 for BLOSUM62+position, and 0.694 for BLOSUM62, indicating that prospective ranking held near calibration performance.

**Table 2. Overall prospective 2023–2026 AUROC and AUPRC with 2,000-replicate bootstrap 95% CIs (n=2,706; 1,063 P/LP, 1,643 B/LB).**

| Model | AUROC (95% CI) | AUPRC (95% CI) | AUPRC / prevalence |
|---|---:|---:|---:|
| ESM-2 650M | 0.917 (0.905–0.928) | 0.886 (0.865–0.904) | 2.25× |
| ESM-2 3B | 0.909 (0.897–0.920) | 0.866 (0.844–0.886) | 2.20× |
| BLOSUM62+position | 0.858 (0.843–0.873) | 0.837 (0.817–0.856) | 2.13× |
| BLOSUM62 | 0.703 (0.683–0.723) | 0.565 (0.535–0.593) | 1.44× |

### 3.3 Gene-level scaling is not uniform

Table 3 and Figure 1B compare per-gene prospective AUROC for ESM-2 650M and 3B. The 3B model improved discrimination most on APC (0.709 → 0.851; Δ +0.142) and MLH1 (0.935 → 0.977; Δ +0.042), with smaller gains on TP53 (0.923 → 0.942; +0.019) and BRCA1 (0.948 → 0.960; +0.012). CHEK2 also showed a point gain (0.986 → 1.000; +0.014), but only 17 prospective variants (8 P/LP, 9 B/LB) were available and its confidence interval is wide.

The 650M model was higher on eight of 12 genes: PTEN (0.992 vs 0.951), MSH2 (0.938 vs 0.901), PALB2 (0.910 vs 0.886), ATM (0.885 vs 0.866), BRCA2 (0.891 vs 0.889), PMS2 (0.980 vs 0.972), plus MSH6 (0.988 vs 0.988; Δ 0.000). APC is the clearest example of a scale benefit but also has the widest uncertainty of the larger genes: 650M AUROC 0.709 (95% CI 0.526–0.877) vs 3B 0.851 (0.740–0.938) on 72 prospective variants. The paired per-gene intervals are not reported in the JSON; the table is descriptive and the gene-level CIs overlap for several comparisons.

**Table 3. Per-gene prospective 2023–2026 AUROC and AUPRC.**

| Gene | Test n (P/B) | 650M AUROC | 3B AUROC | Δ (3B − 650M) | 650M AUPRC | 3B AUPRC |
|---|---:|---:|---:|---:|---:|---:|
| APC | 72 (18/54) | 0.709 | 0.851 | +0.142 | 0.687 | 0.644 |
| ATM | 262 (85/177) | 0.885 | 0.866 | −0.019 | 0.866 | 0.806 |
| BRCA1 | 451 (155/296) | 0.948 | 0.960 | +0.012 | 0.933 | 0.939 |
| BRCA2 | 677 (102/575) | 0.891 | 0.889 | −0.002 | 0.788 | 0.755 |
| CHEK2 | 17 (8/9) | 0.986 | 1.000 | +0.014 | 0.986 | 1.000 |
| MLH1 | 86 (80/6) | 0.935 | 0.977 | +0.042 | 0.995 | 0.998 |
| MSH2 | 290 (88/202) | 0.938 | 0.901 | −0.037 | 0.858 | 0.803 |
| MSH6 | 94 (44/50) | 0.988 | 0.988 | 0.000 | 0.990 | 0.984 |
| PALB2 | 86 (11/75) | 0.910 | 0.886 | −0.024 | 0.851 | 0.743 |
| PMS2 | 92 (31/61) | 0.980 | 0.972 | −0.008 | 0.981 | 0.973 |
| PTEN | 230 (220/10) | 0.992 | 0.951 | −0.041 | 1.000 | 0.998 |
| TP53 | 349 (221/128) | 0.923 | 0.942 | +0.019 | 0.959 | 0.969 |

### 3.4 Conformal selective abstention on the prospective test

Table 4 and Figure 2A report safe per-gene selective performance. Under the strict class-conditional 95% rule, ESM-2 650M made 518 pathogenic calls with achieved precision 91.5%, covered 37.8% of the prospective test set (1,023 total calls including benign), and had a 2.7% false-pathogenic rate among benign variants and a 1.7% false-benign rate among pathogenic variants. At 99% the rule became very conservative: 83 pathogenic calls, 95.2% precision, 3.2% coverage, 0.2% false-pathogenic rate, and 0.0% false-benign rate. The 3B model showed the same shape: 552 pathogenic calls at 95% with 90.9% precision and 37.7% coverage; 69 calls at 99% with 92.8% precision and 2.5% coverage.

Conformal risk control at 95% was more permissive and achieved higher coverage: ESM-2 650M made 563 pathogenic calls with 94.0% precision, 67.5% coverage, and a 2.1% false-pathogenic rate (7.4% false-benign). At 99%, CRC made 179 calls at 91.6% precision, 16.9% coverage, and a 0.9% false-pathogenic rate. For 3B, CRC at 95% made 591 calls at 92.7% precision and 65.7% coverage, while at 99% it made 128 calls at 95.3% precision and 14.6% coverage.

Precision-empirical at 95% produced 193 pathogenic calls at 93.8% precision and 40.7% coverage for 650M, with a low 0.7% false-pathogenic rate and 6.2% false-benign rate. At 99%, the 650M precision-empirical rule made no calls; the pooled calibration coverage was 13.9% but no per-gene threshold satisfied the target under the safe policy. The 3B precision-empirical rule was unusually precise: 55 calls at 100% precision (95%) and 38 calls at 100% precision (99%), with coverage 33.9% and 9.0%, respectively. Precision-CP-certified rules made zero calls in almost every safe-policy slice, reflecting the small calibration set after per-gene splitting; the 99% certified rule made 0 calls for both models.

**Table 4. Safe per-gene selective abstention on the 2023–2026 prospective test (n=2,706) and current VUS (n=35,787).**

| Model | Method | Precision P [calls] | Coverage | False-P among benign | False-B among pathogenic | VUS resolved | VUS kept |
|---|---|---:|---:|---:|---:|---:|---:|
| 650M | Class-cond conformal 95% | 91.5% [518] | 37.8% | 2.7% | 1.7% | 15.7% | 84.3% |
| 650M | Class-cond conformal 99% | 95.2% [83] | 3.2% | 0.2% | 0.0% | 0.9% | 99.1% |
| 650M | CRC 95% | 94.0% [563] | 67.5% | 2.1% | 7.4% | 39.5% | 60.5% |
| 650M | CRC 99% | 91.6% [179] | 16.9% | 0.9% | 0.8% | 5.0% | 95.0% |
| 650M | Precision-empirical 95% | 93.8% [193] | 40.7% | 0.7% | 6.2% | 15.4% | 84.6% |
| 650M | Precision-empirical 99% | — [0] | 13.9% | 0.0% | 1.0% | 5.9% | 94.1% |
| 650M | Precision-CP-certified 95% | — [0] | 17.5% | 0.0% | 1.2% | 7.7% | 92.3% |
| 650M | Precision-CP-certified 99% | — [0] | 0.0% | 0.0% | 0.0% | 0.0% | 100.0% |
| 3B | Class-cond conformal 95% | 90.9% [552] | 37.7% | 3.0% | 1.3% | 16.2% | 83.8% |
| 3B | Class-cond conformal 99% | 92.8% [69] | 2.5% | 0.3% | 0.0% | 0.6% | 99.4% |
| 3B | CRC 95% | 92.7% [591] | 65.7% | 2.6% | 7.4% | 34.6% | 65.4% |
| 3B | CRC 99% | 95.3% [128] | 14.6% | 0.4% | 0.6% | 5.0% | 95.0% |
| 3B | Precision-empirical 95% | 100.0% [55] | 33.9% | 0.0% | 3.7% | 14.6% | 85.4% |
| 3B | Precision-empirical 99% | 100.0% [38] | 9.0% | 0.0% | 0.6% | 3.8% | 96.2% |
| 3B | Precision-CP-certified 95% | — [0] | 7.6% | 0.0% | 0.6% | 3.3% | 96.7% |
| 3B | Precision-CP-certified 99% | — [0] | 0.0% | 0.0% | 0.0% | 0.0% | 100.0% |

### 3.5 Resolution of 35,787 current VUS

Table 5 and Figure 2B show per-gene VUS resolution under the primary class-conditional 95% safe per-gene policy. For ESM-2 650M, 5,604 of 35,787 VUS (15.7%) were resolved: 1,717 Pathogenic and 3,887 Benign; 30,183 (84.3%) remained VUS. For ESM-2 3B, 5,784 VUS (16.2%) were resolved. Resolution was concentrated in genes with adequate calibration labels: BRCA1 resolved 59.9% of 1,914 VUS (650M), BRCA2 39.8% of 3,530, MLH1 40.8% of 1,765, MSH2 37.4% of 1,693, MSH6 30.2% of 3,970, and TP53 18.2% of 571. ATM resolved 5.4% of 7,334 VUS under 650M.

Five genes abstained 100% because they did not meet the minimum calibration requirement in both classes: APC (7,520 VUS), CHEK2 (1,759), PALB2 (2,516), PMS2 (2,461), and PTEN (754). This is a deliberate safety property, not a missing-data coincidence: their ≤2022 calibration counts were too sparse (APC 1 P/LP and 14 B/LB; CHEK2 0/3; PALB2 0/7; PMS2 4/19; PTEN 51 P/LP and 0 B/LB). With ESM-2 3B the same five genes abstained 100%; ATM resolved 1.0% (76 pathogenic calls), while the other eligible genes resolved 57.4% (BRCA1), 42.2% (BRCA2), 47.7% (MLH1), 33.9% (MSH2), 39.4% (MSH6), and 25.0% (TP53).

Because the safe policy is conservative, the alternative CRC 95% rule resolved more current VUS: 14,140 of 35,787 (39.5%) under ESM-2 650M, at the cost of a 2.1% false-pathogenic rate and 7.4% false-benign rate on the prospective test. The pooled global-threshold diagnostic is reported in the JSON but is not recommended for clinical per-gene interpretation because different genes have different score scales; it can assign implausibly high or low resolution fractions to individual genes.

**Table 5. Current VUS resolution under the safe per-gene class-conditional 95% policy.**

| Gene | Current VUS | 650M resolved P | 650M resolved B | 650M kept as VUS | 650M resolved % | 3B resolved % |
|---|---:|---:|---:|---:|---:|---:|
| APC | 7,520 | 0 | 0 | 7,520 | 0.0% | 0.0% |
| ATM | 7,334 | 394 | 0 | 6,940 | 5.4% | 1.0% |
| BRCA1 | 1,914 | 159 | 987 | 768 | 59.9% | 57.4% |
| BRCA2 | 3,530 | 237 | 1,168 | 2,125 | 39.8% | 42.2% |
| CHEK2 | 1,759 | 0 | 0 | 1,759 | 0.0% | 0.0% |
| MLH1 | 1,765 | 26 | 695 | 1,044 | 40.8% | 47.7% |
| MSH2 | 1,693 | 144 | 490 | 1,059 | 37.4% | 33.9% |
| MSH6 | 3,970 | 653 | 547 | 2,770 | 30.2% | 39.4% |
| PALB2 | 2,516 | 0 | 0 | 2,516 | 0.0% | 0.0% |
| PMS2 | 2,461 | 0 | 0 | 2,461 | 0.0% | 0.0% |
| PTEN | 754 | 0 | 0 | 754 | 0.0% | 0.0% |
| TP53 | 571 | 104 | 0 | 467 | 18.2% | 25.0% |
| **Total** | **35,787** | **1,717** | **3,887** | **30,183** | **15.7%** | **16.2%** |

### 3.6 Temporal drift and nominal coverage

Both true-class score distributions shifted between the ≤2022 calibration and 2023–2026 prospective test sets (Table 6, Figure 3A). For ESM-2 650M, benign scores fell from mean 2.12 to 1.53 (KS D=0.084, p=0.0045) and pathogenic scores from mean 9.55 to 8.53 (KS D=0.160, p=8.6×10⁻⁷). For 3B, benign scores fell from 3.12 to 2.49 (KS D=0.087, p=0.0030) and pathogenic scores from 10.72 to 9.79 (KS D=0.150, p=5.7×10⁻⁶). The pathogenic distribution shift is larger than the benign shift for both models, consistent with ClinVar reclassification and case mix changing over time.

Figure 3B and Table 7 show the consequence for nominal class-conditional coverage with pooled global thresholds. At 95% nominal, ESM-2 650M achieved prospective coverage 93.41% for pathogenic and 97.87% for benign (calibration 95.31% and 95.32%). At 99% nominal, pathogenic coverage fell to 98.68% (calibration 99.48%) while benign coverage was 99.70% (calibration 99.31%). ESM-2 3B held nominal coverage more closely: 99.53% pathogenic and 99.57% benign at the 99% level. The safe per-gene policy is stricter still: at 99% nominal it made decisive calls on only 3.2% of prospective test variants at 650M (2.5% at 3B) because the per-gene thresholds overlap and most cases fall in the abstention band. These observations support treating nominal conformal coverage as a calibration-set guarantee rather than a transportable prospective promise.

**Table 6. Temporal distribution shift diagnostics (≤2022 calibration vs 2023–2026 prospective test).**

| Model | True class | n cal / test | KS D | p-value | Mean cal → test |
|---|---|---:|---:|---:|---:|
| ESM-2 650M | Benign / likely benign | 577 / 1,643 | 0.084 | 4.5×10⁻³ | 2.12 → 1.53 |
| ESM-2 650M | Pathogenic / likely pathogenic | 384 / 1,063 | 0.160 | 8.6×10⁻⁷ | 9.55 → 8.53 |
| ESM-2 3B | Benign / likely benign | 577 / 1,643 | 0.087 | 3.0×10⁻³ | 3.12 → 2.49 |
| ESM-2 3B | Pathogenic / likely pathogenic | 384 / 1,063 | 0.150 | 5.7×10⁻⁶ | 10.72 → 9.79 |

**Table 7. Nominal vs achieved class-conditional coverage with pooled global thresholds.**

| Model | Level | Pathogenic calibration | Pathogenic test | Benign calibration | Benign test |
|---|---|---:|---:|---:|---:|
| ESM-2 650M | 95% | 95.31% | 93.41% | 95.32% | 97.87% |
| ESM-2 650M | 99% | 99.48% | 98.68% | 99.31% | 99.70% |
| ESM-2 3B | 95% | 95.31% | 92.85% | 95.32% | 98.05% |
| ESM-2 3B | 99% | 99.48% | 99.53% | 99.31% | 99.57% |

### 3.7 Runtime and compute cost

Scoring all 39,458 variants with ESM-2 650M took 239.6 s (164.7 variants/s) and with ESM-2 3B took 672.4 s (58.7 variants/s) on one A100-80GB in BF16. Full evaluation, bootstrap, conformal calibration, and JSON/Markdown generation took 43.4 s. The approximate cost of the full study was $0.95 on one A100-80GB, excluding any human review or external data costs. A synthetic CPU smoke test validates the entire pipeline without GPU access.

---

## 4. Discussion

### 4.1 Zero-shot ESM-2 is a strong ranking baseline, but not a classifier by itself

The central positive result is that zero-shot masked-marginal ESM-2 scores discriminate prospective ClinVar pathogenic from benign missense variants much better than raw BLOSUM62 and materially better than a fitted BLOSUM62+position baseline. The prospective AUROC of 0.917 (650M) and 0.909 (3B) is high for a method that never saw a single labeled hereditary-cancer variant during training. This is consistent with Brandes et al. (2023), who reported that ESM likelihood ratios capture disease-relevant constraint across genes. The fact that the advantage over BLOSUM62+position remains about +0.05 AUROC is important: the gain is not merely encoding substitution chemistry or position; the language model adds information beyond a well-tuned classical baseline.

At the same time, AUROC is a ranking metric and cannot be used directly to decide whether to reclassify a VUS. A clinician must choose a threshold and accept a false-call rate. The calibration and selective-abstention results are therefore the more relevant clinical evidence. Achieved prospective precision at safe class-conditional 95% was 91.5% for ESM-2 650M, with a 2.7% false-pathogenic rate among benign variants. That is promising for triage, but it is not a validated ACMG/AMP PP3/BP4 implementation: the benchmark uses a binary ClinVar label, mixes review-star levels, and does not model gene-specific inheritance, phenotype, zygosity, or the full ACMG evidence combination. The scores are research evidence that could inform future calibrated computational criteria, not a substitute for clinical classification.

### 4.2 Model scale helps on specific genes, not uniformly

A surprising result is that ESM-2 650M slightly outperforms 3B overall (AUROC 0.917 vs 0.909; AUPRC 0.886 vs 0.866). The bootstrap intervals overlap, so we do not claim a significant ranking advantage for the smaller model. What is clearer is heterogeneity: 3B improved APC by +0.142 and MLH1 by +0.042, while 650M remained higher on ATM, MSH2, PALB2, PTEN, BRCA2, and PMS2. APC is a 2,843-aa protein and a key colorectal cancer gene; its prospective test set is small (n=72), and the 650M APC AUROC has a wide interval (0.526–0.877). The APC point improvement under 3B could reflect better modeling of long-range context in a long protein, but with 18 positive test variants this is a hypothesis rather than an established scaling law. MLH1 (80 P/LP, 6 B/LB) has very imbalanced test labels, and its 650M AUPRC is already 0.995; the AUROC gain from 0.935 to 0.977 may be more meaningful for ranking.

The practical implication is that “use the biggest protein language model” is not uniformly the best choice for a fixed gene panel. For a production triage score, the model could be chosen by gene based on prospective performance, but that must be done on independent data to avoid selection on the test set. We therefore report both models transparently and recommend prospective validation before any gene-specific model selection.

### 4.3 Calibration choice trades resolution against residual error

The conformal methods expose a clear tradeoff. Class-conditional 95% kept false-pathogenic error low (2.7%) and made 518 pathogenic calls, resolving 15.7% of current VUS. CRC 95% was much more permissive: 67.5% coverage and 39.5% VUS resolution, with 94.0% precision and 2.1% false-pathogenic rate, but a 7.4% false-benign rate among pathogenic variants. Which rule is appropriate depends on the clinical asymmetry: a false pathogenic call can lead to unnecessary surveillance or surgery, while a false benign call can miss a pathogenic variant and delay prevention. In hereditary cancer, the consequences are serious in both directions, and the 99% rules reduce error but also collapse coverage to 2.5–3.2% under the safe per-gene policy. Precision-empirical at 99% on 3B yielded 38 calls at 100% calibration precision and 9.0% coverage, reflecting a conservative but potentially useful high-precision niche. The CP-certified rules were too conservative to make calls with only 961 calibration variants; they answered the safety question but not the utility question.

The per-gene safe policy is a key design choice. Pooled thresholds applied across genes can produce misleading resolution because score scales differ; the diagnostic pooled results are therefore not the headline. The five ineligible genes (APC, CHEK2, PALB2, PMS2, PTEN) abstained 100%, which is the honest answer when the calibration set cannot support a per-gene guarantee. For APC, the 7,520 unresolved VUS are the largest abstention block; collecting enough high-quality ≤2022 labeled APC missense variants would be the highest-yield investment for this panel.

### 4.4 Temporal drift makes nominal guarantees fragile

ClinVar is a living database. The 2023–2026 prospective slice differs from ≤2022 calibration not only in variants but in label composition and score distributions. Both true-class distributions shifted downward in pathogenicity score, with the pathogenic shift larger (KS 0.160 vs 0.084 for 650M). This violates the exchangeability assumption behind split conformal, and the coverage table shows the expected consequence: nominal 99% pathogenic coverage fell to 98.68% at 650M, while benign coverage rose above nominal. The 3B model happened to hold nominal coverage, but that is an empirical observation on this slice, not a guarantee. The safe per-gene 99% policy resolves very few prospective variants (3.2% coverage at 650M) because the thresholds are wide, which is a valid safety response but limits utility. For deployment, a fixed threshold chosen in 2022 would not be trustworthy in 2026 without monitoring and recalibration. Prospective monitoring should track class-conditional coverage, achieved precision, and false-pathogenic rate on newly labeled variants, with pre-specified triggers for recalibration.

### 4.5 What a VUS resolution means, and what it does not mean

The 35,787 current VUS are unlabeled, so the 5,604 resolved variants (15.7%) cannot be scored for correctness. The resolution count is a workload statement: how many current VUS a rule would move out of the uncertain bin. In this study, resolution was concentrated in genes with strong calibration data and was zero in sparse genes. The false-positive and false-negative rates on the prospective test give the best available estimate of error for resolved variants, but they come from labeled variants with different label composition than current VUS. In particular, ClinVar VUS may be harder than labeled variants—more often in poorly characterized domains or with conflicting evidence—so prospective precision on VUS could be lower than the 91.5% observed on labeled test variants. External validation and blinded review would be needed before using these calls in care.

### 4.6 Relation to prior work

Our results align with prior observations that ESM zero-shot scores are informative but not calibrated out of the box (Meier et al., 2021; Brandes et al., 2023), and with the broader selective-prediction literature that abstention is essential when errors are costly (Chow, 1970; Geifman & El-Yaniv, 2017). Conformal risk control provides a principled way to bound false calls (Angelopoulos et al., 2024), but its guarantees require exchangeability. Clinical variant databases violate that assumption through label updates, changing ascertainment, and variant discovery. Our study adds a prospective ClinVar temporal evaluation in hereditary cancer, shows the gap between nominal and achieved coverage, and quantifies how many real VUS can be safely resolved under alternative risk tolerances.

---

## 5. Limitations

1. **Single database, single temporal split.** All labels come from ClinVar; external cohorts, functional assays, and gene-specific curation guidelines were not used. The temporal split is strict but still a single snapshot; the 2023–2026 test labels continue to evolve.
2. **VUS cannot be validated for correctness.** The 35,787 current VUS are unlabeled. Resolved counts measure potential workload reduction, not correctness. Achieved error rates come from labeled prospective variants and may not transfer to VUS.
3. **Small per-gene calibration.** Several genes have fewer than 10 calibration variants in a class, making per-gene thresholds infeasible. Five genes abstain 100% under the safe policy. The pooled global-threshold results are diagnostic only and are not a clinical substitute.
4. **Label heterogeneity and review status.** ClinVar labels mix review-star levels (20,096 one-star, 18,211 two-star, 1,151 three-star) and evidence quality. The analysis treats definitive P/LP and B/LB labels as binary; it does not model conflicts, phenotype, inheritance, or ACMG evidence strength.
5. **Only single-nucleotide missense variants.** Indels, splice variants, copy-number changes, and synonymous variants were excluded. The results do not generalize to those classes.
6. **Window truncation for long proteins.** Proteins longer than 1,022 aa were scored in centered 1,022-aa windows. This is a reproducible policy but may miss long-range context; 28,963 variants used a windowed sequence. APC (2,843 aa) and BRCA2 (3,418 aa) are particularly affected.
7. **Zero-shot only.** We did not fine-tune ESM-2 or train a supervised head on hereditary cancer labels. The fitted BLOSUM62+position baseline is a fair classical comparator, but a supervised protein-language-model probe could perform better and was not evaluated.
8. **Calibration-set size limits conservative methods.** The CP-certified precision rules made essentially no calls because 961 calibration variants split across 12 genes are too few for high-confidence per-gene precision certification at 99%.
9. **Bootstrap CIs condition on one split.** The 2,000-replicate bootstrap intervals reflect sampling variability within the prospective test set, not label drift across future years. Paired comparison intervals were not computed for every gene pair.
10. **Compute cost provenance.** The ~$0.95 estimate is approximate run accounting on one A100-80GB; it is not stored inside the evaluation JSON and excludes human review, data download, and engineering time.

---

## 6. Conclusion

In a strict temporal evaluation on 39,458 ClinVar missense variants across 12 hereditary cancer genes, zero-shot ESM-2 650M and 3B achieved prospective AUROC 0.917 and 0.909 and substantially outperformed BLOSUM62 and a fitted BLOSUM62+position baseline. The smaller 650M model was slightly better overall, while 3B improved APC, MLH1, TP53, and BRCA1, showing that protein-language-model scale is gene-specific rather than uniformly beneficial. Conformal selective abstention can resolve a meaningful fraction of the 35,787 current VUS under explicit risk tolerance: 5,604 (15.7%) under safe class-conditional 95% at 650M with 91.5% achieved pathogenic precision and a 2.7% false-pathogenic rate among benign variants, or 14,140 (39.5%) under permissive CRC 95% with correspondingly higher residual error. Five sparse genes abstain 100%, which is the appropriate safety response when calibration cannot support a per-gene guarantee. ClinVar temporal drift violates exchangeability and shifts nominal coverage; nominal conformal guarantees must be audited prospectively, and achieved prospective metrics should govern clinical interpretation.

The practical path forward is not a single fixed threshold but a monitored, recalibrated selective system: a gene-aware score, explicit abstention, prospective tracking of precision and false-call rates, and sufficient labeled data in currently underpowered genes (notably APC, PALB2, and PTEN). Until then, zero-shot ESM-2 scores are a useful research triage signal, not a standalone clinical classifier.

---

## 7. Data, code and artifact availability

All numbers in this manuscript are read from the verified result files:

- `results/vus_eval_results.json` — complete evaluation: overall and per-gene prospective metrics, 2,000-replicate bootstrap CIs, temporal-shift diagnostics, conformal and precision-controlled thresholds, calibration confusion counts, safe per-gene and pooled results, and current VUS resolution.
- `results/vus_eval_summary.md` — human-readable summary tables generated from the JSON.
- `results/clinvar_audit.json` — cohort audit: 9,372,437 rows scanned, filter funnel, per-gene counts, review-star distribution, reference amino-acid verification, UniProt sequence SHA-256 and length checks.
- `results/esm2_650m_scores.parquet`, `results/esm2_3b_scores.parquet` — per-variant log-probabilities, raw LLRs, and window coordinates.
- `results/esm2_650m_scores.meta.json`, `results/esm2_3b_scores.meta.json` — scoring metadata and identity checks.
- `data/processed/cancer_variants.parquet`, `data/processed/sequences.json` — processed cohort and canonical UniProt sequences.
- `figures/fig1_per_gene_auroc_scaling.png`, `figures/fig2_conformal_vus_resolution.png`, `figures/fig3_temporal_drift_and_abstention.png` — 300 DPI figures.
- `figures/p5_cancer_vus_dashboard.html` — standalone, zero-CDN interactive dashboard.
- `figures/carousel/slide_01.png`–`slide_06.png` — 1080 × 1350 carousel.
- `manuscript/project_05_cancer_vus.md` — this manuscript.

The ClinVar source is public (`https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz`). No patient-level data are present. ESM-2 model weights were accessed from their public Hugging Face repositories under their original licenses.

---

## References

1. Brandes, N., Goldman, G., Wang, C. H., Rogers, R., Leung, H. Y., Zheludev, I., Krogager, T. P., Banerjee, S., Siggia, E. D., Goldman, N., Wagner, J., Kowalski, M. H., & Babadi, M. (2023). Genome-wide prediction of disease variant effects with a deep protein language model. *Nature Genetics*, 55(9), 1512–1522. https://doi.org/10.1038/s41588-023-01465-0
2. Richards, S., Aziz, N., Bale, S., Bick, D., Das, S., Gastier-Foster, J., Grody, W. W., Hegde, M., Lyon, E., Spector, E., Voelkerding, K., & Rehm, H. L. (2015). Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology. *Genetics in Medicine*, 17(5), 405–424. https://doi.org/10.1038/gim.2015.30
3. Tavtigian, S. V., Greenblatt, M. S., Harrison, S. M., Nussbaum, R. L., Prabhu, S. A., Boucher, K. M., & Biesecker, L. G. (2018). Modeling the ACMG/AMP variant classification guidelines as a Bayesian classification framework. *Genetics in Medicine*, 20(9), 1054–1060. https://doi.org/10.1038/gim.2017.210
4. Landrum, M. J., Lee, J. M., Benson, M., Brown, G. R., Chao, C., Chitipiralla, S., Gu, B., Hart, J., Hoffman, D., Jang, W., Karapetyan, K., Katz, K., Liu, C., Maddipatla, Z., Malheiro, A., McDaniel, K., Ovetsky, M., Riley, G., Zhou, G., … Kattman, B. L. (2018). ClinVar: improving access to variant interpretations and supporting evidence. *Nucleic Acids Research*, 46(D1), D1062–D1067. https://doi.org/10.1093/nar/gkx1153
5. Lin, Z., Akin, H., Rao, R., Hie, B., Zhu, Z., Lu, W., Smetanin, N., Verkuil, R., Kabeli, O., Shmueli, Y., dos Santos Costa, A., Fazel-Zarandi, M., Sercu, T., Candido, S., & Rives, A. (2023). Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science*, 379(6637), 1123–1130. https://doi.org/10.1126/science.ade2574
6. Rives, A., Meier, J., Sercu, T., Goyal, S., Lin, Z., Liu, J., Guo, D., Ott, M., Zitnick, C. L., Ma, J., & Fergus, R. (2021). Biological structure and function emerge from scaling unsupervised learning to 250 million protein sequences. *Proceedings of the National Academy of Sciences*, 118(15), e2016239118. https://doi.org/10.1073/pnas.2016239118
7. Meier, J., Rao, R., Verkuil, R., Liu, J., Sercu, T., & Rives, A. (2021). Language models enable zero-shot prediction of the effects of mutations on protein function. *Advances in Neural Information Processing Systems*, 34, 29287–29303.
8. Henikoff, S., & Henikoff, J. G. (1992). Amino acid substitution matrices from protein blocks. *Proceedings of the National Academy of Sciences*, 89(22), 10915–10919. https://doi.org/10.1073/pnas.89.22.10915
9. Vovk, V., Gammerman, A., & Shafer, G. (2005). *Algorithmic Learning in a Random World*. Springer. https://doi.org/10.1007/b106715
10. Angelopoulos, A. N., & Bates, S. (2021). A gentle introduction to conformal prediction and distribution-free uncertainty quantification. *arXiv:2107.07511*. https://arxiv.org/abs/2107.07511
11. Angelopoulos, A. N., Bates, S., Fisch, A., Lei, L., & Schuster, T. (2024). Conformal risk control. *International Conference on Learning Representations (ICLR 2024)*. https://arxiv.org/abs/2208.02814
12. Chow, C. K. (1970). On optimum recognition error and reject tradeoff. *IEEE Transactions on Information Theory*, 16(1), 41–46. https://doi.org/10.1109/TIT.1970.1054406
13. Geifman, Y., & El-Yaniv, R. (2017). Selective classification for deep neural networks. *Advances in Neural Information Processing Systems*, 30, 4878–4887.
14. Guo, C., Pleiss, G., Sun, Y., & Weinberger, K. Q. (2017). On calibration of modern neural networks. *Proceedings of the 34th International Conference on Machine Learning*, 1321–1330.
15. ClinGen. (2024). Clinical Genome Resource variant curation expert panel specifications for hereditary cancer genes. https://clinicalgenome.org/
