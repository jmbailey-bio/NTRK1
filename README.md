# NTRK1 (TRKA) Translational Pharmacology

Not yet passed internal AI review.

[![Source and artifact checks](https://github.com/jmbailey-bio/NTRK1/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/NTRK1/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24935153.svg)](https://doi.org/10.5281/zenodo.24935153)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Translational Pharmacology of Oncogenic *NTRK1*: Functional Blindspots, Transcriptomics, Stratified Pharmacovigilance, and Structure-Guided Degrader Design**

- **Author:** Jacob M. Bailey (`Independent Researcher`, ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))
- **Preprint DOI:** [10.5281/zenodo.24935153](https://doi.org/10.5281/zenodo.24935153)
- **Preprint:** [NTRK1_Translational_Pharmacology_Preprint.pdf](NTRK1_Translational_Pharmacology_Preprint.pdf) | [NTRK1_Translational_Pharmacology_Preprint.md](NTRK1_Translational_Pharmacology_Preprint.md)
- **Target:** *NTRK1* / TRKA (`ENSG00000198400`, UniProt `P04629`, RefSeq `NM_002529.4`)

## Key Findings

1. **Broad DepMap `24Q4` Dual False-Negative / Unexpressed-Hit Paradox (`depmap_ntrk1_analysis.py`):**
   - Canonical `TPM3(ex7 NM_001043351.2 / ex8 NM_152263.4)–NTRK1(ex10 NM_002529.4)` colorectal line `KM12` (`ACH-000969`) scores near-null for *NTRK1* (`Chronos = -0.1443`) because **9/9 (`100%`)** `Avana` (`4/4`) and `KY` (`5/5`) *NTRK1* sgRNAs map upstream of `chr1:156,874,571:+` inside deleted ectodomain exons 3, 6, 7, and 8. Conversely, **9/9 (`100%`, 8 distinct sites)** `Avana`/`KY` *TPM3* guides map on the retained 5' coiled-coil side (`Fisher p = 4.11 × 10⁻⁵`), exposing `#1/61` Bowel CRC addiction (`TPM3 = -0.9052`, `Z = -4.47`; `GRB2 = -2.63`, `#1/61`; `SHC1 = -0.75`, `#5/61`).
   - The sole DepMap `< -0.5` *NTRK1* hit (`NCI-H1573`, `-0.5312`) is an unexpressed (`TPM = 0.03`), `1q23`-gained (`CN = 4.0`), `KRAS G12A`/`STK11`/`KEAP1`-mutant lung line showing no relative sensitivity across selective TRK inhibitors in Broad PRISM `24Q2` (`Z = -0.23` to `+1.13`).
2. **Six-Cohort Human NCBI GEO Bulk RNA-Seq & `CellGemma` Empirical Calibration (`geo_ntrk1_rnaseq_audit.py`):**
   - Full-library CPM/FPKM profiling across `GSE295544` (`IMR32` TRKA agonist: `1,113` FDR DEGs; `SPRY4 +4.42`, `ETV4 +4.14`, `DUSP6 +2.52`), `GSE141636` (*NTRK2*/TRKB-overexpressing `SH-SY5Y` clone `BR6` entrectinib resistance: 5/5 lines concordant for `NTRK1 +1.52`, `NGFR +1.33`, `MYC +1.13`, `EGFR +0.81`, `NTRK2 -0.58`), `GSE186207` (`SQSTM1–NTRK2`: `10,648` FDR DEGs), `GSE132439`, `GSE221028`, and `GSE311046` (full-library CPM across all 26,215 features: `13,714` tested genes).
   - Verbatim calibration of five `CellGemma` runs (51 source genes/prompt) documents `3` malformed tokens in `entrectinib`, `88–92%` top-50 ribosomal/housekeeping up-inflation (`repotrectinib`/`NTRK1 KO`), `35–95%` top-20 prompt-echoing, and FDR-significant clean concordance (`m = 101` testable overlaps) for `NTRK1 KO` (`62.3–72.1%`, `q ≤ 2.99 × 10⁻⁴`) and `repotrectinib` (`65.6%`, `q = 0.0301`).
3. **27-Quarter FDA FAERS (`2020Q1–2026Q3`, `N = 9,779,939`) & Verbatim 2026 DailyMed SPL Audit (`faers_ntrk1_analysis.py`):**
   - Exact `60,429` FDA-deleted cases purged from `9,840,368` → canonical `N = 9,779,939` surviving cases across validated PS-linked `Solid_Tumor_Oncology` (`758,715`), `Non_NSCLC_Solid_TRK` (`655,760`), `NSCLC_Only` (`102,955`), `Pediatric_Oncology` (`9,460`), `Monotherapy_Only` (`4,598,676`), and `Solid_Tumor_Monotherapy` (`235,106`).
   - Purified explicit `Strict_Withdrawal_Syndrome` is sharply elevated on larotrectinib (`ROR = 59.44 [29.18–121.08]`, `q = 1.85 × 10⁻¹¹`; unlabeled in `VITRAKVI` v21), alongside higher `Non_NSCLC_Solid_TRK` hepatotoxicity (`OR = 3.55`) and unlabeled peripheral neuropathy (`OR = 3.16`), while showing 86.4% lower CHF (`OR = 0.136`, `q = 0.0036`) and 82.2% lower dysgeusia (`OR = 0.178`, `q = 8.59 × 10⁻⁴`) reporting odds than entrectinib (QTc/arrhythmia/syncope null in Non-NSCLC, `p = 0.074`).
   - Within-drug pediatric vs. adult entrectinib stratification reveals `19.06×` weight gain in `Known_Age_Non_NSCLC_Solid` (`q = 0.0014`) and `8.00–8.10×` fractures (paralleling `ROZLYTREK` v20 §5.4 trial rates: `25%` pediatric vs. `5%` adult). Repotrectinib drives `32.4%` dizziness/ataxia (`2.46–3.93×` in contemporaneous `2024–2026Q3`), while taletrectinib shows `30.2%` hepatotoxicity (`ROR = 8.19`). All 8 statin/levothyroxine negative controls remain FDR-null (`q ≥ 0.436`).
4. **17-Crystal Human TRKA/TRKB/TRKC Atomic Resistance & `gemmi` Symmetry-Mate SASA Atlas (`pdb_ntrk1_structure_sasa.py`):**
   - Direct `7VKN` `Arg595` clash/clearance quantifies entrectinib (`0.96 Å`) vs. repotrectinib (`3.29–3.46 Å`), Type II `A4U` (`8J5X`, `3.20 Å` / native `2.99 Å`; retains `1.42 nM` `G667C` potency via DFG-out induced fit, `PMID: 37676745`), `PF-06273340` (`5JFX`, `3.21 Å`), and allosteric JM `5KMI` (`14.09 Å`). Positive-occupancy, dynamic-unit-cell lattice ablation quantifies up to `-97.99 Å²` ligand and `-71.81 Å²` (`8J5W K523`) / `-65.87 Å²` (`5KMI K523`) / `-29.78 Å²` (`8J5X K703`) surface-lysine crystal-packing burial across `111` observed-NZ lysines (`61` in the `10–25 Å` window).
5. **Offline RDKit Validation, Wager CNS-MPO BBB Paradox & TRKA PROTAC Blueprints (`validate_ntrk1_protacs_rdkit.py`):**
   - `12/12` automated RDKit unit and negative-control tests pass across 8 clinical/crystallographic TKIs, `CG416`/`CG428`, authentic `(S,2S,4R)`-VH032 (`PubChem CID 77232228`), and 6 untested stereochemically explicit `C4-(S)`-lenalidomide and `(S,2S,4R)`-VH032 TRKA PROTAC blueprints (`MW 725–1,021 Da`, `TPSA 167–250 Å²`, `CNS-MPO 1.00–2.16`).

## Reproducibility

Place primary Broad DepMap `24Q4` matrices (`Model.csv`, `CRISPRGeneEffect.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `OmicsAbsoluteCNGene.csv`, `OmicsFusionFiltered.csv`, `CRISPRScreenMap.csv` from Figshare `27993248`) in `.cache/depmap/` (all other DepMap guide maps, PRISM `24Q2`, GEO count tables, FDA FAERS `2020Q1–2026Q3` QDEs, DailyMed SPL XMLs, and RCSB mmCIF files auto-cache on demand, and every script replays 100% offline once cached):

```bash
python3 depmap_ntrk1_analysis.py
python3 geo_ntrk1_rnaseq_audit.py
python3 faers_ntrk1_analysis.py
python3 pdb_ntrk1_structure_sasa.py
python3 validate_ntrk1_protacs_rdkit.py
python3 make_ntrk1_figures.py
python3 build_pdf.py
```
