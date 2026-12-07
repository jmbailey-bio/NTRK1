# NTRK1 (TRKA) Translational Pharmacology

[![Verified Reproducible](https://github.com/jmbailey-bio/NTRK1/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/NTRK1/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Translational Pharmacology of Oncogenic *NTRK1*: Functional Blindspots, Transcriptomics, Stratified Pharmacovigilance, and Structure-Guided Degrader Design**

- **Author:** Jacob M. Bailey (`Independent Researcher`, ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))
- **Preprint:** [NTRK1_Translational_Pharmacology_Preprint.pdf](NTRK1_Translational_Pharmacology_Preprint.pdf) | [NTRK1_Translational_Pharmacology_Preprint.md](NTRK1_Translational_Pharmacology_Preprint.md)
- **Target:** *NTRK1* / TRKA (`ENSG00000198400`, UniProt `P04629`, RefSeq `NM_002529.4`)

## Key Findings

1. **Broad DepMap `24Q4` Dual False-Negative / False-Positive Paradox (`depmap_ntrk1_analysis.py`):**
   - Canonical `TPM3(ex8)–NTRK1(ex10)` colorectal cancer line `KM12` (`ACH-000969`) scores near-null for *NTRK1* (`Chronos = -0.1443`) because **9/9 (`100%`)** `Avana` (`4/4`) and `KY` (`5/5`) *NTRK1* sgRNAs cut upstream of `chr1:156,874,571:+` inside deleted ectodomain exons 3, 6, 7, and 8. Conversely, **9/9 (`100%`)** `Avana`/`KY` *TPM3* guides map within retained 5' coiled-coil exons (`Fisher p = 4.11 × 10⁻⁵`), exposing `#1/61` Bowel CRC addiction (`TPM3 = -0.9052`, `Z = -4.47`; `GRB2 = -2.63`, `#1/61`; `SHC1 = -0.75`, `#5/61`).
   - The sole DepMap `< -0.5` *NTRK1* hit (`NCI-H1573`, `-0.5312`) is an unexpressed (`TPM = 0.03`), `1q23`-gained (`CN = 4.0`), `KRAS G12A`/`STK11`/`KEAP1`-mutant lung line resistant across all four selective TRK inhibitors in Broad PRISM `24Q2` (`Z = -0.23` to `+1.13`).
2. **Six-Cohort Human NCBI GEO Bulk RNA-Seq & `CellGemma` Empirical Calibration (`geo_ntrk1_rnaseq_audit.py`):**
   - Full-library CPM/FPKM profiling across `GSE295544` (`IMR32` TRKA agonist: `1,113` FDR DEGs; `SPRY4 +4.42`, `ETV4 +4.14`, `DUSP6 +2.52`), `GSE141636` (entrectinib resistance: `9,759` FDR DEGs; `NTRK1 +1.52`, `NGFR +1.33`, `MYC +1.13`, `EGFR +0.81`, `MET +0.67`), `GSE186207` (`10,648` FDR DEGs), `GSE132439`, `GSE221028`, and `GSE311046`.
   - Verbatim calibration of five `CellGemma` runs documents `3` malformed tokens in `entrectinib`, `88–92%` top-50 ribosomal inflation (`repotrectinib`/`NTRK1 KO`), `35–95%` top-20 prompt-echoing, and FDR-significant clean concordance for `NTRK1 KO` (`62.3–72.1%`, `q ≤ 3.11 × 10⁻⁴`).
3. **27-Quarter FDA FAERS (`2020Q1–2026Q3`, `N = 9,779,939`) & Verbatim 2026 DailyMed SPL Audit (`faers_ntrk1_analysis.py`):**
   - Exact `60,429` FDA-deleted cases purged from `9,840,368` → canonical `N = 9,779,939` unique cases across `Global_FAERS`, `Solid_Tumor_Oncology` (`872,536`), `Non_NSCLC_Solid_TRK` (`819,189`), `NSCLC_Only` (`53,347`), `Pediatric_Oncology` (`10,449`), and `Monotherapy_Only` (`4,598,676`).
   - Larotrectinib exhibits a pronounced `Strict_Withdrawal_Syndrome` signal (`ROR = 25.18 [13.40–47.30]`, `q = 1.43 × 10⁻¹⁰`; unlabeled as a §5 Warning in `VITRAKVI` v21) and hepatotoxicity (`2.79×` vs. entrectinib), while sparing CHF (`0.085×` in Non-NSCLC) and dysgeusia (`0.113×`).
   - Within-drug pediatric (`< 18 yr`) vs. adult (`≥ 18 yr`) entrectinib stratification reveals `8.00×` skeletal fractures (`q = 0.0067`) and `5.78×` weight gain (`q = 0.0090`); repotrectinib drives `31.1%` dizziness/ataxia (`2.36–4.09×` in Weber-controlled `2024–2026Q3`) while sparing CHF (`0.19×`). All 8 statin/levothyroxine negative controls remain null (`q ≥ 0.436`).
4. **17-Crystal Human TRKA/TRKB/TRKC Atomic Resistance & `gemmi` Symmetry-Mate SASA Atlas (`pdb_ntrk1_structure_sasa.py`):**
   - Direct `7VKN` `Arg595` clash/clearance quantifies entrectinib (`0.96 Å` severe clash) vs. repotrectinib (`3.29–3.46 Å`), Type II `A4U` (`8J5X`, `3.20 Å`), `PF-06273340` (`5JFX`, `3.21 Å`), and allosteric JM `5KMI` (`14.09 Å`), alongside universal `3.19–3.55 Å` xDFG `G667C` proximity and up to `-97.99 Å²` ligand / `-62.78 Å²` surface-lysine crystal-packing burial.
5. **Offline RDKit Validation, Wager CNS-MPO BBB Paradox & TRKA PROTAC Design Hypotheses (`validate_ntrk1_protacs_rdkit.py`):**
   - `11/11` automated RDKit unit and negative-control tests pass across 8 clinical/crystallographic TKIs, `CG416`/`CG428`, and 6 stereochemically explicit C4-(*S*)-lenalidomide and `(S,2S,4R,S)`-VH032 TRKA PROTAC hypotheses (`MW 725–1,035 Da`, `TPSA 167–250 Å²`, `CNS-MPO 1.00–2.15`), leveraging bRo5 peripheral restriction to spare CNS TRKB/C toxicity in extracranial *NTRK1* solid tumors.

## Reproducibility

```bash
python3 depmap_ntrk1_analysis.py
python3 geo_ntrk1_rnaseq_audit.py
python3 faers_ntrk1_analysis.py
python3 pdb_ntrk1_structure_sasa.py
python3 validate_ntrk1_protacs_rdkit.py
python3 make_ntrk1_figures.py
python3 build_pdf.py
```
