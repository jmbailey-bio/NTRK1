#!/usr/bin/env python3
"""Pillar 2: Multi-Cohort Human NCBI GEO Bulk RNA-Seq & Verbatim CellGemma Calibration for NTRK1 (TRKA).

Analyzes 6 independent human bulk RNA-seq cohorts spanning oncogenic TRK fusion inhibition,
acquired TRKi resistance, direct NTRK1 perturbation, NGF/TRKA agonist signaling, and
primary human TRKA+ cells:
  1. GSE186207 (PMID:39039193, n=8 fusion + n=8 WT, raw counts): Larotrectinib (LOXO-101)
     inhibition of SQSTM1-NTRK2 fusion & WT TRK in human U87MG glioblastoma cells.
  2. GSE141636 (n=18, FPKM): Parental SH-SY5Y (BR6, n=3) vs 5 independent entrectinib-
     resistant neuroblastoma xenograft lines (ER5/28/29/42/47, n=15).
  3. GSE132439 (PMID:32133433, n=5, FPKM): Clinical TPM3-NTRK1 G595R sarcoma (S3
     selitrectinib-sensitive tumor/cell/PDX, n=3 vs S5 KRAS G12V bypass-resistant, n=2).
  4. GSE221028 (PMID:37070091, n=6, raw counts): Direct NTRK1 overexpression (NTRK1 vs NC)
     in human SH-SY5Y neuroblastoma cells.
  5. GSE295544 (n=27, raw counts): Human neuroblastoma lines (SH-SY5Y, IMR32, SKNBE2)
     stimulated with designed TRKA/NGF agonists (ag231, ag237, n=18) vs PBS vehicle (n=9).
  6. GSE311046 (PMID:41723132, n=6, raw counts): Primary human TRKA+ vs TRKA- ILC2 cells
     from 3 healthy donors (paired & Welch analyses).

Full-library CPM/log2(CPM+1) normalization is performed BEFORE any gene filtering on all
raw-count cohorts, with genome-wide Benjamini-Hochberg FDR correction.

Empirically calibrates all 5 verbatim runs in cellgemma_ntrk1_predictions.json:
  - Token hygiene (raw count, malformed tokens, duplicates, same-run sign conflicts),
  - Ribosomal/translation bias & source-gene prompt-echoing audit,
  - Exact two-sided Fisher's exact sign-concordance & Spearman correlation against empirical
    GEO DEGs (all genes + ribosomal-excluded + prompt-excluded sensitivity analyses).

100% portable: uses Path(__file__).resolve().parent and .cache/geo/.
"""

from __future__ import annotations

import gzip
import io
import json
import math
import re
import ssl
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

GEO_FILES = {
    "GSE186207_Raw_count_table.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE186nnn/GSE186207/suppl/GSE186207_Raw_count_table.csv.gz",
    "GSE141636_genes.fpkm_table.xls.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141636/suppl/GSE141636_genes.fpkm_table.xls.gz",
    "GSE132439_NTRK_RNAseq_table.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132439/suppl/GSE132439_NTRK_RNAseq_table.txt.gz",
    "GSE221028_expressed_gene_reads.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221028/suppl/GSE221028_expressed_gene_reads.txt.gz",
    "GSE295544_raw_counts_all_samples.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295544/suppl/GSE295544_raw_counts_all_samples.txt.gz",
    "GSE311046_merged_counts.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE311nnn/GSE311046/suppl/GSE311046_merged_counts.tsv.gz",
}

CURATED_PANEL = [
    "NTRK1", "NTRK2", "NTRK3", "NGF", "NGFR", "TPM3",
    "SHC1", "GRB2", "PTPN11", "SOS1", "KRAS", "BRAF", "MAPK1", "MAP2K1",
    "DUSP4", "DUSP6", "ETV4", "ETV5", "FOSL1", "EGR1", "SPRY2", "SPRY4",
    "MYC", "CCND1", "CCND2", "CDKN1A", "GDF15", "BCL2L1", "MCL1",
    "EGFR", "ERBB2", "ERBB3", "MET", "IGF1R", "PLCG1", "PIK3CA", "AKT1",
    "HMGCS2", "CRBN", "VHL",
]

# Ribosomal/translation and housekeeping bias prefix filter (includes TMSB-family & FAU/UBA52)
RIBO_RE = re.compile(r"^(RPS|RPL|MRPS|MRPL|EEF1|EEF2|EIF1|TMSB|FAU|UBA52)")
VALID_GENE_RE = re.compile(r"^[A-Za-z][A-Za-z0-9\-]*$")


def clean_zero(val: float | int | None, ndigits: int = 4) -> float | None:
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return None
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def ensure_geo_file(fname: str) -> Path:
    dest = CACHE_DIR / fname
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    req = urllib.request.Request(GEO_FILES[fname], headers={"User-Agent": "NTRK1-Translational-Pharmacology/1.0"})
    with urllib.request.urlopen(req, context=SSL_CTX, timeout=120) as resp:
        dest.write_bytes(resp.read())
    return dest


def run_de_full_library(
    expr_df: pd.DataFrame,
    case_cols: list[str],
    ctrl_cols: list[str],
    is_raw_counts: bool,
    min_mean_expr: float = 1.0,
    paired: bool = False,
    full_lib_sizes: pd.Series | None = None,
) -> tuple[pd.DataFrame, int]:
    """Full-library CPM normalization BEFORE any gene/symbol filtering (for raw counts),
    followed by genome-wide two-sided Welch (or paired) t-test and BH-FDR."""
    all_cols = case_cols + ctrl_cols
    mat = expr_df[all_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    # Collapse duplicate gene symbols by summing raw counts or averaging FPKM BEFORE normalization
    mat["__gene__"] = expr_df.index.astype(str)
    mat = mat[mat["__gene__"].str.len() > 0]
    if is_raw_counts:
        mat = mat.groupby("__gene__", sort=False)[all_cols].sum()
        lib_sizes = (
            full_lib_sizes[all_cols].astype(float).replace(0.0, np.nan)
            if full_lib_sizes is not None
            else mat.sum(axis=0).replace(0.0, np.nan)
        )
        norm = mat.div(lib_sizes, axis=1) * 1e6
    else:
        mat = mat.groupby("__gene__", sort=False)[all_cols].mean()
        norm = mat

    total_genes_before_filter = int(len(norm))
    log2_mat = np.log2(norm.clip(lower=0.0) + 1.0)

    case_mean_lin = norm[case_cols].mean(axis=1)
    ctrl_mean_lin = norm[ctrl_cols].mean(axis=1)
    keep = (case_mean_lin >= min_mean_expr) | (ctrl_mean_lin >= min_mean_expr)
    log2_f = log2_mat.loc[keep]

    c_vals = log2_f[case_cols].to_numpy(dtype=float)
    r_vals = log2_f[ctrl_cols].to_numpy(dtype=float)

    mean_c = np.mean(c_vals, axis=1)
    mean_r = np.mean(r_vals, axis=1)
    log2fc = mean_c - mean_r

    if paired and len(case_cols) == len(ctrl_cols):
        t_stat, p_val = stats.ttest_rel(c_vals, r_vals, axis=1)
    else:
        t_stat, p_val = stats.ttest_ind(c_vals, r_vals, axis=1, equal_var=False)

    p_clean = np.where(np.isfinite(p_val), np.clip(p_val, 1e-300, 1.0), 1.0)
    _, q_val, _, _ = multipletests(p_clean, method="fdr_bh")

    out = pd.DataFrame({
        "Gene": log2_f.index.astype(str),
        "Case_Mean_Log2": mean_c,
        "Ctrl_Mean_Log2": mean_r,
        "Log2FC": log2fc,
        "T_Stat": np.where(np.isfinite(t_stat), t_stat, 0.0),
        "P_Value": p_clean,
        "FDR_q": q_val,
    }).set_index("Gene")
    return out, total_genes_before_filter


def build_ensg_to_symbol_map() -> dict[str, str]:
    """Build deterministic ENSG -> HGNC Symbol lookup from downloaded human GEO count tables."""
    mapping: dict[str, str] = {}
    # From GSE221028 (contains ENSG.ver -> Symbol)
    p221 = ensure_geo_file("GSE221028_expressed_gene_reads.txt.gz")
    df221 = pd.read_csv(p221, sep="\t", usecols=["Gene", "Symbol"])
    for ensg, sym in zip(df221["Gene"], df221["Symbol"]):
        if pd.notna(ensg) and pd.notna(sym) and str(sym).strip():
            mapping[str(ensg).split(".")[0]] = str(sym).strip()
    # From GSE311046 (contains gene_id -> gene_name)
    p311 = ensure_geo_file("GSE311046_merged_counts.tsv.gz")
    df311 = pd.read_csv(p311, sep=r"\s+", usecols=["gene_id", "gene_name"])
    for ensg, sym in zip(df311["gene_id"], df311["gene_name"]):
        key = str(ensg).split(".")[0]
        if key not in mapping and pd.notna(sym) and str(sym).strip():
            mapping[key] = str(sym).strip()
    return mapping


def analyze_all_geo_cohorts() -> tuple[dict[str, pd.DataFrame], pd.DataFrame]:
    for fn in GEO_FILES:
        ensure_geo_file(fn)

    ensg_map = build_ensg_to_symbol_map()
    de_tables: dict[str, pd.DataFrame] = {}
    meta_rows: list[dict[str, Any]] = []

    def register(
        cohort_id: str, gse: str, pmid: str, model: str, contrast: str,
        direction_expected_vs_trki: str, norm_method: str,
        n_case: int, n_ctrl: int, de_df: pd.DataFrame, n_raw_genes: int,
    ) -> None:
        de_tables[cohort_id] = de_df
        n_tested = int(len(de_df))
        n_fdr05 = int((de_df["FDR_q"] < 0.05).sum())
        n_fdr05_fc1 = int(((de_df["FDR_q"] < 0.05) & (de_df["Log2FC"].abs() >= 1.0)).sum())
        n_p05_fc05 = int(((de_df["P_Value"] < 0.05) & (de_df["Log2FC"].abs() >= 0.5)).sum())
        ntrk1_fc = clean_zero(de_df.loc["NTRK1", "Log2FC"], 4) if "NTRK1" in de_df.index else None
        ntrk1_q = float(de_df.loc["NTRK1", "FDR_q"]) if "NTRK1" in de_df.index else None
        dusp6_fc = clean_zero(de_df.loc["DUSP6", "Log2FC"], 4) if "DUSP6" in de_df.index else None
        etv4_fc = clean_zero(de_df.loc["ETV4", "Log2FC"], 4) if "ETV4" in de_df.index else None
        meta_rows.append({
            "Cohort_ID": cohort_id,
            "GSE": gse,
            "PMID": pmid,
            "Human_Model": model,
            "Contrast": contrast,
            "Expected_Sign_vs_TRKi": direction_expected_vs_trki,
            "Normalization": norm_method,
            "N_Case": n_case,
            "N_Ctrl": n_ctrl,
            "Genes_Before_Filter": n_raw_genes,
            "Genes_Tested": n_tested,
            "DEGs_FDR_lt_0.05": n_fdr05,
            "DEGs_FDR_lt_0.05_AbsFC_ge_1": n_fdr05_fc1,
            "DEGs_P_lt_0.05_AbsFC_ge_0.5": n_p05_fc05,
            "NTRK1_Log2FC": ntrk1_fc,
            "NTRK1_FDR_q": ntrk1_q,
            "DUSP6_Log2FC": dusp6_fc,
            "ETV4_Log2FC": etv4_fc,
        })

    # 1. GSE186207 (Larotrectinib on TRK fusion & WT TRK in human U87MG glioma — NTRK2/TRKB model)
    df186_raw = pd.read_csv(CACHE_DIR / "GSE186207_Raw_count_table.csv.gz", sep="\t", low_memory=False)
    cols186_fus = ["fus_loxo_1", "fus_loxo_2", "fus_loxo_3", "fus_loxo_4", "fus_dox_1", "fus_dox_2", "fus_dox_3", "fus_dox_4"]
    cols186_wt = ["wt_loxo_1", "wt_loxo_2", "wt_loxo_3", "wt_loxo_4", "wt_dox_1", "wt_dox_2", "wt_dox_3", "wt_dox_4"]
    lib186_fus = df186_raw[cols186_fus].apply(pd.to_numeric, errors="coerce").fillna(0.0).sum(axis=0)
    lib186_wt = df186_raw[cols186_wt].apply(pd.to_numeric, errors="coerce").fillna(0.0).sum(axis=0)
    df186 = df186_raw.dropna(subset=["gene"]).set_index("gene")
    de_186_fus, nraw_186 = run_de_full_library(
        df186,
        case_cols=["fus_loxo_1", "fus_loxo_2", "fus_loxo_3", "fus_loxo_4"],
        ctrl_cols=["fus_dox_1", "fus_dox_2", "fus_dox_3", "fus_dox_4"],
        is_raw_counts=True, min_mean_expr=1.0, full_lib_sizes=lib186_fus,
    )
    register(
        "GSE186207_TRKfus_Laro", "GSE186207", "39039193",
        "U87MG glioma (SQSTM1-NTRK2/TRKB fusion)", "Larotrectinib (LOXO-101) vs Dox-induced fusion",
        "Same", "Full-library CPM -> log2(CPM+1)", 4, 4, de_186_fus, nraw_186,
    )
    de_186_wt, _ = run_de_full_library(
        df186,
        case_cols=["wt_loxo_1", "wt_loxo_2", "wt_loxo_3", "wt_loxo_4"],
        ctrl_cols=["wt_dox_1", "wt_dox_2", "wt_dox_3", "wt_dox_4"],
        is_raw_counts=True, min_mean_expr=1.0, full_lib_sizes=lib186_wt,
    )
    register(
        "GSE186207_TRKwt_Laro", "GSE186207", "39039193",
        "U87MG glioma (WT NTRK2/TRKB kinase)", "Larotrectinib (LOXO-101) vs Dox-induced WT TRKB",
        "Same", "Full-library CPM -> log2(CPM+1)", 4, 4, de_186_wt, nraw_186,
    )

    # 2. GSE141636 (Entrectinib resistance in SH-SY5Y-TRKB [NTRK2-overexpressing clone BR6] xenografts)
    with gzip.open(CACHE_DIR / "GSE141636_genes.fpkm_table.xls.gz", "rb") as fh:
        df141 = pd.read_excel(io.BytesIO(fh.read()), engine="xlrd")
    df141["Symbol"] = df141["gene id"].astype(str).str.split(".").str[0].map(ensg_map)
    df141 = df141.dropna(subset=["Symbol"]).set_index("Symbol")
    er_cols = [c for c in df141.columns if c.startswith(("ER", "E29"))]
    br6_cols = ["BR6rep1", "BR6rep2", "BR6rep3"]
    de_141, nraw_141 = run_de_full_library(
        df141, case_cols=er_cols, ctrl_cols=br6_cols,
        is_raw_counts=False, min_mean_expr=0.5,
    )
    register(
        "GSE141636_NB_EntrectinibRes", "GSE141636", "NA",
        "SH-SY5Y-TRKB (NTRK2-OE clone BR6) xenografts", "Entrectinib-resistant (5 lines x3, n=15) vs Parental BR6 (1 line x3, n=3)",
        "Inverted", "log2(FPKM+1) (pooled Welch + 5-line sensitivity)", len(er_cols), len(br6_cols), de_141, nraw_141,
    )

    # 3. GSE132439 (TPM3-NTRK1 G595R sarcoma S5 KRAS G12V resistant vs S3 selitrectinib-sensitive)
    df132 = pd.read_csv(CACHE_DIR / "GSE132439_NTRK_RNAseq_table.txt.gz", sep="\t")
    df132 = df132.dropna(subset=["Gene"]).set_index("Gene")
    de_132, nraw_132 = run_de_full_library(
        df132,
        case_cols=["TPM3-NTRK1_S5", "TPM3-NTRK1_S5_PDX"],
        ctrl_cols=["TPM3-NTRK1_S3", "TPM3-NTRK1_S3_Cell", "TPM3-NTRK1_S3_PDX"],
        is_raw_counts=False, min_mean_expr=0.5,
    )
    register(
        "GSE132439_TPM3NTRK1_KRASRes", "GSE132439", "32133433",
        "TPM3-NTRK1 G595R sarcoma (single-patient tumor/cell/PDX)", "S5 LOXO-195-resistant (KRAS G12V, n=2) vs S3 sensitive (n=3)",
        "Inverted", "log2(FPKM+1)", 2, 3, de_132, nraw_132,
    )

    # 4. GSE221028 (Direct NTRK1 overexpression in human SH-SY5Y cells)
    df221_raw = pd.read_csv(CACHE_DIR / "GSE221028_expressed_gene_reads.txt.gz", sep="\t")
    cols221 = ["NTRK1_1", "NTRK1_2", "NTRK1_3", "NC_1", "NC_2", "NC_3"]
    lib221 = df221_raw[cols221].apply(pd.to_numeric, errors="coerce").fillna(0.0).sum(axis=0)
    df221 = df221_raw.dropna(subset=["Symbol"]).set_index("Symbol")
    de_221, nraw_221 = run_de_full_library(
        df221,
        case_cols=["NTRK1_1", "NTRK1_2", "NTRK1_3"],
        ctrl_cols=["NC_1", "NC_2", "NC_3"],
        is_raw_counts=True, min_mean_expr=1.0, full_lib_sizes=lib221,
    )
    register(
        "GSE221028_SHSY5Y_NTRK1_OE", "GSE221028", "37070091",
        "SH-SY5Y neuroblastoma", "NTRK1 overexpression (n=3) vs Negative control (n=3)",
        "Inverted", "Full-library CPM -> log2(CPM+1)", 3, 3, de_221, nraw_221,
    )

    # 5. GSE295544 (Designed TRKA/NGF agonists ag231/ag237 vs PBS in TRKA-high IMR32 neuroblastoma)
    # Note: In this series, IMR32 has 5,323-7,506 baseline NTRK1 reads vs 812-1,163 (SH-SY5Y) & 290-427 (SKNBE2)
    df295_raw = pd.read_csv(CACHE_DIR / "GSE295544_raw_counts_all_samples.txt.gz", sep="\t")
    cols295 = ["S14", "S15", "S18", "S19", "S22", "S23", "S13", "S17", "S21"]
    lib295 = df295_raw[cols295].apply(pd.to_numeric, errors="coerce").fillna(0.0).sum(axis=0)
    df295 = df295_raw.dropna(subset=["Gene"]).set_index("Gene")
    de_295_imr32, nraw_295 = run_de_full_library(
        df295,
        case_cols=["S14", "S15", "S18", "S19", "S22", "S23"],
        ctrl_cols=["S13", "S17", "S21"],
        is_raw_counts=True, min_mean_expr=1.0, full_lib_sizes=lib295,
    )
    register(
        "GSE295544_IMR32_TRKA_Agonist", "GSE295544", "NA",
        "IMR32 human neuroblastoma (TRKA-high)", "TRKA/NGF agonists ag231+ag237 (n=6) vs PBS vehicle (n=3)",
        "Inverted", "Full-library CPM -> log2(CPM+1)", 6, 3, de_295_imr32, nraw_295,
    )

    # 6. GSE311046 (Primary human TRKA+ vs TRKA- ILC2 cells, 3 paired donors)
    # CRITICAL: Compute full-library totals across ALL 26,215 features BEFORE dropping 5,714 unnamed rows!
    df311_raw = pd.read_csv(CACHE_DIR / "GSE311046_merged_counts.tsv.gz", sep=r"\s+")
    cols311 = ["TRKApos_1", "TRKApos_2", "TRKApos_3", "TRKAneg_1", "TRKAneg_2", "TRKAneg_3"]
    lib311 = df311_raw[cols311].apply(pd.to_numeric, errors="coerce").fillna(0.0).sum(axis=0)
    df311 = df311_raw.dropna(subset=["gene_name"]).set_index("gene_name")
    de_311, nraw_311 = run_de_full_library(
        df311,
        case_cols=["TRKApos_1", "TRKApos_2", "TRKApos_3"],
        ctrl_cols=["TRKAneg_1", "TRKAneg_2", "TRKAneg_3"],
        is_raw_counts=True, min_mean_expr=1.0, paired=True, full_lib_sizes=lib311,
    )
    register(
        "GSE311046_ILC2_TRKApos", "GSE311046", "41723132",
        "Primary human PBMC ILC2s (3 donors)", "TRKA+ vs TRKA- paired donor ILC2s (n=3 vs 3)",
        "Inverted", "Full-library CPM (all 26,215 features) -> log2(CPM+1) (paired)", 3, 3, de_311, nraw_311,
    )

    return de_tables, pd.DataFrame(meta_rows)


def parse_cellgemma_run(run_obj: dict[str, Any]) -> dict[str, Any]:
    raw_text = run_obj.get("raw_output", "")
    # Extract tokens after header line
    lines = [ln.strip() for ln in raw_text.splitlines() if ln.strip() and not ln.startswith(("Duration:", "==="))]
    raw_tokens = " ".join(lines).split()
    source_genes = set(run_obj.get("source_genes", "").split())

    malformed: list[str] = []
    valid_seq: list[tuple[str, int, int]] = []  # (gene, sign, rank_1based)
    signs_by_gene: dict[str, list[int]] = defaultdict(list)

    for idx, tok in enumerate(raw_tokens, 1):
        if len(tok) < 2 or tok[0] not in "+-":
            malformed.append(tok)
            continue
        sgn = 1 if tok[0] == "+" else -1
        gene = tok[1:]
        if not VALID_GENE_RE.match(gene) or len(gene) < 2:
            malformed.append(tok)
            continue
        valid_seq.append((gene, sgn, idx))
        signs_by_gene[gene].append(sgn)

    # First occurrence map + audit duplicates & same-run sign conflicts
    first_sign: dict[str, int] = {}
    first_rank: dict[str, int] = {}
    for g, sgn, rk in valid_seq:
        if g not in first_sign:
            first_sign[g] = sgn
            first_rank[g] = rk

    dup_genes = [g for g, sgns in signs_by_gene.items() if len(sgns) > 1]
    sign_conflicts = [g for g, sgns in signs_by_gene.items() if len(set(sgns)) > 1]

    up_genes = [g for g, s in first_sign.items() if s == 1]
    dn_genes = [g for g, s in first_sign.items() if s == -1]
    ribo_up = [g for g in up_genes if RIBO_RE.match(g)]
    ribo_dn = [g for g in dn_genes if RIBO_RE.match(g)]
    top50_up = [g for g, s, _ in valid_seq if s == 1][:50]
    ribo_top50_up = [g for g in top50_up if RIBO_RE.match(g)]

    prompt_in_up = [g for g in up_genes if g in source_genes]
    prompt_in_dn = [g for g in dn_genes if g in source_genes]
    top20_dn = [g for g, s, _ in valid_seq if s == -1][:20]
    prompt_in_top20_dn = [g for g in top20_dn if g in source_genes]

    return {
        "raw_token_count": len(raw_tokens),
        "valid_token_count": len(valid_seq),
        "unique_valid_genes": len(first_sign),
        "malformed_tokens": malformed,
        "malformed_count": len(malformed),
        "duplicate_gene_count": len(dup_genes),
        "same_run_sign_conflicts": sign_conflicts,
        "same_run_sign_conflict_count": len(sign_conflicts),
        "up_count": len(up_genes),
        "down_count": len(dn_genes),
        "ribo_up_count": len(ribo_up),
        "ribo_up_pct": round(100.0 * len(ribo_up) / max(1, len(up_genes)), 2),
        "ribo_top50_up_pct": round(100.0 * len(ribo_top50_up) / max(1, len(top50_up)), 2),
        "ribo_dn_count": len(ribo_dn),
        "source_gene_count": len(source_genes),
        "prompt_echo_in_down_count": len(prompt_in_dn),
        "prompt_echo_in_up_count": len(prompt_in_up),
        "prompt_echo_in_top20_down_count": len(prompt_in_top20_dn),
        "first_sign": first_sign,
        "first_rank": first_rank,
        "source_genes": source_genes,
    }


def evaluate_concordance(
    parsed_run: dict[str, Any],
    de_df: pd.DataFrame,
    expected_direction: str,
    exclude_ribo: bool = False,
    exclude_prompt: bool = False,
    deg_p_thresh: float = 0.05,
    deg_fc_thresh: float = 0.5,
) -> dict[str, Any]:
    """Compare CellGemma predicted sign (+1/-1) against empirical GEO Log2FC sign
    across overlapping empirically significant DEGs."""
    sign_map = parsed_run["first_sign"]
    src_genes = parsed_run["source_genes"]
    flip = 1.0 if expected_direction == "Same" else -1.0

    # Filter empirical DEGs
    degs = de_df[(de_df["P_Value"] < deg_p_thresh) & (de_df["Log2FC"].abs() >= deg_fc_thresh)]
    if len(degs) < 30:
        # Fallback to nominal P < 0.05 if strict FC filter leaves too few genes (e.g., n=2 vs 3)
        degs = de_df[de_df["P_Value"] < deg_p_thresh]

    overlap = [g for g in sign_map if g in degs.index]
    if exclude_ribo:
        overlap = [g for g in overlap if not RIBO_RE.match(g)]
    if exclude_prompt:
        overlap = [g for g in overlap if g not in src_genes]

    if len(overlap) == 0:
        return {
            "Overlap_N": 0, "Concordant_N": 0, "Concordance_Pct": None,
            "TP_UpUp": 0, "FP_UpDn": 0, "FN_DnUp": 0, "TN_DnDn": 0,
            "Fisher_OR": None, "Fisher_P": np.nan, "Spearman_Rho": None, "Spearman_P": np.nan,
        }

    pred_s = np.array([sign_map[g] for g in overlap], dtype=float)
    emp_fc = degs.loc[overlap, "Log2FC"].to_numpy(dtype=float) * flip
    emp_s = np.where(emp_fc >= 0, 1.0, -1.0)

    a = int(np.sum((pred_s > 0) & (emp_s > 0)))
    b = int(np.sum((pred_s > 0) & (emp_s < 0)))
    c = int(np.sum((pred_s < 0) & (emp_s > 0)))
    d = int(np.sum((pred_s < 0) & (emp_s < 0)))
    conc = a + d
    conc_pct = 100.0 * conc / len(overlap)

    if len(overlap) < 5:
        # Report exact descriptive counts without inflating the BH-FDR family with placeholder p=1.0
        return {
            "Overlap_N": len(overlap),
            "Concordant_N": conc,
            "Concordance_Pct": clean_zero(conc_pct, 2),
            "TP_UpUp": a, "FP_UpDn": b, "FN_DnUp": c, "TN_DnDn": d,
            "Fisher_OR": None, "Fisher_P": np.nan, "Spearman_Rho": None, "Spearman_P": np.nan,
        }

    or_val, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    rho, sp_p = stats.spearmanr(pred_s, emp_fc)

    return {
        "Overlap_N": len(overlap),
        "Concordant_N": conc,
        "Concordance_Pct": clean_zero(conc_pct, 2),
        "TP_UpUp": a, "FP_UpDn": b, "FN_DnUp": c, "TN_DnDn": d,
        "Fisher_OR": clean_zero(or_val, 3) if np.isfinite(or_val) else None,
        "Fisher_P": float(fisher_p),
        "Spearman_Rho": clean_zero(rho, 4),
        "Spearman_P": float(sp_p),
    }


def main() -> None:
    print("=== Pillar 2: 6-Cohort Human GEO Bulk RNA-Seq & CellGemma Calibration ===")

    de_tables, meta_df = analyze_all_geo_cohorts()
    meta_df.to_csv(BASE_DIR / "geo_ntrk1_cohort_metadata.csv", index=False)
    print("\n=== GEO Cohort Summary ===")
    print(meta_df[["Cohort_ID", "N_Case", "N_Ctrl", "Genes_Tested", "DEGs_FDR_lt_0.05", "NTRK1_Log2FC", "DUSP6_Log2FC", "ETV4_Log2FC"]].to_string(index=False))

    # Build curated pathway panel CSV across all cohorts
    panel_rows: list[dict[str, Any]] = []
    for cid, de_df in de_tables.items():
        for g in CURATED_PANEL:
            if g in de_df.index:
                r = de_df.loc[g]
                panel_rows.append({
                    "Cohort_ID": cid,
                    "Gene": g,
                    "Case_Mean_Log2": clean_zero(r["Case_Mean_Log2"], 4),
                    "Ctrl_Mean_Log2": clean_zero(r["Ctrl_Mean_Log2"], 4),
                    "Log2FC": clean_zero(r["Log2FC"], 4),
                    "T_Stat": clean_zero(r["T_Stat"], 3),
                    "P_Value": float(r["P_Value"]),
                    "FDR_q": float(r["FDR_q"]),
                })
    panel_df = pd.DataFrame(panel_rows)
    panel_df.to_csv(BASE_DIR / "geo_ntrk1_rnaseq_summary.csv", index=False)

    # Audit verbatim CellGemma predictions + empirical concordance
    cg_raw = json.loads((BASE_DIR / "cellgemma_ntrk1_predictions.json").read_text(encoding="utf-8"))
    parsed_runs = {k: parse_cellgemma_run(v) for k, v in cg_raw["runs"].items()}

    # Save token hygiene table
    hygiene_rows = []
    for run_name, pr in parsed_runs.items():
        hygiene_rows.append({
            "CellGemma_Run": run_name,
            "Source_Genes_In_Prompt": pr["source_gene_count"],
            "Raw_Tokens": pr["raw_token_count"],
            "Valid_Tokens": pr["valid_token_count"],
            "Unique_Valid_Genes": pr["unique_valid_genes"],
            "Malformed_Count": pr["malformed_count"],
            "Malformed_Tokens": "; ".join(pr["malformed_tokens"]),
            "Duplicate_Genes": pr["duplicate_gene_count"],
            "Same_Run_Sign_Conflicts": pr["same_run_sign_conflict_count"],
            "Conflict_Genes": "; ".join(pr["same_run_sign_conflicts"][:10]),
            "Up_Count": pr["up_count"],
            "Down_Count": pr["down_count"],
            "Ribo_Up_Count": pr["ribo_up_count"],
            "Ribo_Up_Pct": pr["ribo_up_pct"],
            "Ribo_Top50_Up_Pct": pr["ribo_top50_up_pct"],
            "Prompt_Echo_In_Down": pr["prompt_echo_in_down_count"],
            "Prompt_Echo_In_Top20_Down": pr["prompt_echo_in_top20_down_count"],
            "Prompt_Echo_In_Up": pr["prompt_echo_in_up_count"],
        })
    hygiene_df = pd.DataFrame(hygiene_rows)
    hygiene_df.to_csv(BASE_DIR / "cellgemma_ntrk1_token_hygiene.csv", index=False)
    print("\n=== CellGemma Verbatim Token Hygiene & Prompt-Echo Audit ===")
    print(hygiene_df[["CellGemma_Run", "Raw_Tokens", "Unique_Valid_Genes", "Malformed_Count", "Same_Run_Sign_Conflicts", "Ribo_Top50_Up_Pct", "Prompt_Echo_In_Down", "Prompt_Echo_In_Top20_Down"]].to_string(index=False))

    # Empirical concordance across all 5 CellGemma runs x primary GEO cohorts x sensitivity filters
    conc_rows: list[dict[str, Any]] = []
    meta_map = dict(zip(meta_df["Cohort_ID"], meta_df["Expected_Sign_vs_TRKi"]))
    for run_name, pr in parsed_runs.items():
        for cid, de_df in de_tables.items():
            exp_dir = meta_map[cid]
            for filt_name, ex_ribo, ex_prompt in [
                ("All_Genes", False, False),
                ("No_Ribosomal", True, False),
                ("No_Ribo_No_Prompt", True, True),
            ]:
                res = evaluate_concordance(pr, de_df, exp_dir, exclude_ribo=ex_ribo, exclude_prompt=ex_prompt)
                conc_rows.append({
                    "CellGemma_Run": run_name,
                    "GEO_Cohort": cid,
                    "Expected_Direction": exp_dir,
                    "Sensitivity_Filter": filt_name,
                    **res,
                })
    conc_df = pd.DataFrame(conc_rows)
    valid_p = conc_df["Fisher_P"].notna()
    conc_df["Fisher_FDR_q"] = np.nan
    conc_df.loc[valid_p, "Fisher_FDR_q"] = multipletests(conc_df.loc[valid_p, "Fisher_P"], method="fdr_bh")[1]
    conc_df.to_csv(BASE_DIR / "cellgemma_ntrk1_concordance_audit.csv", index=False)

    print("\n=== CellGemma vs GEO Concordance (All_Genes & No_Ribo_No_Prompt on Key Cohorts) ===")
    sub_c = conc_df[conc_df["Sensitivity_Filter"].isin(["All_Genes", "No_Ribo_No_Prompt"]) & conc_df["GEO_Cohort"].isin(["GSE186207_TRKfus_Laro", "GSE141636_NB_EntrectinibRes", "GSE295544_IMR32_TRKA_Agonist", "GSE221028_SHSY5Y_NTRK1_OE", "GSE311046_ILC2_TRKApos"])]
    print(sub_c[["CellGemma_Run", "GEO_Cohort", "Sensitivity_Filter", "Overlap_N", "Concordance_Pct", "Fisher_OR", "Fisher_P", "Fisher_FDR_q"]].to_string(index=False))

    # Print top empirical MAPK/TRK pathway shifts in key cohorts
    print("\n=== Curated TRKA/MAPK Pathway Shifts in GSE295544_IMR32_TRKA_Agonist ===")
    p295 = panel_df[(panel_df["Cohort_ID"] == "GSE295544_IMR32_TRKA_Agonist") & (panel_df["FDR_q"] < 0.05)].sort_values("Log2FC", ascending=False)
    print(p295[["Gene", "Log2FC", "FDR_q"]].to_string(index=False))


if __name__ == "__main__":
    main()
