#!/usr/bin/env python3
"""Pillar 1: Broad DepMap 24Q4 & PRISM 24Q2 Functional Genomics Audit for NTRK1 (TRKA).

Quantifies the dual false-negative / false-positive CRISPR essentiality paradox in NTRK1:
  1. Single-nucleotide sgRNA fusion-breakpoint audit mapping every Avana (n=4), KY (n=5),
     and Humagne (n=2 dual-guide pairs / 4 spacers) NTRK1 guide plus Avana/KY TPM3 guides
     against canonical GRCh38 NM_002529.4 (NTRK1, 17 exons) and non-muscle NM_001043351.2
     (8 exons, Exon 7 breakpoint; equivalent to MANE Select NM_153649.4 Exon 7 and
     skeletal-muscle NM_152263.4 Exon 8) relative to KM12 (ACH-000969) TPM3(ex7)-NTRK1(ex10)
     breakpoints (chr1:154,170,400:- [154 rds] / chr1:154,169,305:- [93 rds] -> chr1:156,874,571:+).
  2. Built-in 5' fusion-partner positive control (TPM3 Chronos in KM12 vs all Bowel CRC
     lines) + downstream TRKA signaling adapter co-dependencies (GRB2, SHC1, PTPN11,
     BCL2L1, MYC) and E3 ligase expression/essentiality (CRBN, VHL).
  3. False-positive audit of the sole Chronos < -0.5 hit (NCI-H1573, ACH-000916) and
     1q23-amplified unexpressed models (KMS-11, LP-1) combining expression, absolute CN,
     somatic driver mutations (KRAS G12A/STK11/KEAP1), and PRISM 24Q2 drug sensitivity.
  4. PatientID-deduplicated pan-cancer and lineage-stratified analyses with Benjamini-
     Hochberg FDR correction.

100% portable: uses Path(__file__).resolve().parent and .cache/depmap/.
"""

from __future__ import annotations

import json
import math
import re
import ssl
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

# Public Figshare / UCSC endpoints for standalone reproduction if local cache is absent
FIGSHARE_URLS = {
    "CRISPRInferredGuideEfficacy.csv": "https://ndownloader.figshare.com/files/51064919",
    "Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv": "https://ndownloader.figshare.com/files/46630981",
    "Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv": "https://ndownloader.figshare.com/files/46630978",
    "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv": "https://ndownloader.figshare.com/files/46630984",
    "AvanaGuideMap.csv": "https://ndownloader.figshare.com/files/51063575",
    "KYGuideMap.csv": "https://ndownloader.figshare.com/files/51065258",
    "HumagneGuideMap.csv": "https://ndownloader.figshare.com/files/51065234",
}

UCSC_URLS = {
    "ucsc_refseq_ntrk1.json": "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom=chr1;start=156815000;end=156885000",
    "ucsc_refseq_tpm3.json": "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom=chr1;start=154155000;end=154195000",
}

# Canonical KM12 TPM3-NTRK1 fusion breakpoints from OmicsFusionFiltered.csv (GRCh38)
KM12_MODEL_ID = "ACH-000969"
H1573_MODEL_ID = "ACH-000916"
KM12_NTRK1_RIGHT_BP = 156874571  # chr1:156874571:+ (start of NM_002529.4 exon 10)
KM12_TPM3_LEFT_BP = 154170400    # chr1:154170400:- (3' end of NM_153649.4 exon 7 / NM_152263.4 exon 8)

CURATED_GENES = [
    "NTRK1", "NTRK2", "NTRK3", "NGF", "TPM3",
    "SHC1", "GRB2", "PTPN11", "SOS1", "KRAS", "BRAF", "MAPK1", "MAP2K1",
    "PLCG1", "PIK3CA", "AKT1", "MYC", "CCND1", "BCL2L1", "MCL1",
    "EGFR", "ERBB2", "ERBB3", "MET", "IGF1R", "CRBN", "VHL",
]

PRISM_TRK_PANEL = [
    ("LOXO-101 (Larotrectinib)", "BRD:BRD-K36574127-001-01-3", "Selective Pan-TRK (1st-gen)"),
    ("Entrectinib", "BRD:BRD-K39009484-001-01-4", "TRK/ROS1/ALK (1st-gen)"),
    ("Selitrectinib", "BRD:BRD-K00003441-001-01-9", "Macrocyclic Pan-TRK (2nd-gen)"),
    ("Repotrectinib", "BRD:BRD-K00003447-001-01-9", "Macrocyclic ROS1/TRK/ALK (2nd-gen)"),
    ("Altiratinib", "BRD:BRD-K78627070-001-01-5", "Type II MET/TRK/TIE2"),
    ("Sitravatinib", "BRD:BRD-K00003238-001-01-9", "Type II Multi-RTK/TRK"),
    ("Belizatinib", "BRD:BRD-K00003245-001-01-9", "TRK/ALK Dual Inhibitor"),
    ("Lestaurtinib", "BRD:BRD-A27376179-001-01-3", "Multi-Kinase FLT3/JAK2/TRK"),
    ("GW-441756", "BRD:BRD-K41312087-001-02-7", "Tool TRKA Inhibitor"),
    ("Regorafenib", "BRD:BRD-K16730910-001-07-3", "Type II Multi-Kinase (TRKA off-target)"),
    ("Cabozantinib", "BRD:BRD-K51544265-001-04-2", "Type II MET/VEGFR2/TRK"),
]


def clean_zero(val: float | int | None, ndigits: int = 4) -> float | None:
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return None
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def ensure_file(filename: str, url: str) -> Path:
    dest = CACHE_DIR / filename
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "NTRK1-Translational-Pharmacology/1.0"})
    with urllib.request.urlopen(req, context=SSL_CTX, timeout=180) as resp:
        dest.write_bytes(resp.read())
    return dest


def load_exons(ucsc_file: Path, transcript_prefix: str, gene_sym: str) -> tuple[str, str, list[tuple[int, int, int]]]:
    data = json.loads(ucsc_file.read_text(encoding="utf-8"))
    recs = [x for x in data.get("ncbiRefSeqCurated", []) if x.get("name2") == gene_sym and x["name"].startswith(transcript_prefix)]
    if not recs:
        raise RuntimeError(f"Transcript {transcript_prefix} not found for {gene_sym}")
    rec = recs[0]
    starts = [int(v) + 1 for v in rec["exonStarts"].split(",") if v]
    ends = [int(v) for v in rec["exonEnds"].split(",") if v]
    strand = rec["strand"]
    pairs = list(zip(starts, ends))
    if strand == "-":
        pairs = list(reversed(pairs))
    exons = [(i + 1, a, b) for i, (a, b) in enumerate(pairs)]
    return rec["name"], strand, exons


def map_pos_to_exon(pos: int, exons: list[tuple[int, int, int]]) -> str:
    for ex_num, s, e in exons:
        if s <= pos <= e:
            return f"Exon {ex_num}"
    # Nearest intron / flank
    for idx in range(len(exons) - 1):
        e1, s1, b1 = exons[idx]
        e2, s2, b2 = exons[idx + 1]
        lo, hi = min(s1, b1, s2, b2), max(s1, b1, s2, b2)
        if lo <= pos <= hi:
            return f"Intron {e1}-{e2}"
    return "Flanking"


def ntrk1_domain_for_exon(exon_label: str) -> str:
    m = re.search(r"Exon (\d+)", exon_label)
    if not m:
        return "Intronic/Flanking"
    ex = int(m.group(1))
    if ex == 1:
        return "Signal peptide / N-term (ECD, deleted)"
    if ex in (2, 3, 4, 5):
        return "LRR1-3 / Cys-rich ECD (deleted)"
    if ex in (6, 7):
        return "Ig-like C2-1 ECD (deleted)"
    if ex in (8, 9):
        return "Ig-like C2-2 NGF-binding ECD (deleted)"
    if ex == 10:
        return "Transmembrane (RETAINED)"
    if ex in (11, 12):
        return "Juxtamembrane / Shc dock (RETAINED)"
    return "Tyrosine Kinase Domain (RETAINED)"


def parse_alignment(aln: str) -> tuple[str, int, str]:
    m = re.match(r"^(chr\w+)_(\d+)_([+-])$", str(aln).strip())
    if not m:
        return ("", -1, "")
    return (m.group(1), int(m.group(2)), m.group(3))


def run_sgrna_breakpoint_audit() -> tuple[pd.DataFrame, dict[str, Any]]:
    for fn, url in UCSC_URLS.items():
        ensure_file(fn, url)
    for fn in ("CRISPRInferredGuideEfficacy.csv", "AvanaGuideMap.csv", "KYGuideMap.csv", "HumagneGuideMap.csv"):
        ensure_file(fn, FIGSHARE_URLS[fn])

    ntrk1_tx, _, ntrk1_exons = load_exons(CACHE_DIR / "ucsc_refseq_ntrk1.json", "NM_002529", "NTRK1")
    # Primary non-muscle 8-exon TPM3 isoform containing all 9 Avana+KY guide regions (Exon 7 = chr1:154,170,400:-)
    tpm3_tx, _, tpm3_exons = load_exons(CACHE_DIR / "ucsc_refseq_tpm3.json", "NM_001043351", "TPM3")
    tpm3_musc_tx, _, tpm3_musc_exons = load_exons(CACHE_DIR / "ucsc_refseq_tpm3.json", "NM_152263", "TPM3")
    geff = pd.read_csv(CACHE_DIR / "CRISPRInferredGuideEfficacy.csv")
    eff_map = dict(zip(geff["sgRNA"], geff["Efficacy"]))

    rows: list[dict[str, Any]] = []
    # Single-guide libraries (Avana & KY)
    for lib_name, fname in [("Avana", "AvanaGuideMap.csv"), ("KY", "KYGuideMap.csv")]:
        gm = pd.read_csv(CACHE_DIR / fname)
        sub = gm[gm["Gene"].astype(str).str.startswith(("NTRK1 ", "TPM3 "))].copy()
        for _, r in sub.iterrows():
            gene = str(r["Gene"]).split()[0]
            chrom, pos, strand = parse_alignment(r["GenomeAlignment"])
            used = bool(r["UsedByChronos"])
            if gene == "NTRK1":
                exon = map_pos_to_exon(pos, ntrk1_exons)
                alt_exon = ""
                domain = ntrk1_domain_for_exon(exon)
                dist_bp = pos - KM12_NTRK1_RIGHT_BP
                retained = pos >= KM12_NTRK1_RIGHT_BP
                tx = ntrk1_tx
                bp_ref = KM12_NTRK1_RIGHT_BP
            else:
                exon = map_pos_to_exon(pos, tpm3_exons)
                if not exon.startswith("Exon") and abs(pos - 154172978) <= 2:
                    exon = "Exon 4 splice boundary (+1 bp)"
                m_ex = map_pos_to_exon(pos, tpm3_musc_exons)
                if not m_ex.startswith("Exon") and abs(pos - 154172978) <= 2:
                    m_ex = "Exon 5 splice boundary (+1 bp)"
                alt_exon = f"{tpm3_musc_tx}:{m_ex}"
                domain = "Coiled-coil 5' Partner (RETAINED side)" if pos >= KM12_TPM3_LEFT_BP else "C-term TPM3 (deleted)"
                dist_bp = pos - KM12_TPM3_LEFT_BP
                retained = pos >= KM12_TPM3_LEFT_BP
                tx = tpm3_tx
                bp_ref = KM12_TPM3_LEFT_BP
            rows.append({
                "Library": lib_name,
                "Gene": gene,
                "Transcript": tx,
                "sgRNA_Sequence": r["sgRNA"],
                "Spacer_Slot": "Single",
                "Chrom": chrom,
                "GRCh38_Pos": pos,
                "Guide_Strand": strand,
                "Mapped_Exon": exon,
                "Alt_Isoform_Exon": alt_exon,
                "Protein_Domain": domain,
                "KM12_Fusion_Breakpoint": bp_ref,
                "Signed_Dist_From_Breakpoint_bp": dist_bp,
                "Retained_In_KM12_Fusion": retained,
                "Used_By_Chronos": used,
                "Drop_Reason": "" if pd.isna(r.get("DropReason")) else str(r.get("DropReason")),
                "Inferred_Efficacy": clean_zero(eff_map.get(r["sgRNA"]), 4),
            })

    # Dual-guide library (Humagne) for NTRK1
    hg = pd.read_csv(CACHE_DIR / "HumagneGuideMap.csv")
    hg_sub = hg[hg["Gene"].astype(str).str.startswith("NTRK1 ")].copy()
    for _, r in hg_sub.iterrows():
        for slot, seq_col, aln_col in [("Spacer_1", "sgRNA", "GenomeAlignment"), ("Spacer_2", "sgRNA2", "GenomeAlignment2")]:
            chrom, pos, strand = parse_alignment(r[aln_col])
            exon = map_pos_to_exon(pos, ntrk1_exons)
            domain = ntrk1_domain_for_exon(exon)
            dist_bp = pos - KM12_NTRK1_RIGHT_BP
            retained = pos >= KM12_NTRK1_RIGHT_BP
            rows.append({
                "Library": f"Humagne_{r['Set']}",
                "Gene": "NTRK1",
                "Transcript": ntrk1_tx,
                "sgRNA_Sequence": r[seq_col],
                "Spacer_Slot": slot,
                "Chrom": chrom,
                "GRCh38_Pos": pos,
                "Guide_Strand": strand,
                "Mapped_Exon": exon,
                "Alt_Isoform_Exon": "",
                "Protein_Domain": domain,
                "KM12_Fusion_Breakpoint": KM12_NTRK1_RIGHT_BP,
                "Signed_Dist_From_Breakpoint_bp": dist_bp,
                "Retained_In_KM12_Fusion": retained,
                "Used_By_Chronos": bool(r["UsedByChronos"]),
                "Drop_Reason": "" if pd.isna(r.get("DropReason")) else str(r.get("DropReason")),
                "Inferred_Efficacy": clean_zero(eff_map.get(r[seq_col]), 4),
            })

    df = pd.DataFrame(rows).sort_values(["Gene", "Library", "GRCh38_Pos"]).reset_index(drop=True)

    # Exact Fisher's test: Avana+KY used NTRK1 guides (0/9 retained) vs Avana+KY used TPM3 guides (8/8 retained)
    ak = df[df["Library"].isin(["Avana", "KY"]) & df["Used_By_Chronos"]]
    n_ntrk1_ret = int(ak[(ak["Gene"] == "NTRK1") & ak["Retained_In_KM12_Fusion"]].shape[0])
    n_ntrk1_del = int(ak[(ak["Gene"] == "NTRK1") & (~ak["Retained_In_KM12_Fusion"])].shape[0])
    n_tpm3_ret = int(ak[(ak["Gene"] == "TPM3") & ak["Retained_In_KM12_Fusion"]].shape[0])
    n_tpm3_del = int(ak[(ak["Gene"] == "TPM3") & (~ak["Retained_In_KM12_Fusion"])].shape[0])
    _, fisher_p = stats.fisher_exact([[n_ntrk1_ret, n_ntrk1_del], [n_tpm3_ret, n_tpm3_del]], alternative="two-sided")

    hum = df[df["Library"].str.startswith("Humagne")]
    meta = {
        "ntrk1_transcript": ntrk1_tx,
        "tpm3_transcript": tpm3_tx,
        "km12_ntrk1_right_bp": KM12_NTRK1_RIGHT_BP,
        "km12_tpm3_left_bp": KM12_TPM3_LEFT_BP,
        "avana_ky_ntrk1_used_total": n_ntrk1_ret + n_ntrk1_del,
        "avana_ky_ntrk1_retained": n_ntrk1_ret,
        "avana_ky_ntrk1_deleted": n_ntrk1_del,
        "avana_ky_tpm3_used_total": n_tpm3_ret + n_tpm3_del,
        "avana_ky_tpm3_retained": n_tpm3_ret,
        "avana_ky_tpm3_deleted": n_tpm3_del,
        "fisher_exact_p_ntrk1_vs_tpm3_retention": float(fisher_p),
        "humagne_spacers_total": int(len(hum)),
        "humagne_spacers_retained": int(hum["Retained_In_KM12_Fusion"].sum()),
    }
    return df, meta


def main() -> None:
    print("=== Pillar 1: Broad DepMap 24Q4 & PRISM 24Q2 NTRK1 Audit ===")

    # 1. sgRNA fusion-breakpoint audit
    sgrna_df, sgrna_meta = run_sgrna_breakpoint_audit()
    sgrna_df.to_csv(BASE_DIR / "depmap_ntrk1_sgrna_breakpoint_audit.csv", index=False)
    print(
        f"sgRNA Breakpoint Audit: Avana+KY NTRK1 retained={sgrna_meta['avana_ky_ntrk1_retained']}/"
        f"{sgrna_meta['avana_ky_ntrk1_used_total']} vs TPM3 retained="
        f"{sgrna_meta['avana_ky_tpm3_retained']}/{sgrna_meta['avana_ky_tpm3_used_total']} "
        f"(Fisher p={sgrna_meta['fisher_exact_p_ntrk1_vs_tpm3_retention']:.3e})"
    )

    # 2. Load DepMap 24Q4 multi-omics matrices
    models = pd.read_csv(CACHE_DIR / "Model.csv")
    ge = pd.read_csv(CACHE_DIR / "CRISPRGeneEffect.csv", index_col=0)
    expr = pd.read_csv(CACHE_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
    cn = pd.read_csv(CACHE_DIR / "OmicsAbsoluteCNGene.csv", index_col=0)
    fusions = pd.read_csv(CACHE_DIR / "OmicsFusionFiltered.csv")
    smap = pd.read_csv(CACHE_DIR / "CRISPRScreenMap.csv")

    # Resolve column names for curated gene panel
    def find_col(df: pd.DataFrame, sym: str) -> str | None:
        hits = [c for c in df.columns if c.startswith(f"{sym} ")]
        return hits[0] if hits else None

    ge_cols = {g: find_col(ge, g) for g in CURATED_GENES}
    ex_cols = {g: find_col(expr, g) for g in CURATED_GENES}
    cn_ntrk1 = find_col(cn, "NTRK1")

    # Identify all NTRK1/2/3 fusions
    ntrk_f = fusions[fusions["FusionName"].astype(str).str.contains(r"NTRK1|NTRK2|NTRK3", case=False, na=False)]
    fusion_map = ntrk_f.groupby("ModelID")["FusionName"].apply(lambda x: "; ".join(sorted(set(x)))).to_dict()
    screen_map = smap.groupby("ModelID")["ScreenID"].apply(lambda x: "; ".join(sorted(set(x)))).to_dict()

    # Load PRISM 24Q2
    for fn in ("Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv",
               "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv"):
        ensure_file(fn, FIGSHARE_URLS[fn])
    prism_mat = pd.read_csv(CACHE_DIR / "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0)

    # Master merged table across all DepMap models
    master = models[["ModelID", "PatientID", "CellLineName", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype", "Sex", "AgeCategory"]].copy()
    master["NTRK_Fusions"] = master["ModelID"].map(fusion_map).fillna("")
    master["CRISPR_Screens"] = master["ModelID"].map(screen_map).fillna("")
    for g in ["NTRK1", "NTRK2", "NTRK3", "TPM3", "GRB2", "SHC1", "PTPN11", "BCL2L1", "MYC", "KRAS", "CRBN", "VHL"]:
        if ge_cols.get(g):
            master[f"{g}_Chronos"] = master["ModelID"].map(ge[ge_cols[g]])
        if ex_cols.get(g):
            master[f"{g}_Expr"] = master["ModelID"].map(expr[ex_cols[g]])
    master["NTRK1_CN"] = master["ModelID"].map(cn[cn_ntrk1])

    # Add PRISM 24Q2 key TRK inhibitors to master
    for col_key, cid in [("PRISM_Larotrectinib", "BRD:BRD-K36574127-001-01-3"),
                         ("PRISM_Entrectinib", "BRD:BRD-K39009484-001-01-4"),
                         ("PRISM_Selitrectinib", "BRD:BRD-K00003441-001-01-9"),
                         ("PRISM_Repotrectinib", "BRD:BRD-K00003447-001-01-9")]:
        if cid in prism_mat.index:
            s = prism_mat.loc[cid]
            master[col_key] = master["ModelID"].map(s)

    # PatientID deduplication for CRISPR-screened cohort (prefer primary / lowest ModelID deterministically,
    # keeping KM12 and NCI-H1573 explicitly if a patient had multiple models)
    screened = master[master["NTRK1_Chronos"].notna()].copy()
    n_screened_raw = len(screened)
    screened["_prio"] = screened["ModelID"].apply(lambda m: 0 if m in {KM12_MODEL_ID, H1573_MODEL_ID} else 1)
    screened_dedup = (
        screened.sort_values(["_prio", "ModelID"])
        .drop_duplicates(subset=["PatientID"], keep="first")
        .drop(columns=["_prio"])
        .reset_index(drop=True)
    )
    n_screened_dedup = len(screened_dedup)
    n_lt_neg05 = int((screened_dedup["NTRK1_Chronos"] < -0.5).sum())
    print(f"Screened models: {n_screened_raw} raw -> {n_screened_dedup} PatientID-deduplicated; N(Chronos < -0.5) = {n_lt_neg05}")

    # Expression/CN correlations (PatientID-deduplicated)
    sub_ex = screened_dedup.dropna(subset=["NTRK1_Chronos", "NTRK1_Expr"])
    rho_ex, p_ex = stats.spearmanr(sub_ex["NTRK1_Expr"], sub_ex["NTRK1_Chronos"])
    sub_cn = screened_dedup.dropna(subset=["NTRK1_Chronos", "NTRK1_CN"])
    rho_cn, p_cn = stats.spearmanr(sub_cn["NTRK1_CN"], sub_cn["NTRK1_Chronos"])
    sub_cn_unex = sub_cn[sub_cn["NTRK1_Expr"] < 0.5]
    rho_cn_u, p_cn_u = stats.spearmanr(sub_cn_unex["NTRK1_CN"], sub_cn_unex["NTRK1_Chronos"])

    # Compare CN of top 10 most negative NTRK1 Chronos lines vs remaining lines (Mann-Whitney U, two-sided & one-sided)
    top10_neg = sub_cn.sort_values("NTRK1_Chronos").head(10)
    rest_neg = sub_cn.sort_values("NTRK1_Chronos").iloc[10:]
    mw_cn_stat, mw_cn_p_two = stats.mannwhitneyu(top10_neg["NTRK1_CN"], rest_neg["NTRK1_CN"], alternative="two-sided")
    _, mw_cn_p_gt = stats.mannwhitneyu(top10_neg["NTRK1_CN"], rest_neg["NTRK1_CN"], alternative="greater")

    # 3. Build curated models summary CSV (all NTRK fusion lines + top 15 NTRK1-expressing + top 12 most negative NTRK1 Chronos)
    sel_ids = set(ntrk_f["ModelID"].unique())
    sel_ids |= set(master.dropna(subset=["NTRK1_Expr"]).sort_values("NTRK1_Expr", ascending=False).head(15)["ModelID"])
    sel_ids |= set(screened_dedup.sort_values("NTRK1_Chronos").head(12)["ModelID"])
    sel_df = master[master["ModelID"].isin(sel_ids)].copy()

    def classify_model(r: pd.Series) -> str:
        if r["ModelID"] == KM12_MODEL_ID:
            return "Canonical_NTRK1_Fusion_FalseNeg"
        if r["ModelID"] == H1573_MODEL_ID:
            return "Sole_Chronos_Lt_Neg05_FalsePos"
        if r["NTRK_Fusions"]:
            return "Other_NTRK2_NTRK3_Fusion"
        if pd.notna(r["NTRK1_Chronos"]) and r["NTRK1_Chronos"] < -0.28 and (pd.isna(r["NTRK1_Expr"]) or r["NTRK1_Expr"] < 0.5):
            return "Unexpressed_Top_Negative_Chronos"
        if pd.notna(r["NTRK1_Expr"]) and r["NTRK1_Expr"] >= 4.5:
            return "High_Expr_WT_NTRK1_NonEssential"
        return "Reference_Model"

    sel_df["Model_Category"] = sel_df.apply(classify_model, axis=1)
    keep_cols = [
        "ModelID", "PatientID", "CellLineName", "OncotreeLineage", "OncotreePrimaryDisease",
        "Model_Category", "NTRK_Fusions", "CRISPR_Screens",
        "NTRK1_Chronos", "TPM3_Chronos", "NTRK1_Expr", "NTRK1_CN",
        "GRB2_Chronos", "SHC1_Chronos", "PTPN11_Chronos", "BCL2L1_Chronos", "MYC_Chronos",
        "CRBN_Expr", "VHL_Expr", "CRBN_Chronos", "VHL_Chronos",
        "PRISM_Larotrectinib", "PRISM_Entrectinib", "PRISM_Selitrectinib", "PRISM_Repotrectinib",
    ]
    sel_df = sel_df[keep_cols].sort_values(["Model_Category", "NTRK1_Chronos"], na_position="last")
    for c in keep_cols[8:]:
        sel_df[c] = sel_df[c].apply(lambda x: clean_zero(x, 4))
    sel_df.to_csv(BASE_DIR / "depmap_ntrk1_models_summary.csv", index=False)

    # 4. Curated 27-gene co-dependency & KM12 vs Bowel CRC enrichment audit (PatientID-deduplicated)
    bowel_dedup = screened_dedup[screened_dedup["OncotreeLineage"] == "Bowel"].copy()
    n_bowel = len(bowel_dedup)
    codep_rows: list[dict[str, Any]] = []
    p_chronos_list, p_expr_list = [], []

    for g in CURATED_GENES:
        gcol = ge_cols.get(g)
        ecol = ex_cols.get(g)
        if not gcol:
            continue
        vals_all = screened_dedup["ModelID"].map(ge[gcol])
        vals_ntrk1_c = screened_dedup["NTRK1_Chronos"]
        vals_ntrk1_e = screened_dedup["NTRK1_Expr"]

        m1 = vals_all.notna() & vals_ntrk1_c.notna()
        r_c, p_c = stats.spearmanr(vals_ntrk1_c[m1], vals_all[m1]) if m1.sum() > 5 else (np.nan, np.nan)
        m2 = vals_all.notna() & vals_ntrk1_e.notna()
        r_e, p_e = stats.spearmanr(vals_ntrk1_e[m2], vals_all[m2]) if m2.sum() > 5 else (np.nan, np.nan)

        km12_val = ge.loc[KM12_MODEL_ID, gcol] if KM12_MODEL_ID in ge.index else np.nan
        h1573_val = ge.loc[H1573_MODEL_ID, gcol] if H1573_MODEL_ID in ge.index else np.nan
        bowel_vals = bowel_dedup["ModelID"].map(ge[gcol]).dropna()
        bowel_med = float(bowel_vals.median())
        bowel_q25 = float(bowel_vals.quantile(0.25))
        bowel_q75 = float(bowel_vals.quantile(0.75))
        bowel_mean = float(bowel_vals.mean())
        bowel_sd = float(bowel_vals.std(ddof=1))
        km12_z = (float(km12_val) - bowel_mean) / bowel_sd if pd.notna(km12_val) and bowel_sd > 0 else np.nan
        km12_rank = int((bowel_vals < km12_val).sum()) + 1 if pd.notna(km12_val) else -1
        km12_ex = float(expr.loc[KM12_MODEL_ID, ecol]) if (ecol and KM12_MODEL_ID in expr.index) else np.nan

        codep_rows.append({
            "Gene": g,
            "KM12_Chronos": clean_zero(km12_val, 4),
            "KM12_Expr_Log2TPM1": clean_zero(km12_ex, 4),
            "NCI_H1573_Chronos": clean_zero(h1573_val, 4),
            "Bowel_CRC_N": int(len(bowel_vals)),
            "Bowel_CRC_Median": clean_zero(bowel_med, 4),
            "Bowel_CRC_IQR": f"{bowel_q25:.3f} to {bowel_q75:.3f}",
            "KM12_Bowel_ZScore": clean_zero(km12_z, 3),
            "KM12_Bowel_Rank": km12_rank,
            "PanCancer_N": int(m1.sum()),
            "Spearman_vs_NTRK1_Chronos": clean_zero(r_c, 4),
            "P_vs_NTRK1_Chronos": float(p_c) if pd.notna(p_c) else np.nan,
            "Spearman_vs_NTRK1_Expr": clean_zero(r_e, 4),
            "P_vs_NTRK1_Expr": float(p_e) if pd.notna(p_e) else np.nan,
        })
        p_chronos_list.append(p_c)
        p_expr_list.append(p_e)

    codep_df = pd.DataFrame(codep_rows)
    # Exclude NTRK1 self-correlation from BH-FDR adjustment for NTRK1_Chronos
    mask_nonself = codep_df["Gene"] != "NTRK1"
    q_c = np.full(len(codep_df), np.nan)
    valid_c = mask_nonself & codep_df["P_vs_NTRK1_Chronos"].notna()
    q_c[valid_c] = multipletests(codep_df.loc[valid_c, "P_vs_NTRK1_Chronos"], method="fdr_bh")[1]
    codep_df["FDR_q_vs_NTRK1_Chronos"] = q_c

    q_e = np.full(len(codep_df), np.nan)
    valid_e = codep_df["P_vs_NTRK1_Expr"].notna()
    q_e[valid_e] = multipletests(codep_df.loc[valid_e, "P_vs_NTRK1_Expr"], method="fdr_bh")[1]
    codep_df["FDR_q_vs_NTRK1_Expr"] = q_e
    codep_df = codep_df.sort_values("KM12_Chronos").reset_index(drop=True)
    codep_df.to_csv(BASE_DIR / "depmap_ntrk1_codependencies.csv", index=False)

    # 5. PRISM 24Q2 Drug Sensitivity Audit (PatientID-deduplicated)
    # Map each PRISM ModelID to PatientID for deduplication
    mid_to_pid = dict(zip(models["ModelID"], models["PatientID"]))
    mid_to_name = dict(zip(models["ModelID"], models["CellLineName"]))
    alk_ex_col = find_col(expr, "ALK")

    prism_rows: list[dict[str, Any]] = []
    for dname, cid, dclass in PRISM_TRK_PANEL:
        if cid not in prism_mat.index:
            continue
        s = prism_mat.loc[cid].dropna()
        tmp = pd.DataFrame({"ModelID": s.index, "LFC": s.values})
        tmp["PatientID"] = tmp["ModelID"].map(mid_to_pid)
        tmp = tmp.dropna(subset=["PatientID"]).sort_values("ModelID").drop_duplicates("PatientID", keep="first")
        tmp["NTRK1_Chronos"] = tmp["ModelID"].map(ge[ge_cols["NTRK1"]])
        tmp["NTRK1_Expr"] = tmp["ModelID"].map(expr[ex_cols["NTRK1"]])
        tmp["NTRK1_CN"] = tmp["ModelID"].map(cn[cn_ntrk1])
        tmp["ALK_Expr"] = tmp["ModelID"].map(expr[alk_ex_col]) if alk_ex_col else np.nan

        n_lines = len(tmp)
        mean_lfc = float(tmp["LFC"].mean())
        sd_lfc = float(tmp["LFC"].std(ddof=1))
        med_lfc = float(tmp["LFC"].median())
        q25_lfc = float(tmp["LFC"].quantile(0.25))
        q75_lfc = float(tmp["LFC"].quantile(0.75))

        h1573_lfc = float(s.get(H1573_MODEL_ID, np.nan))
        h1573_z = (h1573_lfc - mean_lfc) / sd_lfc if pd.notna(h1573_lfc) and sd_lfc > 0 else np.nan
        top_hit_mid = str(tmp.sort_values("LFC").iloc[0]["ModelID"])
        top_hit_lfc = float(tmp.sort_values("LFC").iloc[0]["LFC"])
        top_hit_z = (top_hit_lfc - mean_lfc) / sd_lfc if sd_lfc > 0 else np.nan

        mc = tmp.dropna(subset=["NTRK1_Chronos"])
        rc, pc = stats.spearmanr(mc["LFC"], mc["NTRK1_Chronos"])
        me = tmp.dropna(subset=["NTRK1_Expr"])
        re_, pe = stats.spearmanr(me["LFC"], me["NTRK1_Expr"])
        ma = tmp.dropna(subset=["ALK_Expr"])
        ra, pa = stats.spearmanr(ma["LFC"], ma["ALK_Expr"])

        prism_rows.append({
            "Drug_Name": dname,
            "PRISM_ID": cid,
            "Pharmacology_Class": dclass,
            "Screened_Unique_Patients": n_lines,
            "KM12_Screened_In_PRISM": bool(KM12_MODEL_ID in s.index),
            "PanCancer_Mean_LFC": clean_zero(mean_lfc, 4),
            "PanCancer_SD_LFC": clean_zero(sd_lfc, 4),
            "PanCancer_Median_LFC": clean_zero(med_lfc, 4),
            "PanCancer_IQR_LFC": f"{q25_lfc:.3f} to {q75_lfc:.3f}",
            "NCI_H1573_LFC": clean_zero(h1573_lfc, 4),
            "NCI_H1573_ZScore": clean_zero(h1573_z, 3),
            "Most_Sensitive_Line": mid_to_name.get(top_hit_mid, top_hit_mid),
            "Most_Sensitive_LFC": clean_zero(top_hit_lfc, 4),
            "Most_Sensitive_ZScore": clean_zero(top_hit_z, 3),
            "Spearman_LFC_vs_NTRK1_Chronos": clean_zero(rc, 4),
            "P_vs_NTRK1_Chronos": float(pc),
            "Spearman_LFC_vs_NTRK1_Expr": clean_zero(re_, 4),
            "P_vs_NTRK1_Expr": float(pe),
            "Spearman_LFC_vs_ALK_Expr": clean_zero(ra, 4),
            "P_vs_ALK_Expr": float(pa),
        })

    prism_df = pd.DataFrame(prism_rows)
    prism_df["FDR_q_vs_NTRK1_Chronos"] = multipletests(prism_df["P_vs_NTRK1_Chronos"], method="fdr_bh")[1]
    prism_df["FDR_q_vs_NTRK1_Expr"] = multipletests(prism_df["P_vs_NTRK1_Expr"], method="fdr_bh")[1]
    prism_df.to_csv(BASE_DIR / "depmap_ntrk1_prism_drug_audit.csv", index=False)

    # 6. Lineage summary (PatientID-deduplicated) including CRBN & VHL expression for PROTAC tractability
    lin_rows: list[dict[str, Any]] = []
    for lin, grp in screened_dedup.groupby("OncotreeLineage"):
        if pd.isna(lin) or len(grp) < 5:
            continue
        lin_rows.append({
            "OncotreeLineage": lin,
            "Unique_Patients_Screened": int(len(grp)),
            "NTRK1_Chronos_Median": clean_zero(grp["NTRK1_Chronos"].median(), 4),
            "NTRK1_Chronos_Min": clean_zero(grp["NTRK1_Chronos"].min(), 4),
            "NTRK1_Chronos_Lt_Neg05": int((grp["NTRK1_Chronos"] < -0.5).sum()),
            "NTRK1_Expr_Median": clean_zero(grp["NTRK1_Expr"].median(), 4),
            "NTRK1_Expr_Max": clean_zero(grp["NTRK1_Expr"].max(), 4),
            "N_Models_Expr_Ge_3": int((grp["NTRK1_Expr"] >= 3.0).sum()),
            "NTRK1_CN_Median": clean_zero(grp["NTRK1_CN"].median(), 2),
            "CRBN_Expr_Median": clean_zero(grp["CRBN_Expr"].median(), 4),
            "VHL_Expr_Median": clean_zero(grp["VHL_Expr"].median(), 4),
            "CRBN_Chronos_Median": clean_zero(grp["CRBN_Chronos"].median(), 4),
            "VHL_Chronos_Median": clean_zero(grp["VHL_Chronos"].median(), 4),
        })
    lin_df = pd.DataFrame(lin_rows).sort_values("Unique_Patients_Screened", ascending=False).reset_index(drop=True)
    lin_df.to_csv(BASE_DIR / "depmap_ntrk1_lineage_summary.csv", index=False)

    # Save metadata summary
    meta_out = {
        "sgrna_breakpoint_audit": sgrna_meta,
        "depmap_24q4_screened_raw": n_screened_raw,
        "depmap_24q4_screened_dedup_patients": n_screened_dedup,
        "depmap_24q4_ntrk1_essential_lt_neg05": n_lt_neg05,
        "bowel_crc_dedup_n": n_bowel,
        "km12_ntrk1_chronos_24q4": clean_zero(ge.loc[KM12_MODEL_ID, ge_cols["NTRK1"]], 4),
        "km12_tpm3_chronos_24q4": clean_zero(ge.loc[KM12_MODEL_ID, ge_cols["TPM3"]], 4),
        "km12_ntrk1_expr_24q4": clean_zero(expr.loc[KM12_MODEL_ID, ex_cols["NTRK1"]], 4),
        "nci_h1573_ntrk1_chronos_24q4": clean_zero(ge.loc[H1573_MODEL_ID, ge_cols["NTRK1"]], 4),
        "nci_h1573_ntrk1_expr_24q4": clean_zero(expr.loc[H1573_MODEL_ID, ex_cols["NTRK1"]], 4),
        "nci_h1573_ntrk1_cn_24q4": clean_zero(cn.loc[H1573_MODEL_ID, cn_ntrk1], 2),
        "spearman_ntrk1_expr_vs_chronos": {"n": int(len(sub_ex)), "rho": clean_zero(rho_ex, 4), "p": float(p_ex)},
        "spearman_ntrk1_cn_vs_chronos": {"n": int(len(sub_cn)), "rho": clean_zero(rho_cn, 4), "p": float(p_cn)},
        "spearman_ntrk1_cn_vs_chronos_unexpr": {"n": int(len(sub_cn_unex)), "rho": clean_zero(rho_cn_u, 4), "p": float(p_cn_u)},
        "top10_neg_chronos_cn_vs_rest": {
            "top10_median_cn": clean_zero(top10_neg["NTRK1_CN"].median(), 2),
            "rest_median_cn": clean_zero(rest_neg["NTRK1_CN"].median(), 2),
            "mann_whitney_p_two_sided": float(mw_cn_p_two),
            "mann_whitney_p_greater": float(mw_cn_p_gt),
        },
    }
    (CACHE_DIR / "depmap_ntrk1_meta.json").write_text(json.dumps(meta_out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(meta_out, indent=2))
    print("\n=== Top 10 KM12 Co-Dependencies vs Bowel CRC ===")
    print(codep_df[["Gene", "KM12_Chronos", "Bowel_CRC_Median", "KM12_Bowel_ZScore", "KM12_Bowel_Rank", "Bowel_CRC_N"]].head(12).to_string(index=False))
    print("\n=== PRISM 24Q2 TRK Inhibitor Summary ===")
    print(prism_df[["Drug_Name", "Screened_Unique_Patients", "PanCancer_Mean_LFC", "PanCancer_SD_LFC", "NCI_H1573_LFC", "NCI_H1573_ZScore", "Spearman_LFC_vs_NTRK1_Chronos", "FDR_q_vs_NTRK1_Chronos"]].to_string(index=False))


if __name__ == "__main__":
    main()
