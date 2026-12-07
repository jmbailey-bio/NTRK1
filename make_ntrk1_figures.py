#!/usr/bin/env python3
"""Generate 5 Publication-Grade 300-DPI Figures for the NTRK1 (TRKA) Translational Pharmacology Preprint.

Strictly reads ONLY tracked CSV files (zero local cache reads) for 100% standalone offline reproducibility:
  - Figure 1 (fig1_ntrk1_depmap_blindspot.png): Pillar 1 Broad DepMap 24Q4 & PRISM 24Q2 Audit
  - Figure 2 (fig2_ntrk1_geo_cellgemma.png):    Pillar 2 6-Cohort Human GEO RNA-Seq & CellGemma Calibration
  - Figure 3 (fig3_ntrk1_faers_pharmacovigilance.png): Pillar 3 27Q FDA FAERS & Pediatric/Active-Comparator Forensics
  - Figure 4 (fig4_ntrk1_structure_sasa.png):   Pillar 4 17-Structure TRKA/TRKB/TRKC Atomic Atlas & Crystal-Packing SASA
  - Figure 5 (fig5_ntrk1_protac_cnsmpo.png):    Pillar 5 Wager CNS-MPO / BBB-Exclusion Paradox & RDKit 2D PROTAC Blueprints

Every figure label is sized for >= 5.8 pt legibility when rendered at full content width (~7.58 in) in the PDF.
RDKit chemical drawings use rdCoordGen + PCA horizontal alignment + dark high-contrast heteroatom palette.
"""

from __future__ import annotations

import io
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdCoordGen
from rdkit.Chem.Draw import rdMolDraw2D

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.4,
    "xtick.labelsize": 7.7,
    "ytick.labelsize": 7.7,
    "legend.fontsize": 7.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

C_BLUE = "#1d4ed8"
C_RED = "#dc2626"
C_TEAL = "#0f766e"
C_AMBER = "#d97706"
C_PURPLE = "#7c3aed"
C_SLATE = "#475569"


def panel_label(ax: plt.Axes, letter: str, x: float = -0.10, y: float = 1.08) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=11.5, fontweight="bold", color="#0f172a", va="bottom", ha="left")


def fmt_signed_zero(v: float, nd: int = 1) -> str:
    if abs(v) < 0.5 * (10 ** (-nd)):
        return f"0.{'0' * nd}"
    return f"{v:+.{nd}f}"


# ===========================================================================
# FIGURE 1: DepMap 24Q4 Fusion-Breakpoint Blindspot & PRISM 24Q2 Selectivity
# ===========================================================================
def make_fig1() -> None:
    sgrna = pd.read_csv(BASE_DIR / "depmap_ntrk1_sgrna_breakpoint_audit.csv")
    codep = pd.read_csv(BASE_DIR / "depmap_ntrk1_codependencies.csv")
    prism = pd.read_csv(BASE_DIR / "depmap_ntrk1_prism_drug_audit.csv")

    fig = plt.figure(figsize=(10.8, 6.3), dpi=300)
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.12, 1.15], width_ratios=[1.10, 1.0], hspace=0.48, wspace=0.34)

    # --- Panel A: Genomic exon/sgRNA breakpoint map ---
    axA = fig.add_subplot(gs[0, :])
    panel_label(axA, "A", x=-0.04, y=1.08)

    # NTRK1 exons (1-17) at y = 1.15
    axA.axhline(1.15, color="#94a3b8", lw=2.0, zorder=1)
    for ex in range(1, 18):
        x0 = (ex - 1) * 0.56
        retained = ex >= 10
        col = C_BLUE if retained else "#fca5a5"
        ec = "#1e3a8a" if retained else "#b91c1c"
        rect = mpatches.FancyBboxPatch((x0, 0.99), 0.42, 0.32, boxstyle="round,pad=0.02", facecolor=col, edgecolor=ec, lw=0.9, zorder=2)
        axA.add_patch(rect)
        axA.text(x0 + 0.21, 1.15, str(ex), ha="center", va="center", fontsize=7.4, fontweight="bold",
                 color="white" if retained else "#7f1d1d", zorder=3)

    bp_x = 9 * 0.56 - 0.07
    axA.plot([bp_x, bp_x], [0.76, 1.66], color=C_RED, ls="--", lw=1.6, zorder=4)
    axA.text(0.0, 1.54, "NTRK1 Ex1–9 ECD DELETED (9/9 Avana+KY guides map here)",
             fontsize=7.6, fontweight="bold", color="#991b1b", va="center", ha="left")
    axA.text(bp_x + 0.10, 1.54, "KM12 Breakpoint chr1:156,874,571 (+): Ex10–17 Kinase RETAINED (0/9 Avana/KY guides)",
             fontsize=7.6, fontweight="bold", color=C_RED, va="center", ha="left")

    ntrk_g = sgrna[sgrna["Gene"] == "NTRK1"]
    ex_x_offsets: dict[int, int] = {}
    for _, r in ntrk_g.iterrows():
        ex_num = int(str(r["Mapped_Exon"]).split()[1])
        cnt = ex_x_offsets.get(ex_num, 0)
        ex_x_offsets[ex_num] = cnt + 1
        gx = (ex_num - 1) * 0.56 + 0.06 + cnt * 0.085
        lib = str(r["Library"])
        mk, mc = ("v", "#dc2626") if lib == "Avana" else (("s", "#ea580c") if lib == "KY" else ("D", "#0f766e"))
        axA.scatter([gx], [0.85], marker=mk, s=34, color=mc, edgecolor="black", lw=0.5, zorder=5)

    # TPM3 exons (1-10) at y = 0.22
    axA.axhline(0.22, color="#94a3b8", lw=2.0, zorder=1)
    for ex in range(1, 11):
        x0 = (ex - 1) * 0.56
        retained = ex <= 8
        col = C_TEAL if retained else "#cbd5e1"
        ec = "#115e59" if retained else "#64748b"
        rect = mpatches.FancyBboxPatch((x0, 0.07), 0.42, 0.30, boxstyle="round,pad=0.02", facecolor=col, edgecolor=ec, lw=0.9, zorder=2)
        axA.add_patch(rect)
        axA.text(x0 + 0.21, 0.22, str(ex), ha="center", va="center", fontsize=7.4, fontweight="bold",
                 color="white" if retained else "#334155", zorder=3)

    # Plot TPM3 used guides underneath TPM3 exons
    tpm_g = sgrna[(sgrna["Gene"] == "TPM3") & (sgrna["Used_By_Chronos"])]
    t_off: dict[int, int] = {}
    for _, r in tpm_g.iterrows():
        ex_str = str(r["Mapped_Exon"])
        ex_num = int(ex_str.split()[1]) if ex_str.startswith("Exon ") else 5
        cnt = t_off.get(ex_num, 0)
        t_off[ex_num] = cnt + 1
        gx = (ex_num - 1) * 0.56 + 0.06 + cnt * 0.09
        mk, mc = ("v", "#dc2626") if r["Library"] == "Avana" else ("s", "#ea580c")
        axA.scatter([gx], [-0.07], marker=mk, s=32, color=mc, edgecolor="black", lw=0.5, zorder=5)

    bp_tpm = 8 * 0.56 - 0.07
    axA.plot([bp_tpm, bp_tpm], [-0.14, 0.52], color=C_TEAL, ls="--", lw=1.6, zorder=4)
    axA.text(5.72, 0.22,
             "TPM3 5' Positive Control (chr1:154,170,400 −)\n"
             "9/9 (100%) Avana+KY guides RETAINED (Ex1–6)\n"
             "KM12 Chronos = −0.905 (#1/61 Bowel) | Fisher p = 4.11 × 10⁻⁵",
             fontsize=7.3, fontweight="bold", color="#0f766e", va="center", ha="left",
             bbox=dict(boxstyle="round,pad=0.28", fc="#f0fdfa", ec=C_TEAL, lw=0.8))

    h_av = plt.Line2D([0], [0], marker="v", color="w", markerfacecolor="#dc2626", markeredgecolor="black", markersize=6.2, label="Avana sgRNA (NTRK1: 0/4 retained; TPM3: 3/3)")
    h_ky = plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#ea580c", markeredgecolor="black", markersize=5.8, label="KY sgRNA (NTRK1: 0/5 retained; TPM3: 6/6)")
    h_hm = plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#0f766e", markeredgecolor="black", markersize=5.8, label="Humagne spacer (1/4 retained: Ex13)")
    axA.legend(handles=[h_av, h_ky, h_hm], loc="lower center", bbox_to_anchor=(0.5, -0.24),
               frameon=True, framealpha=0.95, ncol=3, fontsize=7.0)

    axA.set_xlim(-0.25, 9.75)
    axA.set_ylim(-0.22, 1.72)
    axA.set_yticks([0.22, 1.15])
    axA.set_yticklabels(["TPM3\n(5' Partner)", "NTRK1\n(3' Kinase)"], fontweight="bold")
    axA.set_xticks([])
    axA.spines["bottom"].set_visible(False)
    axA.set_title("Single-Nucleotide Fusion-Breakpoint sgRNA Audit in KM12 (TPM3–NTRK1) — Broad DepMap 24Q4", pad=6)

    # --- Panel B: KM12 vs Bowel CRC Downstream Signaling & E3 Ligase Co-Dependencies ---
    axB = fig.add_subplot(gs[1, 0])
    panel_label(axB, "B", x=-0.14, y=1.08)

    focus_genes = ["GRB2", "MYC", "TPM3", "BCL2L1", "SHC1", "PTPN11", "KRAS", "VHL", "NTRK1", "CRBN"]
    sub_cd = codep[codep["Gene"].isin(focus_genes)].copy()
    sub_cd["Gene"] = pd.Categorical(sub_cd["Gene"], categories=focus_genes, ordered=True)
    sub_cd = sub_cd.sort_values("Gene")

    y = np.arange(len(sub_cd))
    h = 0.36
    km_vals = sub_cd["KM12_Chronos"].to_numpy()
    bw_vals = sub_cd["Bowel_CRC_Median"].to_numpy()
    bar_cols = [C_RED if g == "NTRK1" else (C_TEAL if g == "TPM3" else C_BLUE) for g in sub_cd["Gene"]]

    axB.barh(y - h / 2, km_vals, height=h, color=bar_cols, edgecolor="black", lw=0.5, label="KM12 (TPM3–NTRK1)")
    axB.barh(y + h / 2, bw_vals, height=h, color="#cbd5e1", edgecolor="#475569", lw=0.5, label="Bowel CRC Median (n=61)")
    axB.axvline(-0.5, color="#64748b", ls=":", lw=1.1)
    axB.axvline(0.0, color="#0f172a", lw=0.8)

    for idx, (_, r) in enumerate(sub_cd.iterrows()):
        g = r["Gene"]
        kv = r["KM12_Chronos"]
        if g == "GRB2":
            axB.text(kv + 0.08, idx - h / 2, f"Z={r['KM12_Bowel_ZScore']:+.2f} (#1/61)", va="center", ha="left", fontsize=6.9, fontweight="bold", color="white")
        elif g in ("TPM3", "SHC1"):
            axB.text(kv - 0.06, idx - h / 2, f"Z={r['KM12_Bowel_ZScore']:+.2f} (#{int(r['KM12_Bowel_Rank'])}/61)", va="center", ha="right", fontsize=6.9, fontweight="bold", color="#0f172a")
        elif g == "NTRK1":
            axB.text(0.06, idx - h / 2, "False Neg (−0.14)", va="center", ha="left", fontsize=6.9, fontweight="bold", color=C_RED)

    axB.set_yticks(y)
    axB.set_yticklabels(sub_cd["Gene"], fontweight="bold")
    axB.invert_yaxis()
    axB.set_xlim(-2.85, 0.92)
    axB.set_xlabel("DepMap 24Q4 Chronos Gene Effect")
    axB.set_title("KM12 Signaling Addiction vs. NTRK1 False Negative", pad=6)
    axB.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=7.1)

    # --- Panel C: PRISM 24Q2 Chemical Selectivity & NCI-H1573 False-Positive Audit ---
    axC = fig.add_subplot(gs[1, 1])
    panel_label(axC, "C", x=-0.16, y=1.08)

    keep_drugs = ["LOXO-101 (Larotrectinib)", "Entrectinib", "Selitrectinib", "Altiratinib", "Regorafenib", "Sitravatinib", "GW-441756", "Repotrectinib", "Lestaurtinib"]
    p_sub = prism[prism["Drug_Name"].isin(keep_drugs)].copy()
    p_sub["Drug_Name"] = pd.Categorical(p_sub["Drug_Name"], categories=keep_drugs, ordered=True)
    p_sub = p_sub.sort_values("Drug_Name")
    short_names = [d.replace("LOXO-101 (Larotrectinib)", "Larotrectinib") for d in p_sub["Drug_Name"]]

    yp = np.arange(len(p_sub))
    means = p_sub["PanCancer_Mean_LFC"].to_numpy()
    sds = p_sub["PanCancer_SD_LFC"].to_numpy()
    h1573 = p_sub["NCI_H1573_LFC"].to_numpy()

    axC.errorbar(means, yp, xerr=sds, fmt="o", color=C_SLATE, ecolor="#94a3b8", elinewidth=1.4, capsize=3, markersize=5.0, label="Pan-Cancer Mean ± SD (n=466–868)")
    axC.scatter(h1573, yp, marker="D", s=44, color=C_RED, edgecolor="black", lw=0.6, zorder=5, label="NCI-H1573 (Sole <−0.5; KRAS G12A)")
    axC.axvline(0.0, color="#0f172a", lw=0.8)

    axC.annotate("Clean selectivity\n(H1573 Z = −0.23)", xy=(h1573[0], 0), xytext=(-2.65, 2.35),
                 fontsize=6.9, color=C_BLUE, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.9))
    axC.annotate("2.5 µM multi-kinase\nactivity (H1573 Z = +0.77)", xy=(means[7], 7), xytext=(-5.25, 5.15),
                 fontsize=6.9, color=C_AMBER, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_AMBER, lw=0.9))

    axC.set_yticks(yp)
    axC.set_yticklabels(short_names, fontweight="bold")
    axC.invert_yaxis()
    axC.set_xlim(-5.45, 1.35)
    axC.set_xlabel("PRISM 24Q2 Viability Log₂ Fold-Change (2.5 µM)")
    axC.set_title("PRISM 24Q2 Selectivity & NCI-H1573 Resistance", pad=6)
    axC.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=6.7)

    fig.savefig(FIG_DIR / "fig1_ntrk1_depmap_blindspot.png", dpi=300, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print("Saved figures/fig1_ntrk1_depmap_blindspot.png")


# ===========================================================================
# FIGURE 2: 6-Cohort Human GEO Bulk RNA-Seq & CellGemma Calibration
# ===========================================================================
def make_fig2() -> None:
    geo_sum = pd.read_csv(BASE_DIR / "geo_ntrk1_rnaseq_summary.csv")
    hyg = pd.read_csv(BASE_DIR / "cellgemma_ntrk1_token_hygiene.csv")
    conc = pd.read_csv(BASE_DIR / "cellgemma_ntrk1_concordance_audit.csv")

    fig = plt.figure(figsize=(11.0, 5.9), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.28, 1.0], height_ratios=[1.0, 1.05], hspace=0.52, wspace=0.35)

    # --- Panel A: Multi-Cohort Pathway Log2FC Heatmap ---
    axA = fig.add_subplot(gs[:, 0])
    panel_label(axA, "A", x=-0.16, y=1.04)

    cohorts = [
        ("GSE295544_IMR32_TRKA_Agonist", "GSE295544\nIMR32\nAgonist"),
        ("GSE141636_NB_EntrectinibRes",  "GSE141636\nNB Xeno\nEntr-Res"),
        ("GSE186207_TRKfus_Laro",        "GSE186207\nU87MG Fus\n+Laro"),
        ("GSE132439_TPM3NTRK1_KRASRes",  "GSE132439\nTPM3-N1\nKRAS Res"),
        ("GSE221028_SHSY5Y_NTRK1_OE",    "GSE221028\nSH-SY5Y\nNTRK1 OE"),
        ("GSE311046_ILC2_TRKApos",       "GSE311046\nILC2\nTRKA+"),
    ]
    genes = [
        "NTRK1", "NTRK2", "NGFR", "SPRY4", "ETV4", "ETV5", "SPRY2", "DUSP6", "EGR1", "DUSP4",
        "MYC", "EGFR", "MET", "IGF1R", "CDKN1A", "GDF15", "MAP2K1", "MAPK1", "CRBN", "VHL",
    ]
    c_ids = [c[0] for c in cohorts]
    c_lbls = [c[1] for c in cohorts]

    mat = np.full((len(genes), len(c_ids)), np.nan)
    qmat = np.full((len(genes), len(c_ids)), np.nan)
    for j, cid in enumerate(c_ids):
        sub = geo_sum[geo_sum["Cohort_ID"] == cid].set_index("Gene")
        for i, g in enumerate(genes):
            if g in sub.index:
                mat[i, j] = sub.loc[g, "Log2FC"]
                qmat[i, j] = sub.loc[g, "FDR_q"]

    norm = mcolors.TwoSlopeNorm(vmin=-2.5, vcenter=0.0, vmax=4.5)
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#f1f5f9")
    im = axA.imshow(mat, cmap=cmap, norm=norm, aspect="auto")

    for i in range(len(genes)):
        for j in range(len(c_ids)):
            v = mat[i, j]
            q = qmat[i, j]
            if np.isnan(v):
                axA.text(j, i, "—", ha="center", va="center", fontsize=6.7, color="#94a3b8")
            else:
                star = "†" if (pd.notna(q) and q < 0.05) else ""
                txt_col = "white" if (v > 2.2 or v < -1.35) else "#0f172a"
                axA.text(j, i, f"{fmt_signed_zero(v, 1)}{star}", ha="center", va="center", fontsize=6.7,
                         fontweight="bold" if star else "normal", color=txt_col)

    axA.set_xticks(np.arange(len(c_lbls)))
    axA.set_xticklabels(c_lbls, fontsize=6.9, fontweight="bold")
    axA.set_yticks(np.arange(len(genes)))
    axA.set_yticklabels(genes, fontsize=7.5, fontweight="bold")
    axA.set_title("6-Cohort Human Bulk RNA-Seq Log₂FC († BH-FDR q < 0.05)", pad=10)
    cbar = fig.colorbar(im, ax=axA, fraction=0.036, pad=0.025)
    cbar.set_label("Empirical Log₂ Fold-Change", fontsize=7.8)
    cbar.ax.tick_params(labelsize=7.2)

    # --- Panel B: CellGemma Token Bias ---
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B", x=-0.16, y=1.10)

    run_order = ["larotrectinib", "entrectinib", "repotrectinib", "NTRK1 CRISPR KO", "TRKA PROTAC degrader"]
    short_runs = ["Larotrectinib", "Entrectinib*", "Repotrectinib", "NTRK1 KO", "TRKA PROTAC"]
    hyg_o = hyg.set_index("CellGemma_Run").loc[run_order]

    x = np.arange(len(run_order))
    w = 0.36
    ribo_pct = hyg_o["Ribo_Top50_Up_Pct"].to_numpy()
    echo_pct = 100.0 * hyg_o["Prompt_Echo_In_Top20_Down"].to_numpy() / 20.0

    b1 = axB.bar(x - w / 2, ribo_pct, width=w, color=C_RED, edgecolor="black", lw=0.5, label="Top-50 Up: Ribosomal/EEF %")
    b2 = axB.bar(x + w / 2, echo_pct, width=w, color=C_AMBER, edgecolor="black", lw=0.5, label="Top-20 Down: Prompt-Echo %")
    for rect in list(b1) + list(b2):
        h_v = rect.get_height()
        axB.text(rect.get_x() + rect.get_width() / 2, h_v + 2.2, f"{h_v:.0f}%", ha="center", va="bottom", fontsize=6.8, fontweight="bold")

    axB.set_xticks(x)
    axB.set_xticklabels(short_runs, fontsize=7.2, fontweight="bold", rotation=12, ha="right")
    axB.set_ylim(0, 130)
    axB.set_yticks([0, 25, 50, 75, 100])
    axB.set_ylabel("Artifact Fraction (%)")
    axB.set_title("CellGemma Token Bias (*Entr: 3 Malformed)", pad=8)
    axB.legend(loc="upper center", frameon=True, framealpha=0.95, fontsize=6.7, ncol=2)

    # --- Panel C: Empirical Sign-Concordance ---
    axC = fig.add_subplot(gs[1, 1])
    panel_label(axC, "C", x=-0.16, y=1.10)

    c_186_all = conc[(conc["GEO_Cohort"] == "GSE186207_TRKfus_Laro") & (conc["Sensitivity_Filter"] == "All_Genes")].set_index("CellGemma_Run").loc[run_order]
    c_186_cln = conc[(conc["GEO_Cohort"] == "GSE186207_TRKfus_Laro") & (conc["Sensitivity_Filter"] == "No_Ribo_No_Prompt")].set_index("CellGemma_Run").loc[run_order]
    c_141_cln = conc[(conc["GEO_Cohort"] == "GSE141636_NB_EntrectinibRes") & (conc["Sensitivity_Filter"] == "No_Ribo_No_Prompt")].set_index("CellGemma_Run").loc[run_order]

    w3 = 0.25
    axC.bar(x - w3, c_186_all["Concordance_Pct"], width=w3, color="#93c5fd", edgecolor="#1e40af", lw=0.5, label="GSE186207 (All DEGs)")
    axC.bar(x, c_186_cln["Concordance_Pct"], width=w3, color=C_BLUE, edgecolor="black", lw=0.5, label="GSE186207 (Clean)")
    axC.bar(x + w3, c_141_cln["Concordance_Pct"], width=w3, color=C_TEAL, edgecolor="black", lw=0.5, label="GSE141636 Entr-Res (Clean)")
    axC.axhline(50.0, color=C_RED, ls="--", lw=1.1, label="50% Chance")

    for idx_r, rname in enumerate(run_order):
        for off, df_c in [(-w3, c_186_all), (0.0, c_186_cln), (w3, c_141_cln)]:
            q = df_c.loc[rname, "Fisher_FDR_q"]
            val = df_c.loc[rname, "Concordance_Pct"]
            if pd.notna(q) and q < 0.05 and val > 50:
                axC.text(idx_r + off, val + 1.5, "★", ha="center", va="bottom", fontsize=8.5, color="#0f172a")

    axC.set_xticks(x)
    axC.set_xticklabels(short_runs, fontsize=7.2, fontweight="bold", rotation=12, ha="right")
    axC.set_ylim(20, 96)
    axC.set_ylabel("Sign Concordance (%)")
    axC.set_title("Empirical Sign Concordance (★ BH-FDR q < 0.05)", pad=8)
    axC.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=6.5, ncol=2)

    fig.savefig(FIG_DIR / "fig2_ntrk1_geo_cellgemma.png", dpi=300, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print("Saved figures/fig2_ntrk1_geo_cellgemma.png")


# ===========================================================================
# FIGURE 3: 27-Quarter FDA FAERS Pharmacovigilance & Pediatric Forensics
# ===========================================================================
def make_fig3() -> None:
    disp = pd.read_csv(BASE_DIR / "faers_ntrk1_disproportionality.csv")
    h2h = pd.read_csv(BASE_DIR / "faers_ntrk1_head_to_head.csv")
    ddi = pd.read_csv(BASE_DIR / "faers_ntrk1_ddi_summary.csv")
    temp = pd.read_csv(BASE_DIR / "faers_ntrk1_temporal_trends.csv")

    fig = plt.figure(figsize=(11.4, 6.4), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.05, 1.0], height_ratios=[1.18, 0.92], hspace=0.46, wspace=0.62)

    # --- Panel A: Solid_Tumor_Oncology ROR Forest Plot ---
    axA = fig.add_subplot(gs[:, 0])
    panel_label(axA, "A", x=-0.30, y=1.03)

    ae_order = [
        ("Strict_Withdrawal_Syndrome", "Strict Withdrawal Syndrome"),
        ("Dizziness_Ataxia_Balance",   "Dizziness / Ataxia / Balance"),
        ("Dysgeusia_Taste",            "Dysgeusia / Taste Disorder"),
        ("Hyperuricemia_Gout",         "Hyperuricemia / Gout"),
        ("Congestive_Heart_Failure",   "Congestive Heart Failure"),
        ("Weight_Gain_Hyperphagia",    "Weight Gain / Hyperphagia"),
        ("Myalgia_CPK_Elevation",      "Myalgia / CPK Elevation"),
        ("Peripheral_Neuropathy_Paresthesia", "Neuropathy / Paresthesia"),
        ("QTc_Arrhythmia_Syncope",     "QTc / Arrhythmia / Syncope"),
        ("Vision_Disorders",           "Vision Disorders"),
        ("Hepatotoxicity_Transaminitis", "Hepatotoxicity / LFTs"),
        ("Skeletal_Fractures",         "Skeletal Fractures"),
    ]
    sub_s = disp[(disp["cohort"] == "Solid_Tumor_Oncology") & (disp["drug"].isin(["larotrectinib", "entrectinib", "repotrectinib"]))]

    y_base = np.arange(len(ae_order))
    drug_cfg = [
        ("larotrectinib", -0.24, C_BLUE,  "o", "Larotrectinib (n=477)"),
        ("entrectinib",    0.00, C_RED,   "s", "Entrectinib (n=1,191)"),
        ("repotrectinib",  0.24, C_AMBER, "^", "Repotrectinib (n=103)"),
    ]
    axA.axvline(1.0, color="#0f172a", ls="--", lw=1.0)
    for dname, dy, col, mk, lbl in drug_cfg:
        dsub = sub_s[sub_s["drug"] == dname].set_index("ae_cluster")
        xs, xlo, xhi, ys = [], [], [], []
        for idx_a, (ae_k, _) in enumerate(ae_order):
            if ae_k in dsub.index:
                r = dsub.loc[ae_k]
                if int(r["a"]) == 0:
                    continue
                ror = float(r["ror"])
                lo = max(0.08, float(r["ror_ci_low"]))
                hi = min(110.0, float(r["ror_ci_high"]))
                xs.append(ror)
                xlo.append(ror - lo)
                xhi.append(hi - ror)
                ys.append(idx_a + dy)
        axA.errorbar(xs, ys, xerr=[xlo, xhi], fmt=mk, color=col, ecolor=col, elinewidth=1.2, capsize=2.2,
                     markersize=4.8, markeredgecolor="black", markeredgewidth=0.4, label=lbl, zorder=4)

    axA.text(26.0, -0.45, "Laro 25.2†", fontsize=6.9, fontweight="bold", color=C_BLUE, va="center", ha="center")
    axA.text(21.0, 1.24, "Repo 11.8†", fontsize=6.9, fontweight="bold", color=C_AMBER, va="center", ha="left")
    axA.text(11.5, 2.00, "Entr 8.1†", fontsize=6.9, fontweight="bold", color=C_RED, va="center", ha="left")
    axA.text(7.2, 4.00, "Entr 5.0†", fontsize=6.9, fontweight="bold", color=C_RED, va="center", ha="left")

    axA.set_xscale("log")
    axA.set_xlim(0.20, 125.0)
    axA.set_yticks(y_base)
    axA.set_yticklabels([x[1] for x in ae_order], fontsize=7.4, fontweight="bold")
    axA.invert_yaxis()
    axA.set_xlabel("Solid Tumor Oncology ROR (95% CI, log; N = 872,536)")
    axA.set_title("Solid-Tumor Disproportionality Across TRK TKIs", pad=8)
    axA.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.0)

    # --- Panel B: Head-to-Head, Pediatric-vs-Adult & Negative Controls ---
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B", x=-0.42, y=1.08)

    sel_contrasts = [
        ("Pediatric_vs_Adult_entrectinib", "Known_Age_Global", "Skeletal_Fractures", "Entr: Ped vs Adult Fractures†", C_PURPLE),
        ("Pediatric_vs_Adult_entrectinib", "Known_Age_Global", "Weight_Gain_Hyperphagia", "Entr: Ped vs Adult Weight†", C_PURPLE),
        ("Repotrectinib_vs_Entrectinib_2024_2026Q3", "NSCLC_Only", "Dizziness_Ataxia_Balance", "Repo vs Entr: Dizz. (24–26)†", C_AMBER),
        ("Larotrectinib_vs_Entrectinib", "Solid_Tumor_Oncology", "Hepatotoxicity_Transaminitis", "Laro vs Entr: Hepato (Solid)†", C_BLUE),
        ("Larotrectinib_vs_Entrectinib", "Solid_Tumor_Oncology", "Strict_Withdrawal_Syndrome", "Laro vs Entr: Withdrawal†", C_BLUE),
        ("Larotrectinib_vs_Entrectinib", "Solid_Tumor_Oncology", "Congestive_Heart_Failure", "Laro vs Entr: CHF (Solid)†", C_RED),
        ("Larotrectinib_vs_Entrectinib", "Solid_Tumor_Oncology", "Dysgeusia_Taste", "Laro vs Entr: Dysgeusia†", C_RED),
        ("Repotrectinib_vs_Entrectinib", "Global_FAERS", "Congestive_Heart_Failure", "Repo vs Entr: CHF (Global)†", C_TEAL),
    ]
    rows_b = []
    for c_key, coh_k, ae_k, lbl, col in sel_contrasts:
        hit = h2h[(h2h["contrast"] == c_key) & (h2h["cohort"] == coh_k) & (h2h["ae_cluster"] == ae_k)]
        if len(hit):
            r = hit.iloc[0]
            rows_b.append((lbl, float(r["ror"]), float(r["ror_ci_low"]), float(r["ror_ci_high"]), col))
    for comed_k, ae_k, lbl in [
        ("Statin_NegCtrl", "Dysgeusia_Taste", "Neg Ctrl: Statin Dysgeusia"),
        ("Levothyroxine_NegCtrl", "Dizziness_Ataxia_Balance", "Neg Ctrl: Levothyroxine Dizz."),
    ]:
        hit = ddi[(ddi["comed_class"] == comed_k) & (ddi["ae_cluster"] == ae_k) & (ddi["cohort"] == "Global_FAERS")]
        if len(hit):
            r = hit.iloc[0]
            rows_b.append((lbl, float(r["ror"]), float(r["ror_ci_low"]), float(r["ror_ci_high"]), "#64748b"))

    yb = np.arange(len(rows_b))
    axB.axvline(1.0, color="#0f172a", ls="--", lw=1.0)
    for idx_b, (lbl, ror, lo, hi, col) in enumerate(rows_b):
        axB.errorbar([ror], [idx_b], xerr=[[ror - max(0.03, lo)], [min(45.0, hi) - ror]],
                     fmt="o", color=col, ecolor=col, elinewidth=1.3, capsize=2.5, markersize=4.8,
                     markeredgecolor="black", markeredgewidth=0.4)
    axB.set_xscale("log")
    axB.set_xlim(0.04, 48.0)
    axB.set_yticks(yb)
    axB.set_yticklabels([x[0] for x in rows_b], fontsize=6.9, fontweight="bold")
    axB.invert_yaxis()
    axB.set_xlabel("Disjoint Active-Comparator OR (95% CI, log)")
    axB.set_title("Head-to-Head, Pediatric & Neg. Controls", pad=8)

    # --- Panel C: Annual PS Volume Temporal Trends ---
    axC = fig.add_subplot(gs[1, 1])
    panel_label(axC, "C", x=-0.18, y=1.08)

    yrs = sorted(temp["year"].unique())
    for dname, col, mk, lbl in [
        ("entrectinib", C_RED, "s", "Entrectinib (ROZLYTREK)"),
        ("larotrectinib", C_BLUE, "o", "Larotrectinib (VITRAKVI)"),
        ("repotrectinib", C_AMBER, "^", "Repotrectinib (AUGTYRO)"),
    ]:
        td = temp[temp["drug"] == dname].sort_values("year")
        axC.plot(td["year"], td["n_ps_global"], marker=mk, color=col, lw=1.8, markersize=5.0, label=lbl)

    axC.annotate("AUGTYRO FDA\nNTRK (Jun 2024)", xy=(2024, 96), xytext=(2022.4, 30),
                 fontsize=6.8, fontweight="bold", color=C_AMBER,
                 arrowprops=dict(arrowstyle="->", color=C_AMBER, lw=0.9))
    axC.set_xticks(yrs)
    axC.set_xticklabels([str(y) if y < 2026 else "2026*\n(Q1–Q3)" for y in yrs], fontsize=7.2)
    axC.set_ylim(-10, 495)
    axC.set_ylabel("Annual PS Case Volume")
    axC.set_title("Annual FAERS Reporting Volume (Weber Audit)", pad=8)
    axC.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=6.7)

    fig.savefig(FIG_DIR / "fig3_ntrk1_faers_pharmacovigilance.png", dpi=300, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print("Saved figures/fig3_ntrk1_faers_pharmacovigilance.png")


# ===========================================================================
# FIGURE 4: 17-Structure TRKA Atomic Resistance & Crystal-Packing SASA Atlas
# ===========================================================================
def make_fig4() -> None:
    pdb_sum = pd.read_csv(BASE_DIR / "ntrk1_pdb_sasa_summary.csv")
    lys_df = pd.read_csv(BASE_DIR / "ntrk1_pdb_lysines.csv")

    fig = plt.figure(figsize=(11.2, 6.4), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.15, 1.0], height_ratios=[1.0, 1.0], hspace=0.44, wspace=0.46)

    # --- Panel A: G595R vs xDFG G667C Geometry (spans full left column) ---
    axA = fig.add_subplot(gs[:, 0])
    panel_label(axA, "A", x=-0.14, y=1.03)

    holo = pdb_sum[pdb_sum["Ligand_CCD"] != "APO"].copy()
    axA.axvspan(0.0, 2.8, color="#fee2e2", alpha=0.50, zorder=0)
    axA.axhspan(3.05, 3.60, color="#fef3c7", alpha=0.42, zorder=0)
    axA.axvline(2.8, color=C_RED, ls="--", lw=1.1)
    axA.text(1.66, 3.92, "G595R Clash (< 2.8 Å)", ha="center", va="top", fontsize=7.2, fontweight="bold", color=C_RED)
    axA.text(4.55, 3.09, "Universal xDFG G667C Floor\n(3.19–3.55 Å across all ATP binders)", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#92400e")

    for _, r in holo.iterrows():
        x_val = float(r["Min_Dist_7VKN_Arg595_G595R_A"])
        y_val = float(r["Min_Dist_xDFG_Gly667_CA_A"])
        if x_val > 6.5:
            continue
        col = C_BLUE if r["DFG_State"] == "DFG-in" else C_TEAL
        mk = "o" if r["Kinase"] == "TRKA" else ("s" if r["Kinase"] == "TRKB" else "^")
        axA.scatter([x_val], [y_val], s=56, color=col, marker=mk, edgecolor="black", lw=0.6, zorder=4)

    label_pos = {
        "5KVT": (0.96, 3.46, (0.58, 3.66), "5KVT Entrectinib\n(0.96 Å clash)"),
        "5WR7": (1.07, 3.55, (1.68, 3.74), "5WR7 RCH"),
        "4AOJ": (1.69, 3.39, (1.05, 3.25), "4AOJ AZ-23"),
        "4YNE": (2.53, 3.26, (1.58, 3.13), "4YNE Laro-class"),
        "7VKO": (3.29, 3.38, (3.85, 3.57), "7VKO Repo WT (3.29 Å)"),
        "7VKN": (3.46, 3.26, (4.05, 3.23), "7VKN Repo G595R (3.46 Å)"),
        "8J5X": (3.20, 3.38, (3.00, 3.69), "8J5X A4U G595R"),
        "5JFX": (3.21, 3.38, (3.40, 3.78), "5JFX PF-06273340"),
        "5JFW": (4.40, 3.38, (4.65, 3.46), "5JFW (1.52 Å)"),
        "6PL1": (2.01, 3.19, (0.75, 3.10), "6PL1 Type II"),
    }
    for pid, (xv, yv, (tx, ty), txt) in label_pos.items():
        axA.annotate(txt, xy=(xv, yv), xytext=(tx, ty), fontsize=6.7, fontweight="bold", color="#0f172a",
                     arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.65))

    axA.text(5.88, 3.88, "5KMI (Allosteric JM)\nArg595 = 14.09 Å →\nGly667 = 3.72 Å",
             ha="right", va="top", fontsize=6.8, fontweight="bold", color=C_TEAL,
             bbox=dict(boxstyle="round,pad=0.25", fc="#f0fdfa", ec=C_TEAL, lw=0.8))

    h1 = plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_BLUE, markeredgecolor="black", markersize=6.2, label="TRKA DFG-in (Type I)")
    h2 = plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_TEAL, markeredgecolor="black", markersize=6.2, label="TRKA DFG-out (Type II)")
    h3 = plt.Line2D([0], [0], marker="s", color="w", markerfacecolor=C_BLUE, markeredgecolor="black", markersize=5.8, label="TRKB (4AT3) / TRKC (6KZD)")
    axA.legend(handles=[h1, h2, h3], loc="lower left", frameon=True, framealpha=0.95, fontsize=6.9)

    axA.set_xlim(0.45, 6.0)
    axA.set_ylim(2.96, 3.96)
    axA.set_xlabel("Min Heavy-Atom Dist. to 7VKN Arg595 (G595R, Å)")
    axA.set_ylabel("Min Dist. to xDFG Gly667 Cα (Å)")
    axA.set_title("17-Crystal G595R Clearance vs. xDFG G667C Liability", pad=8)

    # --- Panel B: True Crystallographic Symmetry-Mate Lattice-Packing Delta-SASA (top right) ---
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B", x=-0.34, y=1.08)

    pack_items = [
        ("5WR7 Lig (H 3 2)", -97.99, C_RED),
        ("8J5W K523 (P 31 1 2)", -62.78, C_PURPLE),
        ("5KVT K547 (P 64)", -50.98, C_PURPLE),
        ("8J5W K506 (P 31 1 2)", -47.81, C_PURPLE),
        ("7VKO K609 (H 3 2)", -46.80, C_BLUE),
        ("7VKN K725 (H 3 2)", -39.12, C_BLUE),
        ("5KVT Entr Lig (P 64)", -31.63, C_RED),
    ]
    yp = np.arange(len(pack_items))
    vals = [x[1] for x in pack_items]
    cols = [x[2] for x in pack_items]
    axB.barh(yp, vals, color=cols, edgecolor="black", lw=0.5, height=0.64)
    axB.axvline(0.0, color="#0f172a", lw=0.8)
    for i, (_, v, _) in enumerate(pack_items):
        axB.text(v - 2.0, i, f"{v:.1f} Å²", ha="right", va="center", fontsize=6.8, fontweight="bold", color="#0f172a")

    axB.set_yticks(yp)
    axB.set_yticklabels([x[0] for x in pack_items], fontsize=7.0, fontweight="bold")
    axB.invert_yaxis()
    axB.set_xlim(-126, 5)
    axB.set_xlabel("Crystal-Packing ΔSASA (Lattice − Monomer, Å²)")
    axB.set_title("gemmi Symmetry-Mate Lattice Occlusion", pad=8)
    hl1 = mpatches.Patch(facecolor=C_RED, edgecolor="black", label="Ligand Exit")
    hl2 = mpatches.Patch(facecolor=C_PURPLE, edgecolor="black", label="Lys (5KVT/8J5W)")
    hl3 = mpatches.Patch(facecolor=C_BLUE, edgecolor="black", label="Lys (7VKO/7VKN)")
    axB.legend(handles=[hl1, hl2, hl3], loc="lower left", frameon=True, framealpha=0.95, fontsize=6.4)

    # --- Panel C: Resolved-NZ Surface Lysine Ubiquitination Window (bottom right) ---
    axC = fig.add_subplot(gs[1, 1])
    panel_label(axC, "C", x=-0.18, y=1.08)

    key_pdbs = [("7VKN", "7VKN (Repo G595R)", C_BLUE, "o"),
                ("5KVT", "5KVT (Entr WT)", C_RED, "s"),
                ("8J5X", "8J5X (A4U G595R)", C_TEAL, "^"),
                ("5JFX", "5JFX (PF-06273340)", C_AMBER, "D")]
    axC.axvspan(10.0, 25.0, color="#ecfdf5", alpha=0.72, zorder=0)
    axC.axhline(40.0, color=C_TEAL, ls="--", lw=1.0)
    axC.text(10.6, 184, "Optimal PROTAC Window\n(10–25 Å, SASA ≥40 Å²)", ha="left", va="top",
             fontsize=6.8, fontweight="bold", color="#065f46")

    for pid, lbl, col, mk in key_pdbs:
        sub_l = lys_df[lys_df["PDB_ID"] == pid]
        axC.scatter(sub_l["NZ_Dist_To_Exit_A"], sub_l["SC_Mono_SASA_A2"], s=42, color=col, marker=mk,
                    edgecolor="black", lw=0.5, label=lbl, zorder=4)
        for _, lr in sub_l.iterrows():
            if lr["SC_Mono_SASA_A2"] >= 95 and 10 <= lr["NZ_Dist_To_Exit_A"] <= 25:
                dx = -1.6 if int(lr["Lys_ResNum"]) == 703 else 0.5
                axC.text(lr["NZ_Dist_To_Exit_A"] + dx, lr["SC_Mono_SASA_A2"] + 3.5, f"K{int(lr['Lys_ResNum'])}",
                         fontsize=6.6, fontweight="bold", color=col)

    axC.set_xlim(8.5, 30.5)
    axC.set_ylim(0, 192)
    axC.set_xlabel("Resolved Lys NZ Distance to Exit Atom (Å)")
    axC.set_ylabel("Monomer Side-Chain SASA (Å²)")
    axC.set_title("Accessible Surface Lysines (10–25 Å Window)", pad=8)
    axC.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=6.4)

    fig.savefig(FIG_DIR / "fig4_ntrk1_structure_sasa.png", dpi=300, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print("Saved figures/fig4_ntrk1_structure_sasa.png")


# ===========================================================================
# FIGURE 5: Wager CNS-MPO / BBB-Exclusion Paradox & RDKit 2D PROTAC Blueprints
# ===========================================================================
def render_protac_2d(smiles: str, width: int = 920, height: int = 300) -> Image.Image:
    mol = Chem.MolFromSmiles(smiles)
    rdCoordGen.AddCoords(mol)
    conf = mol.GetConformer()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())])
    pts_c = pts - pts.mean(axis=0)
    cov = np.cov(pts_c.T)
    eigvals, eigvecs = np.linalg.eigh(cov)
    principal = eigvecs[:, np.argmax(eigvals)]
    angle = -math.atan2(principal[1], principal[0])
    ca, sa = math.cos(angle), math.sin(angle)
    for i in range(mol.GetNumAtoms()):
        x, y = pts_c[i]
        conf.SetAtomPosition(i, (x * ca - y * sa, x * sa + y * ca, 0.0))

    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.3
    opts.minFontSize = 19
    opts.maxFontSize = 26
    opts.padding = 0.05
    opts.addStereoAnnotation = True
    opts.updateAtomPalette({
        6:  (0.08, 0.10, 0.15),
        7:  (0.08, 0.25, 0.72),
        8:  (0.75, 0.08, 0.08),
        9:  (0.02, 0.44, 0.30),
        16: (0.60, 0.35, 0.00),
        17: (0.04, 0.42, 0.22),
    })
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText()))


def make_fig5() -> None:
    df = pd.read_csv(BASE_DIR / "ntrk1_protac_candidates.csv")

    fig = plt.figure(figsize=(10.8, 8.6), dpi=300)
    gs_outer = gridspec.GridSpec(2, 1, height_ratios=[0.98, 1.52], hspace=0.28)

    # --- Panel A: Wager CNS-MPO vs TPSA BBB-Exclusion Paradox ---
    axA = fig.add_subplot(gs_outer[0])
    panel_label(axA, "A", x=-0.07, y=1.06)

    axA.axvspan(55, 114, ymin=0.52, ymax=1.0, color="#dbeafe", alpha=0.50, zorder=0)
    axA.axvspan(160, 262, ymin=0.0, ymax=0.58, color="#dcfce7", alpha=0.50, zorder=0)
    axA.text(57.5, 6.32, "CNS-Penetrant Macrocycles (MPO ≥ 4.5)\nBrain Efficacy + TRKB/C CNS AEs",
             ha="left", va="top", fontsize=7.0, fontweight="bold", color="#1e40af")
    axA.text(211, 3.68, "BBB-Excluded Peripheral Degrader Zone (MW 725–1,035 Da, TPSA >165 Å²)\nDeliberate CNS-Sparing Hypothesis for Extracranial Solid Tumors",
             ha="center", va="top", fontsize=7.2, fontweight="bold", color="#166534")

    cat_style = {
        "Clinical_TKI_Macrocycle_TRK_ROS1":   (C_BLUE,   "D", 68),
        "Clinical_TKI_Macrocycle_PanTRK":     (C_BLUE,   "D", 64),
        "Clinical_TKI_TypeI_PanTRK":          ("#2563eb","o", 62),
        "Clinical_TKI_TypeI_TRK_ROS1_ALK":    (C_RED,    "s", 66),
        "Clinical_TKI_TRK_Sparing_Ref":       (C_SLATE,  "o", 52),
        "Clinical_TKI_TypeII_DFGout":         (C_AMBER,  "^", 64),
        "Crystallographic_TypeII_DualMutant": (C_AMBER,  "^", 64),
        "Published_Experimental_PROTAC":      (C_PURPLE, "P", 76),
        "Designed_TRKA_PROTAC_Hypothesis":    (C_TEAL,   "*", 115),
    }

    for _, r in df.iterrows():
        col, mk, sz = cat_style.get(r["Category"], (C_SLATE, "o", 55))
        axA.scatter([r["TPSA_A2"]], [r["Wager_CNS_MPO"]], s=sz, color=col, marker=mk, edgecolor="black", lw=0.6, zorder=4)

    ann_xy = {
        "Selitrectinib":         (57.5,  4.88, "left"),
        "Repotrectinib":         (116.5, 5.42, "left"),
        "Zurletrectinib":        (116.5, 4.78, "left"),
        "Larotrectinib":         (116.5, 4.18, "left"),
        "Taletrectinib":         (58.0,  3.08, "left"),
        "Entrectinib":           (62.0,  2.05, "left"),
        "A4U (8J5W/8J5X)":       (112.0, 1.88, "left"),
        "PF-06273340":           (148.9, 3.55, "center"),
        "CG416 (Published Ref)": (134.0, 1.48, "right"),
        "CG428 (Published Ref)": (194.0, 2.55, "left"),
        "TRKA-PROTAC-4":         (148.0, 2.35, "right"),
        "TRKA-PROTAC-1":         (148.0, 0.85, "right"),
        "TRKA-PROTAC-3":         (168.0, 0.45, "center"),
        "TRKA-PROTAC-2":         (190.0, 1.78, "center"),
        "TRKA-PROTAC-5":         (213.0, 0.45, "center"),
        "TRKA-PROTAC-6":         (245.0, 1.78, "center"),
    }
    for _, r in df.iterrows():
        cid = r["Compound_ID"]
        tx, ty, ha = ann_xy[cid]
        short_cid = cid.replace(" (Published Ref)", " (Ref)").replace(" (8J5W/8J5X)", "")
        axA.annotate(short_cid, xy=(r["TPSA_A2"], r["Wager_CNS_MPO"]), xytext=(tx, ty),
                     fontsize=6.8, fontweight="bold", color="#0f172a", ha=ha, va="center",
                     arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.6))

    axA.set_xlim(55, 262)
    axA.set_ylim(0.18, 6.48)
    axA.set_xlabel("Topological Polar Surface Area — TPSA (Å²)")
    axA.set_ylabel("Wager 6-Component CNS-MPO (0–6)")
    axA.set_title("The BBB Paradox of TRK Pharmacology: CNS-Penetrant Macrocycles vs. BBB-Excluded TRKA Degraders", pad=8)

    # --- Panel B: 3x2 Grid of 6 RDKit-Validated Crystal-Anchored TRKA PROTAC Blueprints ---
    gs_b = gridspec.GridSpecFromSubplotSpec(3, 2, subplot_spec=gs_outer[1], hspace=0.46, wspace=0.12)
    protacs = df[df["Category"] == "Designed_TRKA_PROTAC_Hypothesis"].reset_index(drop=True)

    for idx, r in protacs.iterrows():
        ax = fig.add_subplot(gs_b[idx // 2, idx % 2])
        if idx == 0:
            panel_label(ax, "B", x=-0.16, y=1.18)
        img = render_protac_2d(r["Canonical_SMILES"], width=940, height=295)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_edgecolor("#cbd5e1")
            sp.set_linewidth(0.8)

        e3_short = "C4-(S)-Lenalidomide" if "CRBN" in str(r["E3_Ligase"]) else "(S,2S,4R,S)-VH032"
        mut_tag = "G595R/F589L" if (r["G595R_Resilient"] and r["F589L_Resilient"]) else ("G595R Type II" if r["G595R_Resilient"] else "WT Type I")
        title_str = (
            f"{r['Compound_ID']} — {mut_tag} | {e3_short}\n"
            f"MW {r['MW_Da']:.0f} Da | TPSA {r['TPSA_A2']:.0f} Å² | CNS-MPO {r['Wager_CNS_MPO']:.2f} | Linker = {int(r['Linker_Shortest_Path_Atoms'])} atoms"
        )
        ax.set_title(title_str, fontsize=7.2, fontweight="bold", color="#0f172a", pad=3)

    fig.savefig(FIG_DIR / "fig5_ntrk1_protac_cnsmpo.png", dpi=300, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print("Saved figures/fig5_ntrk1_protac_cnsmpo.png")


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("All 5 publication-grade 300-DPI figures regenerated cleanly.")


if __name__ == "__main__":
    main()
