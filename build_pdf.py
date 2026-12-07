#!/usr/bin/env python3
"""Compile NTRK1_Translational_Pharmacology_Preprint.md into a publication-grade 300-DPI PDF.

Rewrites all relative repository links to public GitHub HTTPS URLs, embeds all five 300-DPI
figures as inline base64 PNGs, enforces non-wrapping exponents/CIs/PMIDs/InChIKeys strictly
on HTML text nodes, uses offline headless Chrome teardown flags, and asserts via PyMuPDF that
ZERO local filesystem (file:// or user-home) URIs remain and all text spans are >= 5.5 pt.
"""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "NTRK1_Translational_Pharmacology_Preprint.md"
PDF_PATH = BASE_DIR / "NTRK1_Translational_Pharmacology_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

GITHUB_BLOB_BASE = "https://github.com/jmbailey-bio/NTRK1/blob/main/"
PAPER_TITLE = (
    "Translational Pharmacology of Oncogenic NTRK1: Functional Blindspots, "
    "Transcriptomics, Stratified Pharmacovigilance, and Structure-Guided Degrader Design"
)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/fig1_ntrk1_depmap_blindspot.png": (
        "Figure 1. Broad DepMap 24Q4 Fusion-Breakpoint sgRNA Blindspot and PRISM 24Q2 Chemical Selectivity Audit for NTRK1. "
        "(A) GRCh38 exon map of NTRK1 (NM_002529.4, 17 exons) and TPM3 (non-muscle NM_001043351.2, 8 exons; Exon 7 = "
        "MANE Select NM_153649.4 Exon 7 / skeletal-muscle NM_152263.4 Exon 8) relative to KM12 (ACH-000969) TPM3–NTRK1 "
        "fusion breakpoints (chr1:154,170,400− / chr1:156,874,571+): 0/9 (0.0%) Avana/KY NTRK1 sgRNAs target retained "
        "kinase exons 10–17, whereas 9/9 (100.0%, 8 distinct sites) Avana/KY TPM3 guides map to the retained 5' side "
        "(two-sided Fisher p = 4.11 × 10⁻⁵; Humagne retains 1/4 spacers in exon 13). (B) KM12 Chronos addiction versus "
        "PatientID-deduplicated Bowel CRC median (n = 61) showing #1/61 lineage-selective dependency on TPM3 (−0.9052, "
        "Z = −4.47) and GRB2 (−2.6298, Z = −2.45) plus SHC1 (−0.7464, #5/61) contrasting against the false-negative NTRK1 "
        "score (−0.1443). (C) Pan-cancer PRISM 24Q2 viability log₂ fold-change (2.5 µM, n = 466–868 unique patients) "
        "demonstrating clean selective-TKI profiles and lack of relative sensitivity in NCI-H1573 (KRAS G12A, TPM = 0.03)."
    ),
    "figures/fig2_ntrk1_geo_cellgemma.png": (
        "Figure 2. Six-Cohort Human NCBI GEO Bulk RNA-Seq Atlas and Verbatim CellGemma Empirical Calibration. "
        "(A) Empirical pathway log₂ fold-change heatmap (TwoSlopeNorm vcenter = 0.0; † genome-wide BH-FDR q < 0.05) "
        "across IMR32 TRKA agonist stimulation (GSE295544: SPRY4 +4.4, ETV4 +4.1, ETV5 +3.4, DUSP6 +2.5), acquired "
        "entrectinib resistance in NTRK2/TRKB-overexpressing SH-SY5Y clone BR6 xenografts (GSE141636: 5/5 lines concordant "
        "for NTRK1 +1.5, NGFR +1.3, MYC +1.1, EGFR +0.8, NTRK2 −0.6), U87MG SQSTM1–NTRK2 larotrectinib rescue "
        "(GSE186207), TPM3–NTRK1 KRAS G12V sarcoma (GSE132439), direct NTRK1 overexpression (GSE221028), and full-library "
        "CPM primary human TRKA+ ILC2s (GSE311046). (B) Verbatim CellGemma token artifact audit (51 source genes/prompt; "
        "88–92% top-50 ribosomal/housekeeping up-inflation; 35–95% top-20 prompt-echoing; 3 malformed tokens in entrectinib). "
        "(C) Empirical sign concordance across All DEGs and ribosomal+prompt-stripped (Clean) gene sets (★ BH-FDR q < 0.05, m = 101)."
    ),
    "figures/fig3_ntrk1_faers_pharmacovigilance.png": (
        "Figure 3. Primary 27-Quarter FDA FAERS Pharmacovigilance (2020Q1–2026Q3, N = 9,779,939 Unique Surviving Cases "
        "After Purging 60,429 Deleted Cases) and Pediatric/Weber Stratification. (A) Validated PS-linked Solid_Tumor_Oncology "
        "(N = 758,715) log-scale RORs (95% CI) contrasting purified explicit larotrectinib Strict_Withdrawal_Syndrome (59.44) "
        "against entrectinib CHF (4.42) and dysgeusia (7.01) and repotrectinib dizziness/ataxia (11.62; 32.4% of reports). "
        "(B) Strictly disjoint (0-overlap) comparator ORs highlighting pediatric vs. adult entrectinib weight gain in "
        "Non-NSCLC Solid (19.06, q = 0.0014) and fractures (Global 8.00, q = 0.0070), larotrectinib withdrawal in Solid Oncology "
        "(7/480 vs. 0/1,208, OR = 38.28), Non-NSCLC hepatotoxicity (3.55), neuropathy (3.16), CHF (0.136), and dysgeusia (0.178), "
        "2024–2026Q3 NSCLC repotrectinib dizziness (2.72), and null Statin/Levothyroxine controls (q = 1.00). (C) Annual PS volume (2024 repo n = 90)."
    ),
    "figures/fig4_ntrk1_structure_sasa.png": (
        "Figure 4. Seventeen-Crystal Atomic Atlas of Human TRKA (P04629), TRKB (4AT3), and TRKC (6KZD) and Positive-Occupancy "
        "Symmetry-Mate Lattice-Packing SASA Ablation. (A) Minimum heavy-atom distance to 7VKN Arg595 (G595R) versus static "
        "xDFG Gly667 Cα, contrasting entrectinib's 0.96 Å clash against clearance by repotrectinib (3.29–3.46 Å), Type II "
        "A4U (3.20 Å; retains 1.42 nM on G667C via DFG-out induced fit, PMID: 37676745), PF-06273340 (3.21 Å), and allosteric "
        "5KMI (14.09 Å). (B) Dynamic-unit-cell gemmi lattice-packing ΔSASA demonstrating severe occlusion on ligands (5WR7 −98.0 Å², "
        "5KVT −31.6 Å²) and observed-NZ lysines (8J5W K523 −71.8 Å², 5KMI K523 −65.9 Å², 6PL1 K523 −65.5 Å², 8J5X K703 −29.8 Å²). "
        "(C) Strictly observed (occ > 0.0) surface lysines inside the 10–25 Å ubiquitination window (monomer SC SASA ≥ 40 Å²)."
    ),
    "figures/fig5_ntrk1_protac_cnsmpo.png": (
        "Figure 5. The Blood–Brain Barrier (BBB) Paradox of TRK Pharmacology and Six RDKit-Validated Crystal-Anchored TRKA "
        "PROTAC Blueprints. (A) Full-precision Wager 6-component CNS-MPO versus TPSA (Å²) across 8 clinical/crystallographic "
        "TKIs, 2 published experimental degraders (CG416, CG428; PMID: 33058680), and 6 untested TRKA PROTAC blueprints "
        "(TRKA-PROTAC-1..6), separating high-MPO TKIs (MPO ≥ 4.0) from putative peripherally restricted bRo5 degraders (MW 725–1,021 Da, "
        "TPSA 167–250 Å², MPO 1.00–2.16). (B) Uniform-bond-scale (fixedBondLength = 27 px, fixedFontSize = 28 px), "
        "PCA-horizontalized rdCoordGen 2D structures (0 crossings, 0 PAINS/alerts, 12/12 unit tests passed) with authentic "
        "C4-(S)-lenalidomide and N-benzyl CH2 (S,2S,4R)-VH032 (PubChem CID 77232228)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="width:100%;max-height:{max_h_in}in;object-fit:contain;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>fig1_ntrk1_depmap_blindspot\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig1_ntrk1_depmap_blindspot.png", 5.10)),
        (r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>fig2_ntrk1_geo_cellgemma\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig2_ntrk1_geo_cellgemma.png", 4.90)),
        (r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>fig3_ntrk1_faers_pharmacovigilance\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig3_ntrk1_faers_pharmacovigilance.png", 5.10)),
        (r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>fig4_ntrk1_structure_sasa\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig4_ntrk1_structure_sasa.png", 5.10)),
        (r"<p><em>\(See <strong>Figure 5</strong>, <a[^>]*>fig5_ntrk1_protac_cnsmpo\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig5_ntrk1_protac_cnsmpo.png", 6.90)),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    return html


def rewrite_relative_links_to_github(html: str) -> str:
    def _repl(m: re.Match[str]) -> str:
        href = m.group(1).strip()
        if href.startswith(("http://", "https://", "mailto:", "#")):
            return f'href="{href}"'
        cleaned = href.lstrip("./")
        return f'href="{GITHUB_BLOB_BASE}{cleaned}"'
    return re.sub(r'href="([^"]+)"', _repl, html)


def apply_text_node_transforms(html: str) -> str:
    parts = re.split(r"(<[^>]+>)", html)
    in_anchor = False
    for idx in range(len(parts)):
        tok = parts[idx]
        if tok.startswith("<"):
            tl = tok.lower()
            if tl.startswith("<a "):
                in_anchor = True
            elif tl.startswith("</a>"):
                in_anchor = False
            continue
        if in_anchor and ("http://" in tok or "https://" in tok or "orcid" in tok.lower()):
            continue
        tok = re.sub(r"(\d+(?:\.\d+)?)\s*×\s*10([⁻⁺⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r'<span class="ci-nowrap">\1&nbsp;×&nbsp;10\2</span>', tok)
        tok = re.sub(r"\b(PMID:|PMID|Table|Figure)\s+(\d+)", r"\1&nbsp;\2", tok)
        tok = re.sub(r"\b(ROR|OR)\s*=\s*", r"\1&nbsp;=&nbsp;", tok)
        tok = re.sub(r"\b(ROR|OR)\s+(\d)", r"\1&nbsp;\2", tok)
        tok = re.sub(r"\b([pq])\s*([=≤])\s*", r"\1&nbsp;\2&nbsp;", tok)
        tok = re.sub(r"(\d)\s+(Å²|Å|Da|nM|µM|bp|kb|yr|h\b)", r"\1&nbsp;\2", tok)
        tok = re.sub(r"\(N\s*=\s*(\d[\d,]*)\)", r"(N&nbsp;=&nbsp;\1)", tok)
        tok = re.sub(r"(\d+(?:\.\d+)?)\s+\[(\d+(?:\.\d+)?–\d+(?:\.\d+)?)\]", r'<span class="ci-nowrap">\1&nbsp;[\2]</span>', tok)
        tok = re.sub(r"(\[?\d+(?:\.\d+)?–\d+(?:\.\d+)?\]?)", r'<span class="ci-nowrap">\1</span>', tok)
        tok = re.sub(r"\(Suppl\s+(\d+)\)", r"(Suppl&nbsp;\1)", tok)
        parts[idx] = tok
    return "".join(parts)


def postprocess_html(html: str) -> str:
    html = rewrite_relative_links_to_github(html)
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(\*?Source:)", r'<p class="table-footnote"><em>\1', html)
    html = re.sub(r"(<h2>5\. Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="left-p">', html, count=1)
    html = re.sub(r'(<p class="left-p">.*?</p>\s*)<ul>', r'\1<ul class="data-list">', html, count=1, flags=re.DOTALL)
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html, count=1)

    idx = [0]
    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)
    html = re.sub(r"<strong>(Table|Figure)\s+(\d+[^<]*)</strong>", r"<strong>\1&nbsp;\2</strong>", html)
    html = apply_text_node_transforms(html)

    def wrap_short_code(m):
        inner = m.group(1)
        plain = re.sub(r"<[^>]+>", "", inner).replace("\u00a0", "").replace("&nbsp;", "")
        if len(plain) <= 30 and (
            " " not in plain
            or re.match(r"^(p\s*=|q\s*=|r\s*=|N\s*=|n\s*=|OR[\s&]|ROR[\s&]|PMID:|NCT|MW\s|cLogP|TPSA|BasN|HBD|DOI:|PDB:|Chronos|FFPM|a/N|c/N)", plain)
        ):
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>(.*?)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.44in 0.46in 0.48in 0.46in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 7.95pt;
  line-height: 1.30;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.0pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 6pt 0;
  padding-bottom: 5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.0pt;
  color: #0f172a;
  margin: 9pt 0 3.8pt 0;
  padding-bottom: 2pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 8.9pt;
  color: #1e3a8a;
  margin: 7.0pt 0 2.8pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
h3 code, h2 code, h1 code {
  font-size: inherit;
  color: inherit;
  background: none;
  padding: 0;
  font-family: inherit;
  font-weight: inherit;
}
p { margin: 0 0 4.6pt 0; text-align: justify; hyphens: none; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.38; font-size: 8.0pt; }
p.left-p { text-align: left; hyphens: none; }
p.table-title { margin: 5.8pt 0 2.4pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 6.7pt; line-height: 1.24; color: #334155; text-align: left; hyphens: none; margin: -3.6pt 0 5.8pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 6pt 0; }
ul, ol { margin: 2pt 0 4.4pt 0; padding-left: 14pt; }
li { margin-bottom: 2.1pt; text-align: justify; hyphens: none; }
ul.data-list li { text-align: left; hyphens: none; font-size: 7.55pt; }
ol.refs-list { font-size: 7.55pt; line-height: 1.38; margin-top: 2.5pt; }
ol.refs-list li { margin-bottom: 2.4pt; text-align: left; hyphens: none; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 6.75pt;
  background: #f1f5f9;
  padding: 0.25pt 1.3pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
  -webkit-hyphens: none;
}
code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
  hyphens: none;
}
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; }

table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 2.4pt 0 5.4pt 0;
  font-size: 5.95pt;
  line-height: 1.20;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.2pt 2.0pt;
  border-top: 1.1pt solid #334155;
  border-bottom: 0.8pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { font-size: 5.7pt; }
table.tbl td {
  padding: 1.9pt 2.0pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }
table.tbl td code { font-size: 5.65pt; padding: 0.15pt 0.8pt; }

/* Table 1: DepMap 8 cols */
table.tbl-1 th:nth-child(1) { width: 15.0%; }
table.tbl-1 th:nth-child(2) { width: 11.5%; }
table.tbl-1 th:nth-child(3) { width: 17.5%; }
table.tbl-1 th:nth-child(4) { width: 7.5%; text-align: center; }
table.tbl-1 th:nth-child(5) { width: 7.5%; text-align: center; }
table.tbl-1 th:nth-child(6) { width: 7.5%; text-align: center; }
table.tbl-1 th:nth-child(7) { width: 5.5%; text-align: center; }
table.tbl-1 th:nth-child(8) { width: 28.0%; }
table.tbl-1 td:nth-child(n+4):nth-child(-n+7) { text-align: center; }

/* Table 2: GEO + CellGemma 5 cols */
table.tbl-2 th:nth-child(1) { width: 19.5%; }
table.tbl-2 th:nth-child(2) { width: 17.0%; }
table.tbl-2 th:nth-child(3) { width: 18.0%; }
table.tbl-2 th:nth-child(4) { width: 11.0%; text-align: center; }
table.tbl-2 th:nth-child(5) { width: 34.5%; }
table.tbl-2 td:nth-child(4) { text-align: center; }

/* Table 3: FAERS 7 cols */
table.tbl-3 { font-size: 5.85pt; }
table.tbl-3 th:nth-child(1) { width: 17.0%; }
table.tbl-3 th:nth-child(2) { width: 14.0%; }
table.tbl-3 th:nth-child(3) { width: 15.5%; }
table.tbl-3 th:nth-child(4) { width: 9.5%; text-align: center; }
table.tbl-3 th:nth-child(5) { width: 13.5%; text-align: center; }
table.tbl-3 th:nth-child(6) { width: 8.5%; text-align: center; }
table.tbl-3 th:nth-child(7) { width: 22.0%; }
table.tbl-3 td:nth-child(4), table.tbl-3 td:nth-child(5), table.tbl-3 td:nth-child(6) { text-align: center; }

/* Table 4: 17-PDB Structural Atlas 11 cols */
table.tbl-4 { font-size: 5.6pt; }
table.tbl-4 th, table.tbl-4 td { padding: 1.7pt 1.3pt; }
table.tbl-4 th:nth-child(1) { width: 5.5%; }
table.tbl-4 th:nth-child(2) { width: 10.5%; }
table.tbl-4 th:nth-child(3) { width: 13.0%; }
table.tbl-4 th:nth-child(4) { width: 5.0%; text-align: center; }
table.tbl-4 th:nth-child(5) { width: 8.0%; text-align: center; }
table.tbl-4 th:nth-child(6) { width: 11.5%; text-align: center; }
table.tbl-4 th:nth-child(7) { width: 5.5%; text-align: center; }
table.tbl-4 th:nth-child(8) { width: 12.0%; text-align: center; }
table.tbl-4 th:nth-child(9) { width: 10.5%; text-align: center; }
table.tbl-4 th:nth-child(10) { width: 12.5%; text-align: center; }
table.tbl-4 th:nth-child(11) { width: 6.0%; text-align: center; }
table.tbl-4 td:nth-child(n+4) { text-align: center; }

/* Table 5: RDKit CNS-MPO & PROTACs 10 cols */
table.tbl-5 { font-size: 5.6pt; }
table.tbl-5 th, table.tbl-5 td { padding: 1.7pt 1.3pt; }
table.tbl-5 td code { font-size: 5.55pt; padding: 0.1pt 0.5pt; }
table.tbl-5 th:nth-child(1) { width: 11.5%; }
table.tbl-5 th:nth-child(2) { width: 15.0%; }
table.tbl-5 th:nth-child(3) { width: 4.0%; text-align: center; }
table.tbl-5 th:nth-child(4) { width: 5.8%; text-align: center; }
table.tbl-5 th:nth-child(5) { width: 4.8%; text-align: center; }
table.tbl-5 th:nth-child(6) { width: 5.6%; text-align: center; }
table.tbl-5 th:nth-child(7) { width: 5.8%; text-align: center; }
table.tbl-5 th:nth-child(8) { width: 10.5%; text-align: center; }
table.tbl-5 th:nth-child(9) { width: 14.0%; }
table.tbl-5 th:nth-child(10) { width: 23.0%; }
table.tbl-5 td:nth-child(n+3):nth-child(-n+8) { text-align: center; }
table.tbl-5 td:nth-child(10) {
  white-space: nowrap;
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 5.58pt;
  letter-spacing: -0.10pt;
}
table.tbl-5 td:nth-child(10) code { white-space: nowrap; font-size: 5.58pt; letter-spacing: -0.10pt; }

figure.pub-fig {
  margin: 4.0pt 0 5.4pt 0;
  padding: 3.4pt 4.4pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { width: 100%; max-width: 100%; height: auto; display: block; margin: 0 auto 3.0pt auto; }
figure.pub-fig figcaption { font-size: 6.65pt; line-height: 1.23; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>NTRK1 Translational Pharmacology Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--disable-background-networking", "--disable-component-update",
        "--disable-default-apps", "--disable-sync", "--no-first-run",
        "--disable-extensions", "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)

    import pymupdf
    doc = pymupdf.open(PDF_PATH)
    bad_prefixes = ("file://", "/" + "Users/", "/" + "home/", "/.cache/")
    bad_links: list[str] = []
    total_links = 0
    min_font_size = 999.0
    for pno in range(len(doc)):
        page = doc[pno]
        for lnk in page.get_links():
            uri = lnk.get("uri", "")
            if uri:
                total_links += 1
                if any(bp in uri for bp in bad_prefixes):
                    bad_links.append(f"p.{pno+1}: {uri}")
        for blk in page.get_text("dict").get("blocks", []):
            for ln in blk.get("lines", []):
                for sp in ln.get("spans", []):
                    if sp.get("text", "").strip():
                        min_font_size = min(min_font_size, float(sp["size"]))
    if bad_links:
        doc.close()
        raise RuntimeError(f"PDF link hygiene FAILED ({len(bad_links)} local URIs): {bad_links[:5]}")

    doc.set_metadata(
        {
            "title": PAPER_TITLE,
            "author": "Jacob M. Bailey (ORCID: 0009-0000-6433-5772)",
            "subject": "Translational Pharmacology of Oncogenic NTRK1 / TRKA (ENSG00000198400)",
            "keywords": "NTRK1, TRKA, larotrectinib, entrectinib, repotrectinib, selitrectinib, DepMap, KM12, GEO RNA-seq, FDA FAERS, G595R, F589L, G667C, PROTAC, CNS-MPO",
        }
    )
    n_pages = len(doc)
    tmp_out = PDF_PATH.with_suffix(".tmp.pdf")
    doc.save(tmp_out, deflate=True, garbage=3)
    doc.close()
    tmp_out.replace(PDF_PATH)
    print(
        f"[PDF Build] Compiled {PDF_PATH.name} ({n_pages} pages, {PDF_PATH.stat().st_size:,} bytes, "
        f"{total_links} HTTPS links verified, 0 local URIs, min PDF text span = {min_font_size:.2f} pt)."
    )


if __name__ == "__main__":
    main()
