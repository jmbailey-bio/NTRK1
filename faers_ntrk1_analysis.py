#!/usr/bin/env python3
"""Pillar 3: 27-Quarter FDA FAERS ASCII QDE (2020Q1-2026Q3) & Verbatim 2026 DailyMed SPL Audit
for Tumor-Agnostic TRK Inhibitors (Larotrectinib, Entrectinib, Repotrectinib).

Methodology & Hardened Pharmacovigilance Safeguards:
  1. Streams all 27 quarterly FDA FAERS ASCII Quarterly Data Extract (QDE) ZIPs (2020Q1-2026Q3):
     - Exact FDA case-level deduplication matching every '*DELET*.txt' member across all 27
       quarters (60,429 deleted cases purged from 9,840,368 -> canonical N = 9,779,939 unique
       surviving cases; retaining latest caseversion -> fda_dt -> primaryid).
     - Strict exclusion of ROLE_COD == 'DN' (Drug Not Administered).
     - Explicit INDI.indi_drug_seq -> DRUG.drug_seq (Primary Suspect) linkage verification.
  2. Multi-strata confounding control addressing ROS1/ALK cross-indication bias and pediatric biology:
     - Global_FAERS (N = 9,779,939),
     - Solid_Tumor_Oncology,
     - Non_NSCLC_Solid_TRK (removes ROS1/ALK NSCLC indication confounding),
     - NSCLC_Only (isolates ROS1/ALK/NTRK lung cancer cases),
     - Pediatric_Oncology (age < 18 yr; pediatric TRKA fracture & TRKB weight-gain audit),
     - Monotherapy_Only (single active non-DN drug sensitivity).
  3. Evaluates 16 clinically anchored MedDRA PT clusters spanning on-target TRKA/B/C neurologic,
     proprioceptive, metabolic, skeletal-fracture, and withdrawal-flare toxicities vs off-target /
     molecule-specific CHF, QTc/arrhythmia, hyperuricemia, hepatotoxicity, myalgia/CPK, and vision.
  4. Strictly disjoint (0-overlap) head-to-head active-comparator contrasts (including 2024-2026Q3
     contemporaneous Weber-bias control and within-drug Pediatric vs Adult contrasts), plus
     co-reporting DDIs (CYP3A4 inhibitors, CNS depressants/opioids, QTc drugs) with strict
     calendar-validated both-bounds THER date overlap forensics and Statin & Levothyroxine
     negative controls, full 95% CIs, WHO-UMC IC025, and raw-float Benjamini-Hochberg FDR q.
  5. Verbatim 2026 NIH DailyMed FDA SPL XML download & verification (<versionNumber> == spl_version,
     non-empty <setId>) for VITRAKVI (larotrectinib), ROZLYTREK (entrectinib), and AUGTYRO
     (repotrectinib).

100% portable: uses Path(__file__).resolve().parent and .cache/faers_zips/ + .cache/labels/.
"""

from __future__ import annotations

import calendar
import datetime as dt
import json
import math
import re
import ssl
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache"
QDE_DIR = CACHE_DIR / "faers_zips"
LABEL_DIR = CACHE_DIR / "labels"
QDE_DIR.mkdir(parents=True, exist_ok=True)
LABEL_DIR.mkdir(parents=True, exist_ok=True)

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

QUARTERS = [
    f"{yr}q{q}"
    for yr in range(2020, 2027)
    for q in range(1, 5)
    if not (yr == 2026 and q > 3)
]

FDA_QDE_URL_TMPL = "https://fis.fda.gov/content/Exports/faers_ascii_{q}.zip"


def fetch_api_json(url: str, cache_path: Path | None = None) -> dict[str, Any] | None:
    """Resilient JSON fetch with explicit OpenFDA NOT_FOUND->None vs RuntimeError on real errors."""
    if cache_path is not None and cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))
    req = urllib.request.Request(url, headers={"User-Agent": "NTRK1-Translational-Pharmacology/1.0"})
    try:
        with urllib.request.urlopen(req, context=SSL_CTX, timeout=45) as resp:
            obj = json.loads(resp.read().decode("utf-8"))
        if cache_path is not None:
            cache_path.write_text(json.dumps(obj, indent=2), encoding="utf-8")
        time.sleep(0.25)
        return obj
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")
        if exc.code == 404 and "NOT_FOUND" in body and "ENDPOINT_NOT_FOUND" not in body:
            return None
        raise RuntimeError(f"API HTTP {exc.code} for {url}: {body[:200]}") from exc


def ensure_qde_zip(q: str) -> Path:
    zp = QDE_DIR / f"faers_ascii_{q}.zip"
    if zp.exists() and zp.stat().st_size > 100_000:
        return zp
    url = FDA_QDE_URL_TMPL.format(q=q)
    req = urllib.request.Request(url, headers={"User-Agent": "NTRK1-Translational-Pharmacology/1.0"})
    with urllib.request.urlopen(req, context=SSL_CTX, timeout=180) as resp:
        zp.write_bytes(resp.read())
    time.sleep(0.3)
    return zp


# ---------------------------------------------------------------------------
# Normalized TRK Inhibitor & Concomitant Drug Matchers (ROLE_COD == 'DN' excluded)
# ---------------------------------------------------------------------------
TRK_DRUG_PATTERNS: dict[str, re.Pattern[str]] = {
    "larotrectinib": re.compile(r"\b(LAROTRECTINIB|VITRAKVI|LOXO-?101|BAY-?2757556)\b"),
    "entrectinib": re.compile(r"\b(ENTRECTINIB|ROZLYTREK|RXDX-?101|NMS-?E628)\b"),
    "repotrectinib": re.compile(r"\b(REPOTRECTINIB|AUGTYRO|TPX-?0005)\b"),
    "selitrectinib": re.compile(r"\b(SELITRECTINIB|LOXO-?195|BAY-?2731954)\b"),
    "taletrectinib": re.compile(r"\b(TALETRECTINIB|IBTROZI|DOVBLERON|DS-?6051B?|AB-?106)\b"),
    "zurletrectinib": re.compile(r"\b(ZURLETRECTINIB|ICP-?723)\b"),
}
DRUG_LIST = list(TRK_DRUG_PATTERNS.keys())
DRUG_BIT = {d: (1 << i) for i, d in enumerate(DRUG_LIST)}

COMED_PATTERNS: dict[str, re.Pattern[str]] = {
    "CYP3A4_Inhib": re.compile(
        r"\b(KETOCONAZOLE|ITRACONAZOLE|POSACONAZOLE|VORICONAZOLE|FLUCONAZOLE|"
        r"CLARITHROMYCIN|ERYTHROMYCIN|RITONAVIR|COBICISTAT|PAXLOVID|NIRMATRELVIR|"
        r"DILTIAZEM|VERAPAMIL|NEFAZODONE|TELITHROMYCIN)\b"
    ),
    "CNS_Depressant_Opioid": re.compile(
        r"\b(MORPHINE|OXYCODONE|HYDROMORPHONE|FENTANYL|TRAMADOL|METHADONE|HYDROCODONE|"
        r"GABAPENTIN|PREGABALIN|LORAZEPAM|ALPRAZOLAM|DIAZEPAM|CLONAZEPAM|ZOLPIDEM|MIDAZOLAM)\b"
    ),
    "QTc_Drug": re.compile(
        r"\b(ONDANSETRON|ZOFRAN|AMIODARONE|CORDARONE|SOTALOL|DOFETILIDE|HALOPERIDOL|"
        r"QUETIAPINE|SEROQUEL|CITALOPRAM|ESCITALOPRAM|LEXAPRO|CLARITHROMYCIN|"
        r"AZITHROMYCIN|LEVOFLOXACIN|MOXIFLOXACIN|CIPROFLOXACIN|FLUCONAZOLE|"
        r"VORICONAZOLE|POSACONAZOLE|DOMPERIDONE|METHADONE)\b"
    ),
    "Statin_NegCtrl": re.compile(
        r"\b(ATORVASTATIN|LIPITOR|ROSUVASTATIN|CRESTOR|SIMVASTATIN|ZOCOR|"
        r"PRAVASTATIN|PRAVACHOL|PITAVASTATIN|LOVASTATIN|FLUVASTATIN)\b"
    ),
    "Levothyroxine_NegCtrl": re.compile(
        r"\b(LEVOTHYROXINE|SYNTHROID|EUTHYROX|LEVOXYL|TIROSINT|L-THYROXINE)\b"
    ),
}
COMED_LIST = list(COMED_PATTERNS.keys())
COMED_BIT = {c: (1 << i) for i, c in enumerate(COMED_LIST)}

# ---------------------------------------------------------------------------
# Validated Indication Stratifiers (Solid Tumor Oncology, NSCLC_Only, Non_NSCLC_Solid_TRK)
# ---------------------------------------------------------------------------
NSCLC_INCLUDE_RE = re.compile(
    r"(NON-SMALL CELL LUNG|LUNG ADENOCARCINOMA|ADENOCARCINOMA OF LUNG|"
    r"LUNG NEOPLASM MALIGNANT|LUNG CANCER|SQUAMOUS CELL CARCINOMA OF LUNG|"
    r"LUNG SQUAMOUS CELL CARCINOMA|ADENOSQUAMOUS CELL LUNG|"
    r"LARGE CELL LUNG|BRONCHOGENIC CARCINOMA|BRONCHIAL CARCINOMA|"
    r"LUNG CARCINOMA|NSCLC|BRONCHIOLOALVEOLAR CARCINOMA|"
    r"ROS1 GENE REARRANGEMENT|ROS1[\-\s]*POSITIVE.*LUNG|ALK[\-\s]*POSITIVE.*LUNG)"
)
NSCLC_FALSE_POS_RE = re.compile(
    r"(BRONCHOALVEOLAR LAVAGE|(?<!NON-)SMALL CELL LUNG|LUNG TRANSPLANT|"
    r"METASTASES TO LUNG|LUNG METASTAS|SECONDARY MALIGNANT NEOPLASM OF LUNG|"
    r"NEUROENDOCRINE TUMOUR OF THE LUNG|CARCINOID.*LUNG)"
)
# Strictly require explicit solid-malignancy terminology (zero bare anatomic organ words)
SOLID_TUMOR_RE = re.compile(
    r"(CANCER|CARCINOMA|SARCOMA|NEOPLASM MALIGNANT|MALIGNANT.*NEOPLASM|ADENOCARCINOMA|"
    r"MELANOMA|GLIOBLASTOMA|GLIOMA|ASTROCYTOMA|MEDULLOBLASTOMA|NEUROBLASTOMA|"
    r"OLIGODENDROGLIOMA|EPENDYMOMA|FIBROSARCOMA|RHABDOMYOSARCOMA|OSTEOSARCOMA|"
    r"CHONDROSARCOMA|LIPOSARCOMA|LEIOMYOSARCOMA|ANGIOSARCOMA|CHOLANGIOCARCINOMA|"
    r"HEPATOCELLULAR|HEPATOBLASTOMA|MESOTHELIOMA|THYMOMA|NEPHROBLASTOMA|WILMS|"
    r"RETINOBLASTOMA|CHORDOMA|GIST|GASTROINTESTINAL STROMAL|MALIGNANT.*TUM|"
    r"SOLID TUM|NEUROENDOCRINE TUM|CARCINOID|PHEOCHROMOCYTOMA|PHAEOCHROMOCYTOMA|"
    r"PARAGANGLIOMA|SEMINOMA|GERM CELL TUM|CHORIOCARCINOMA|TROPHOBLASTIC TUM|"
    r"DESMOPLASTIC SMALL ROUND CELL|RHABDOID TUM|TERATOID|PRIMITIVE NEUROECTODERMAL|"
    r"METASTATIC|METASTASES TO|METASTASIS|MALIGNANCY|NTRK|TRK FUSION|"
    r"ROS1 GENE REARRANGEMENT|ROS1[\-\s]*POSITIVE|ALK[\-\s]*POSITIVE|NSCLC|"
    r"MERKEL CELL CARCINOMA|MESOBLASTIC NEPHROMA|MYOFIBROBLASTIC TUM|"
    r"KAPOSI'?S? SARCOMA|MALIGNANT MENINGIOMA|MENINGIOMA MALIGNANT|ANAPLASTIC MENINGIOMA)"
)
SOLID_EXCLUDE_RE = re.compile(
    r"(BENIGN|CYST|PROPHYLAXIS|SCREENING|\bTEST\b|\bTESTING\b|LAVAGE|TRANSPLANT|"
    r"LEUKAEMIA|LEUKEMIA|LYMPHOMA|MYELOMA|PLASMACYTOMA|MYELODYSPLASTIC|MYELOFIBROSIS|"
    r"MYELOPROLIFERATIVE|POLYCYTHAEMIA|THROMBOCYTHAEMIA|WALDENSTROM|MACROGLOBULINAEMIA|"
    r"HAEMATOLOG|HEMATOLOG|HISTIOCYTOSIS|MASTOCYTOSIS|SEZARY|MYCOSIS FUNGOIDES|"
    r"B-CELL MALIGNANCY|T-CELL MALIGNANCY|TUMOUR LYSIS|TUMOR LYSIS|"
    r"TUMOUR PAIN|TUMOR PAIN|CANCER PAIN|CANCER SURGERY|TUMOUR FEVER|TUMOR FEVER|HYPERCALCAEMIA OF MALIGNANCY|"
    r"ANAEMIA OF MALIGNANT|ANEMIA OF MALIGNANT|PITUITARY|ADENOMA|MYOMA|FIBROID|"
    r"POLYP|HAEMANGIOMA|HEMANGIOMA|LIPOMA|HYPOTHYROID|HYPERTHYROID|THYROIDITIS|"
    r"GOITRE|GOITER|COLITIS|IRRITABLE BOWEL|PANCREATITIS|PROSTATIC HYPERPLASIA|"
    r"ENDOMETRIOSIS|BREAST FEEDING|ASTHMA|COPD|PULMONARY FIBROSIS|PULMONARY HYPERTENSION|"
    r"PNEUMONIA|TUBERCULOSIS|REFLUX|ULCER|INTERSTITIAL LUNG|NEUROGENIC BLADDER|"
    r"GRAFT VERSUS HOST|NON-MALIGNANT|MALIGNANT HYPERTENSION|MALIGNANT HYPERTHERMIA|"
    r"NEUROLEPTIC MALIGNANT|MALIGNANT OTITIS)"
)


def classify_indi_term(ipt: str) -> tuple[bool, bool]:
    """Classify an uppercase MedDRA INDI_PT into (is_solid_oncology, is_nsclc_or_lung)."""
    is_ns = bool(NSCLC_INCLUDE_RE.search(ipt) and not NSCLC_FALSE_POS_RE.search(ipt))
    is_sol = bool(is_ns or (SOLID_TUMOR_RE.search(ipt) and not SOLID_EXCLUDE_RE.search(ipt)))
    return (is_sol, is_ns)


def run_indication_unit_tests() -> None:
    """Positive & negative unit tests guarding against NSCLC substring and non-cancer leaks."""
    pos_nsclc = [
        "NON-SMALL CELL LUNG CANCER",
        "NON-SMALL CELL LUNG CANCER METASTATIC",
        "NON-SMALL CELL LUNG CANCER STAGE IV",
        "LUNG ADENOCARCINOMA",
        "LUNG NEOPLASM MALIGNANT",
        "LUNG SQUAMOUS CELL CARCINOMA STAGE IV",
        "BRONCHIAL CARCINOMA",
        "ROS1 GENE REARRANGEMENT",
    ]
    pos_non_nsclc_solid = [
        "SMALL CELL LUNG CANCER",
        "THYROID CANCER",
        "NTRK GENE FUSION CANCER",
        "NTRK GENE FUSION POSITIVE",
        "CONGENITAL FIBROSARCOMA",
        "GASTROINTESTINAL STROMAL TUMOUR",
        "TESTICULAR CANCER",
        "MALIGNANT CONNECTIVE TISSUE NEOPLASM",
        "METASTASES TO LUNG",
        "GLIOBLASTOMA",
    ]
    neg_non_solid = [
        "GASTROOESOPHAGEAL REFLUX DISEASE",
        "GASTRIC ULCER",
        "INTERSTITIAL LUNG DISEASE",
        "NEUROGENIC BLADDER",
        "HYPERTONIC BLADDER",
        "THYROID DISORDER",
        "COLONOSCOPY",
        "LUNG TRANSPLANT",
        "PLASMA CELL MYELOMA",
        "DIFFUSE LARGE B-CELL LYMPHOMA",
        "ACUTE MYELOID LEUKAEMIA",
        "TUMOUR LYSIS SYNDROME",
        "PITUITARY TUMOUR",
        "HYPERCALCAEMIA OF MALIGNANCY",
        "MALIGNANT HYPERTENSION",
        "CANCER PAIN",
        "CANCER SURGERY",
        "PRODUCT USED FOR UNKNOWN INDICATION",
    ]
    for term in pos_nsclc:
        sol, ns = classify_indi_term(term)
        assert sol and ns, f"Expected NSCLC=(True,True) for '{term}', got {(sol, ns)}"
    for term in pos_non_nsclc_solid:
        sol, ns = classify_indi_term(term)
        assert sol and not ns, f"Expected Non-NSCLC Solid=(True,False) for '{term}', got {(sol, ns)}"
    for term in neg_non_solid:
        sol, ns = classify_indi_term(term)
        assert (not sol) and (not ns), f"Expected Non-Oncology=(False,False) for '{term}', got {(sol, ns)}"

# ---------------------------------------------------------------------------
# 16 Clinically Anchored MedDRA PT Clusters
# ---------------------------------------------------------------------------
DIZZINESS_STRICT_NOFALL_PTS = {
    "DIZZINESS", "DIZZINESS POSTURAL", "DIZZINESS EXERTIONAL", "VERTIGO",
    "VERTIGO POSITIONAL", "ATAXIA", "BALANCE DISORDER", "GAIT DISTURBANCE",
    "COORDINATION ABNORMAL", "CEREBELLAR SYNDROME",
}
DIZZINESS_ATAXIA_PTS = DIZZINESS_STRICT_NOFALL_PTS | {"FALL", "PRESYNCOPE"}
COGNITIVE_CONFUSION_PTS = {
    "COGNITIVE DISORDER", "MEMORY IMPAIRMENT", "AMNESIA", "CONFUSIONAL STATE",
    "MENTAL STATUS CHANGES", "HALLUCINATION", "HALLUCINATION, VISUAL",
    "HALLUCINATION, AUDITORY", "SPEECH DISORDER", "DYSARTHRIA", "APHASIA",
    "DISTURBANCE IN ATTENTION", "SOMNOLENCE", "DELIRIUM", "DEPRESSION",
    "MOOD ALTERED", "MOOD SWINGS", "ANXIETY", "IRRITABILITY", "INSOMNIA",
    "SLEEP DISORDER", "PSYCHOTIC DISORDER", "DELUSION", "AGITATION",
    "MENTAL IMPAIRMENT", "THINKING ABNORMAL", "DISORIENTATION",
}
NEUROPATHY_PARESTHESIA_PTS = {
    "PARAESTHESIA", "PARESTHESIA", "PERIPHERAL SENSORY NEUROPATHY",
    "NEUROPATHY PERIPHERAL", "HYPOAESTHESIA", "HYPOESTHESIA", "DYSAESTHESIA",
    "POLYNEUROPATHY", "SENSORY DISTURBANCE", "PARAESTHESIA ORAL", "BURNING SENSATION",
    "PERIPHERAL MOTOR NEUROPATHY", "NEURALGIA", "HYPERAESTHESIA", "ALLODYNIA",
}
DYSGEUSIA_PTS = {"DYSGEUSIA", "AGEUSIA", "HYPOGEUSIA", "TASTE DISORDER", "HYPERGEUSIA"}
WEIGHT_GAIN_PTS = {"WEIGHT INCREASED", "INCREASED APPETITE", "HYPERPHAGIA", "OBESITY", "OVERWEIGHT"}
# Strictly explicit withdrawal / rebound PTs (HYPERAESTHESIA & ALLODYNIA moved to sensory neuropathy + broad pain flare)
STRICT_WITHDRAWAL_PTS = {
    "DRUG WITHDRAWAL SYNDROME", "WITHDRAWAL SYNDROME", "REBOUND EFFECT",
    "DRUG WITHDRAWAL HEADACHE", "DRUG WITHDRAWAL CONVULSIONS",
}
WITHDRAWAL_PAIN_FLARE_PTS = STRICT_WITHDRAWAL_PTS | {
    "HYPERAESTHESIA", "ALLODYNIA",
    "PAIN", "ARTHRALGIA", "BONE PAIN", "MUSCULOSKELETAL PAIN", "BACK PAIN",
    "PAIN IN EXTREMITY", "NECK PAIN", "MYALGIA", "GENERALIZED PAIN",
}
TRK_CNS_COMPOSITE_PTS = (
    DIZZINESS_ATAXIA_PTS | COGNITIVE_CONFUSION_PTS | NEUROPATHY_PARESTHESIA_PTS | DYSGEUSIA_PTS | WEIGHT_GAIN_PTS
)
FRACTURE_RE = re.compile(r"\b(FRACTURE|OSTEOPOROSIS|OSTEOPENIA)\b")
CHF_PTS = {
    "CARDIAC FAILURE", "CARDIAC FAILURE CONGESTIVE", "CARDIAC FAILURE ACUTE",
    "CARDIAC FAILURE CHRONIC", "LEFT VENTRICULAR DYSFUNCTION",
    "EJECTION FRACTION DECREASED", "CARDIOMYOPATHY", "CARDIOGENIC SHOCK",
    "PULMONARY OEDEMA", "ACUTE PULMONARY OEDEMA", "VENTRICULAR DYSFUNCTION",
}
QTC_ARRHYTHMIA_PTS = {
    "ELECTROCARDIOGRAM QT PROLONGED", "LONG QT SYNDROME", "TORSADE DE POINTES",
    "BRADYCARDIA", "SINUS BRADYCARDIA", "HEART RATE DECREASED",
    "ATRIOVENTRICULAR BLOCK", "ATRIOVENTRICULAR BLOCK COMPLETE",
    "ATRIOVENTRICULAR BLOCK SECOND DEGREE", "ATRIOVENTRICULAR BLOCK FIRST DEGREE",
    "SYNCOPE", "VENTRICULAR TACHYCARDIA", "VENTRICULAR FIBRILLATION", "CARDIAC ARREST",
}
HYPERURICEMIA_PTS = {"HYPERURICAEMIA", "HYPERURICEMIA", "BLOOD URIC ACID INCREASED", "GOUT", "GOUTY ARTHRITIS"}
HEPATO_PTS = {
    "ALANINE AMINOTRANSFERASE INCREASED", "ASPARTATE AMINOTRANSFERASE INCREASED",
    "TRANSAMINASES INCREASED", "HEPATIC ENZYME INCREASED", "LIVER FUNCTION TEST INCREASED",
    "LIVER FUNCTION TEST ABNORMAL", "HEPATIC FUNCTION ABNORMAL", "HEPATOTOXICITY",
    "DRUG-INDUCED LIVER INJURY", "LIVER INJURY", "HEPATITIS", "HEPATITIS ACUTE",
    "HEPATITIS FULMINANT", "HEPATIC FAILURE", "ACUTE HEPATIC FAILURE",
    "BLOOD BILIRUBIN INCREASED", "HYPERBILIRUBINAEMIA", "JAUNDICE",
    "GAMMA-GLUTAMYLTRANSFERASE INCREASED", "HEPATOCELLULAR INJURY",
}
MYALGIA_CPK_PTS = {
    "MYALGIA", "BLOOD CREATINE PHOSPHOKINASE INCREASED", "RHABDOMYOLYSIS",
    "MUSCULAR WEAKNESS", "MYOPATHY", "MYOSITIS", "MUSCLE SPASMS",
}
VISION_PTS = {
    "VISION BLURRED", "VISUAL IMPAIRMENT", "PHOTOPSIA", "DIPLOPIA",
    "VITREOUS FLOATERS", "VISUAL FIELD DEFECT", "VISUAL ACUITY REDUCED",
    "BLINDNESS", "BLINDNESS TRANSIENT", "PHOTOPHOBIA", "OPTIC NEUROPATHY",
    "CHROMATOPSIA", "VISUAL BRIGHTNESS", "HALO VISION", "VISUAL DISTURBANCE",
}
ILD_PTS = {
    "INTERSTITIAL LUNG DISEASE", "PNEUMONITIS", "PULMONARY FIBROSIS",
    "ORGANISING PNEUMONIA", "ACUTE INTERSTITIAL PNEUMONITIS", "LUNG INFILTRATION",
    "ALVEOLITIS", "IDIOPATHIC INTERSTITIAL PNEUMONIA", "RADIATION PNEUMONITIS",
    "EOSINOPHILIC PNEUMONIA", "DIFFUSE ALVEOLAR DAMAGE",
}

AE_CLUSTERS = [
    "TRK_CNS_Neuro_Composite",
    "Dizziness_Ataxia_Balance",
    "Dizziness_Strict_NoFall",
    "Cognitive_Confusion_Delirium",
    "Peripheral_Neuropathy_Paresthesia",
    "Dysgeusia_Taste",
    "Weight_Gain_Hyperphagia",
    "Skeletal_Fractures",
    "TRK_Withdrawal_Pain_Flare",
    "Strict_Withdrawal_Syndrome",
    "Congestive_Heart_Failure",
    "QTc_Arrhythmia_Syncope",
    "Hyperuricemia_Gout",
    "Hepatotoxicity_Transaminitis",
    "Myalgia_CPK_Elevation",
    "Vision_Disorders",
    "ILD_Pneumonitis",
]
AE_BIT = {ae: (1 << i) for i, ae in enumerate(AE_CLUSTERS)}


def pt_to_ae_mask(pt_u: str) -> int:
    m = 0
    if pt_u in TRK_CNS_COMPOSITE_PTS:
        m |= AE_BIT["TRK_CNS_Neuro_Composite"]
    if pt_u in DIZZINESS_ATAXIA_PTS:
        m |= AE_BIT["Dizziness_Ataxia_Balance"]
    if pt_u in DIZZINESS_STRICT_NOFALL_PTS:
        m |= AE_BIT["Dizziness_Strict_NoFall"]
    if pt_u in COGNITIVE_CONFUSION_PTS:
        m |= AE_BIT["Cognitive_Confusion_Delirium"]
    if pt_u in NEUROPATHY_PARESTHESIA_PTS:
        m |= AE_BIT["Peripheral_Neuropathy_Paresthesia"]
    if pt_u in DYSGEUSIA_PTS:
        m |= AE_BIT["Dysgeusia_Taste"]
    if pt_u in WEIGHT_GAIN_PTS:
        m |= AE_BIT["Weight_Gain_Hyperphagia"]
    if FRACTURE_RE.search(pt_u):
        m |= AE_BIT["Skeletal_Fractures"]
    if pt_u in WITHDRAWAL_PAIN_FLARE_PTS:
        m |= AE_BIT["TRK_Withdrawal_Pain_Flare"]
    if pt_u in STRICT_WITHDRAWAL_PTS:
        m |= AE_BIT["Strict_Withdrawal_Syndrome"]
    if pt_u in CHF_PTS:
        m |= AE_BIT["Congestive_Heart_Failure"]
    if pt_u in QTC_ARRHYTHMIA_PTS:
        m |= AE_BIT["QTc_Arrhythmia_Syncope"]
    if pt_u in HYPERURICEMIA_PTS:
        m |= AE_BIT["Hyperuricemia_Gout"]
    if pt_u in HEPATO_PTS:
        m |= AE_BIT["Hepatotoxicity_Transaminitis"]
    if pt_u in MYALGIA_CPK_PTS:
        m |= AE_BIT["Myalgia_CPK_Elevation"]
    if pt_u in VISION_PTS:
        m |= AE_BIT["Vision_Disorders"]
    if pt_u in ILD_PTS:
        m |= AE_BIT["ILD_Pneumonitis"]
    return m


def find_zip_member(zf: zipfile.ZipFile, prefix: str) -> str | None:
    pu = prefix.upper()
    for name in zf.namelist():
        base = Path(name).name.upper()
        if base.startswith(pu) and base.endswith(".TXT"):
            return name
    return None


def find_delete_members(zf: zipfile.ZipFile) -> list[str]:
    return [name for name in zf.namelist() if "DELET" in name.upper() and name.upper().endswith(".TXT")]


def parse_age_years(age_str: str, cod: str) -> float | None:
    try:
        val = float(age_str)
    except Exception:
        return None
    c = cod.upper().strip()
    if c == "YR":
        return val if 0 <= val <= 120 else None
    if c == "MON":
        return val / 12.0 if 0 <= val <= 1440 else None
    if c == "WK":
        return val / 52.1775 if 0 <= val <= 6260 else None
    if c == "DY":
        return val / 365.25 if 0 <= val <= 43830 else None
    if c == "DEC":
        return val * 10.0 if 0 <= val <= 12 else None
    return None


def parse_valid_yyyymmdd(s: str) -> dt.date | None:
    s = s.strip()
    if len(s) != 8 or not s.isdigit():
        return None
    y, m, d = int(s[0:4]), int(s[4:6]), int(s[6:8])
    if y < 1990 or y > 2027 or m < 1 or m > 12:
        return None
    if d < 1 or d > calendar.monthrange(y, m)[1]:
        return None
    return dt.date(y, m, d)


def compute_2x2_metrics(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    n = a + b + c + d
    if n == 0 or (a + b) == 0 or (c + d) == 0:
        return {
            "a": a, "b": b, "c": c, "d": d,
            "pct_exposed": np.nan, "pct_comparator": np.nan,
            "ror": np.nan, "ror_ci_low": np.nan, "ror_ci_high": np.nan,
            "prr": np.nan, "ic": np.nan, "ic025": np.nan, "fisher_p": np.nan,
        }
    pct_e = 100.0 * a / (a + b)
    pct_c = 100.0 * c / (c + d)
    if a == 0 or b == 0 or c == 0 or d == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(ror) - 1.959963984540054 * se)
    ci_hi = math.exp(math.log(ror) + 1.959963984540054 * se)
    prr = (aa / (aa + bb)) / (cc / (cc + dd))
    n11 = float(a)
    e11 = float(a + b) * float(a + c) / float(n)
    ic = math.log2((n11 + 0.5) / (e11 + 0.5))
    ic025 = ic - 3.3 * ((n11 + 0.5) ** -0.5) - 2.0 * ((n11 + 0.5) ** -1.5)
    _, fp = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    return {
        "a": a, "b": b, "c": c, "d": d,
        "pct_exposed": round(pct_e, 3),
        "pct_comparator": round(pct_c, 3),
        "ror": round(ror, 4),
        "ror_ci_low": round(ci_lo, 4),
        "ror_ci_high": round(ci_hi, 4),
        "prr": round(prr, 4),
        "ic": round(ic, 4),
        "ic025": round(ic025, 4),
        "fisher_p": float(fp),
    }


def bh_fdr(pvals: list[float]) -> list[float]:
    arr = np.asarray(pvals, dtype=float)
    out = np.full(len(arr), np.nan)
    valid = np.where(~np.isnan(arr))[0]
    if len(valid) == 0:
        return out.tolist()
    vp = arr[valid]
    order = np.argsort(vp)
    m = len(vp)
    adj = np.empty(m, dtype=float)
    prev = 1.0
    for r_rev in range(m - 1, -1, -1):
        rank = r_rev + 1
        val = min(prev, vp[order[r_rev]] * m / rank)
        adj[order[r_rev]] = val
        prev = val
    out[valid] = np.clip(adj, 0.0, 1.0)
    return out.tolist()


# ---------------------------------------------------------------------------
# Verbatim 2026 NIH DailyMed FDA SPL XML Audit (VITRAKVI, ROZLYTREK, AUGTYRO)
# ---------------------------------------------------------------------------
DAILYMED_TARGETS = [
    ("larotrectinib", "VITRAKVI", "0c8ca614-58b2-4aa4-83d3-0387a8f782fd"),
    ("entrectinib", "ROZLYTREK", "c7c71b0c-2549-4495-86b6-c2807fa54908"),
    ("repotrectinib", "AUGTYRO", "fb526827-40ba-4462-94cf-179ae3b0cb8a"),
]


def audit_dailymed_labels() -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    ns = {"hl7": "urn:hl7-org:v3"}
    for generic, brand, setid in DAILYMED_TARGETS:
        meta_path = LABEL_DIR / f"{brand}_spl_meta.json"
        xml_path = LABEL_DIR / f"{brand}_{setid}.xml"
        meta_url = f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json?setid={setid}"
        meta = fetch_api_json(meta_url, meta_path)
        assert meta is not None and meta.get("data"), f"Missing DailyMed metadata for {brand}"
        rec = meta["data"][0]
        api_ver = str(rec.get("spl_version", ""))
        pub_date = str(rec.get("published_date", ""))

        if not xml_path.exists() or xml_path.stat().st_size < 1000:
            xml_url = f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{setid}.xml"
            req = urllib.request.Request(xml_url, headers={"User-Agent": "NTRK1-Translational-Pharmacology/1.0"})
            with urllib.request.urlopen(req, context=SSL_CTX, timeout=60) as resp:
                xml_path.write_bytes(resp.read())
            time.sleep(0.25)

        root = ET.fromstring(xml_path.read_bytes())
        vn_el = root.find("hl7:versionNumber", ns)
        xml_ver = vn_el.attrib.get("value", "") if vn_el is not None else ""
        sid_el = root.find("hl7:setId", ns)
        xml_setid = sid_el.attrib.get("root", "") if sid_el is not None else ""
        assert xml_ver and xml_ver == api_ver, f"{brand} XML versionNumber ({xml_ver}) != API ({api_ver})"
        assert xml_setid and xml_setid.lower() == setid.lower(), f"{brand} XML setId ({xml_setid}) != {setid}"

        eff_el = root.find("hl7:effectiveTime", ns)
        eff_time = eff_el.attrib.get("value", "") if eff_el is not None else ""

        boxed_titles: list[str] = []
        warn_titles: list[str] = []
        # All warn_* flags are strictly scoped to Section 5 Warnings & Precautions (LOINC 43685-7)
        flags = {k: False for k in [
            "warn_cns", "warn_skeletal_fractures", "warn_hepatotoxicity", "warn_chf",
            "warn_qtc_arrhythmia", "warn_hyperuricemia", "warn_vision", "warn_myalgia_cpk",
            "warn_ild", "warn_weight_gain", "warn_withdrawal",
            "adr_weight_gain_any_section", "adr_neuropathy_any_section",
            "adr_withdrawal_any_section", "label_cyp3a4_ddi",
        ]}

        full_doc_u = " ".join(" ".join(root.itertext()).split()).upper()
        flags["adr_weight_gain_any_section"] = any(
            k in full_doc_u for k in ["WEIGHT INCREASED", "INCREASED WEIGHT", "WEIGHT GAIN", "HYPERPHAGIA"]
        )
        flags["adr_neuropathy_any_section"] = any(
            k in full_doc_u for k in ["NEUROPATHY", "PARESTHESIA", "PARAESTHESIA"]
        )
        flags["adr_withdrawal_any_section"] = any(
            k in full_doc_u for k in ["WITHDRAWAL", "DISCONTINUATION SYMPTOM", "PAIN FLARE", "REBOUND"]
        )
        flags["label_cyp3a4_ddi"] = "STRONG CYP3A" in full_doc_u or "CYP3A4 INHIBITOR" in full_doc_u

        trial_fx_note = ""
        for sec in root.findall(".//hl7:section", ns):
            code_el = sec.find("hl7:code", ns)
            code_val = code_el.attrib.get("code", "") if code_el is not None else ""
            if code_val == "34066-1":
                boxed_titles.append(" ".join(" ".join(sec.itertext()).split())[:240])
            elif code_val == "43685-7":
                for sub in sec.findall(".//hl7:section", ns):
                    t_el = sub.find("hl7:title", ns)
                    if t_el is not None:
                        tt = " ".join(" ".join(t_el.itertext()).split())
                        if tt and tt not in warn_titles:
                            warn_titles.append(tt)
                        if "FRACTURE" in tt.upper():
                            stxt = " ".join(" ".join(sub.itertext()).split())
                            trial_fx_note = stxt[:260]
                fw = " ".join(" ".join(sec.itertext()).split()).upper()
                flags["warn_cns"] = any(k in fw for k in ["CENTRAL NERVOUS SYSTEM", "CNS EFFECTS", "CNS ADVERSE"])
                flags["warn_skeletal_fractures"] = "SKELETAL FRACTURE" in fw
                flags["warn_hepatotoxicity"] = "HEPATOTOXICITY" in fw
                flags["warn_chf"] = "CONGESTIVE HEART FAILURE" in fw
                flags["warn_qtc_arrhythmia"] = any(
                    k in fw for k in ["VENTRICULAR ARRHYTHMIAS", "QT INTERVAL PROLONGATION", "QTC INTERVAL PROLONGATION", "QT PROLONGATION"]
                )
                flags["warn_hyperuricemia"] = "HYPERURICEMIA" in fw
                flags["warn_vision"] = any(k in fw for k in ["VISION DISORDER", "VISUAL EFFECTS"])
                flags["warn_myalgia_cpk"] = any(k in fw for k in ["MYALGIA", "CREATINE PHOSPHOKINASE"])
                flags["warn_ild"] = any(k in fw for k in ["INTERSTITIAL LUNG DISEASE", "PNEUMONITIS"])
                flags["warn_weight_gain"] = any(k in fw for k in ["WEIGHT INCREASED", "INCREASED WEIGHT", "WEIGHT GAIN", "HYPERPHAGIA"])
                flags["warn_withdrawal"] = any(k in fw for k in ["WITHDRAWAL", "DISCONTINUATION SYMPTOM", "PAIN FLARE", "REBOUND"])

        rows.append({
            "generic_name": generic,
            "brand_name": brand,
            "dailymed_setid": xml_setid,
            "spl_version_verified": xml_ver,
            "published_date": pub_date,
            "effective_time": eff_time,
            "has_boxed_warning": bool(boxed_titles),
            "section5_warning_subsections": " | ".join(warn_titles),
            "section5_fracture_excerpt": trial_fx_note,
            **flags,
        })
    df = pd.DataFrame(rows)
    df.to_csv(BASE_DIR / "faers_ntrk1_label_audit.csv", index=False)
    return df


def main() -> None:
    t0 = time.time()
    run_indication_unit_tests()
    print("[Unit Tests] Passed all positive & negative oncology/NSCLC indication classifier unit tests.")
    label_df = audit_dailymed_labels()
    print(f"[Labels] Verified {len(label_df)} verbatim 2026 NIH DailyMed SPL XMLs (<versionNumber> & <setId> matched).")

    zip_paths = [(q, ensure_qde_zip(q)) for q in QUARTERS]

    # -----------------------------------------------------------------------
    # PASS 1: Deduplicate all 27 QDEs (DEMO + every '*DELET*.txt')
    # -----------------------------------------------------------------------
    deleted_cases: set[str] = set()
    delete_members_loaded: list[str] = []
    # caseid -> (caseversion_int, fda_dt_int, pid_int, year_int, age_yrs_or_None, sex_str)
    best_case: dict[str, tuple[int, int, int, int, float | None, str]] = {}

    for q, zp in zip_paths:
        q_year = int(q[:4])
        with zipfile.ZipFile(zp, "r") as zf:
            for del_mem in find_delete_members(zf):
                delete_members_loaded.append(f"{zp.name}:{del_mem}")
                with zf.open(del_mem) as f:
                    for raw_line in f:
                        cid = raw_line.decode("utf-8", errors="replace").strip()
                        if cid and cid.isdigit():
                            deleted_cases.add(cid)

            demo_mem = find_zip_member(zf, "DEMO")
            assert demo_mem is not None, f"Missing DEMO in {zp.name}"
            with zf.open(demo_mem) as f:
                hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                i_pid = hdr.index("primaryid")
                i_cid = hdr.index("caseid")
                i_ver = hdr.index("caseversion")
                i_fda = hdr.index("fda_dt")
                i_age = hdr.index("age")
                i_acod = hdr.index("age_cod")
                i_sex = hdr.index("sex") if "sex" in hdr else hdr.index("gndr_cod")
                for raw_line in f:
                    parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= max(i_pid, i_cid, i_ver, i_fda, i_sex):
                        continue
                    cid = parts[i_cid]
                    try:
                        pid = int(parts[i_pid])
                        ver = int(parts[i_ver]) if parts[i_ver].isdigit() else 0
                        fdt = int(parts[i_fda][:8]) if len(parts[i_fda]) >= 8 and parts[i_fda][:8].isdigit() else 0
                    except Exception:
                        continue
                    prev = best_case.get(cid)
                    if prev is None or (ver, fdt, pid) > (prev[0], prev[1], prev[2]):
                        yr = int(str(fdt)[:4]) if fdt >= 20000101 else q_year
                        if yr < 2020 or yr > 2026:
                            yr = q_year
                        age_y = parse_age_years(parts[i_age], parts[i_acod]) if len(parts) > i_acod else None
                        sex = parts[i_sex].strip().upper()
                        best_case[cid] = (ver, fdt, pid, yr, age_y, sex)

    n_pre_delete = len(best_case)
    n_deleted_removed = 0
    for cid in deleted_cases:
        if best_case.pop(cid, None) is not None:
            n_deleted_removed += 1

    n_cases = len(best_case)
    pid_to_idx: dict[int, int] = {}
    case_year = np.zeros(n_cases, dtype=np.int16)
    case_age = np.full(n_cases, np.nan, dtype=np.float32)
    case_sex = np.zeros(n_cases, dtype=np.int8)

    for idx, rec in enumerate(best_case.values()):
        pid_to_idx[rec[2]] = idx
        case_year[idx] = rec[3]
        if rec[4] is not None:
            case_age[idx] = rec[4]
        if rec[5] == "F":
            case_sex[idx] = 1
        elif rec[5] == "M":
            case_sex[idx] = 2
    del best_case
    print(
        f"[Pass 1] Pre-delete={n_pre_delete:,}, purged={n_deleted_removed:,} deleted cases "
        f"(catalog={len(deleted_cases):,}, files={len(delete_members_loaded)}) -> "
        f"canonical N={n_cases:,} unique surviving cases ({time.time()-t0:.1f}s)."
    )

    # Dense numpy bitmask arrays (~100 MB total for 9.78M cases)
    ps_drug_mask = np.zeros(n_cases, dtype=np.uint16)
    any_drug_mask = np.zeros(n_cases, dtype=np.uint16)
    comed_mask = np.zeros(n_cases, dtype=np.uint16)
    active_drug_count = np.zeros(n_cases, dtype=np.uint16)
    ae_mask = np.zeros(n_cases, dtype=np.uint32)
    outc_mask = np.zeros(n_cases, dtype=np.uint8)
    has_solid_indi = np.zeros(n_cases, dtype=np.bool_)
    has_ps_linked_solid_indi = np.zeros(n_cases, dtype=np.bool_)
    has_ps_linked_nsclc_indi = np.zeros(n_cases, dtype=np.bool_)
    trk_ps_solid_mask = np.zeros(n_cases, dtype=np.uint16)
    trk_ps_nsclc_mask = np.zeros(n_cases, dtype=np.uint16)

    trk_drug_seqs: dict[int, set[str]] = defaultdict(set)
    trk_ps_drug_seqs: dict[int, set[str]] = defaultdict(set)
    comed_drug_seqs: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    trk_indi_by_drug: dict[str, Counter[str]] = defaultdict(Counter)
    trk_reac_by_drug: dict[str, Counter[str]] = defaultdict(Counter)

    indi_cache: dict[str, tuple[bool, bool]] = {}
    drug_cache: dict[str, tuple[int, int]] = {}
    reac_cache: dict[str, int] = {}

    def classify_indi(ipt: str) -> tuple[bool, bool]:
        hit = indi_cache.get(ipt)
        if hit is not None:
            return hit
        res = classify_indi_term(ipt)
        indi_cache[ipt] = res
        return res

    def classify_drug(dtxt: str) -> tuple[int, int]:
        hit = drug_cache.get(dtxt)
        if hit is not None:
            return hit
        t_bits = 0
        for dname, pat in TRK_DRUG_PATTERNS.items():
            if pat.search(dtxt):
                t_bits |= DRUG_BIT[dname]
        c_bits = 0
        for cname, pat in COMED_PATTERNS.items():
            if pat.search(dtxt):
                c_bits |= COMED_BIT[cname]
        res = (t_bits, c_bits)
        drug_cache[dtxt] = res
        return res

    # -----------------------------------------------------------------------
    # PASS 2: Stream DRUG, INDI (with indi_drug_seq -> PS linkage), REAC, OUTC
    # -----------------------------------------------------------------------
    for q, zp in zip_paths:
        with zipfile.ZipFile(zp, "r") as zf:
            q_ps_seqs: dict[int, set[str]] = defaultdict(set)
            q_trk_ps_seq_bits: dict[tuple[int, str], int] = defaultdict(int)

            drug_mem = find_zip_member(zf, "DRUG")
            if drug_mem:
                with zf.open(drug_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_seq = hdr.index("drug_seq")
                    i_role = hdr.index("role_cod")
                    i_dn = hdr.index("drugname")
                    i_ai = hdr.index("prod_ai") if "prod_ai" in hdr else i_dn
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_seq, i_role, i_dn):
                            continue
                        role = parts[i_role].strip().upper()
                        if role == "DN":
                            continue
                        cidx = pid_to_idx.get(int(parts[i_pid])) if parts[i_pid].isdigit() else None
                        if cidx is None:
                            continue
                        if active_drug_count[cidx] < 65000:
                            active_drug_count[cidx] += 1
                        seq = parts[i_seq].strip()
                        if role == "PS":
                            q_ps_seqs[cidx].add(seq)
                        dtxt = (parts[i_dn] + " " + (parts[i_ai] if len(parts) > i_ai else "")).upper()
                        t_bits, c_bits = classify_drug(dtxt)
                        if t_bits:
                            any_drug_mask[cidx] |= t_bits
                            if role == "PS":
                                ps_drug_mask[cidx] |= t_bits
                                trk_ps_drug_seqs[cidx].add(seq)
                                q_trk_ps_seq_bits[(cidx, seq)] |= t_bits
                            trk_drug_seqs[cidx].add(seq)
                        if c_bits:
                            comed_mask[cidx] |= c_bits

            indi_mem = find_zip_member(zf, "INDI")
            if indi_mem:
                with zf.open(indi_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_iseq = hdr.index("indi_drug_seq")
                    i_pt = hdr.index("indi_pt")
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_iseq, i_pt):
                            continue
                        cidx = pid_to_idx.get(int(parts[i_pid])) if parts[i_pid].isdigit() else None
                        if cidx is None:
                            continue
                        ipt = parts[i_pt].strip().upper()
                        if not ipt:
                            continue
                        is_sol, is_ns = classify_indi(ipt)
                        iseq = parts[i_iseq].strip()
                        if is_sol:
                            has_solid_indi[cidx] = True
                            if iseq in q_ps_seqs.get(cidx, ()):
                                has_ps_linked_solid_indi[cidx] = True
                            tb = q_trk_ps_seq_bits.get((cidx, iseq), 0)
                            if tb:
                                trk_ps_solid_mask[cidx] |= tb
                        if is_ns:
                            if iseq in q_ps_seqs.get(cidx, ()):
                                has_ps_linked_nsclc_indi[cidx] = True
                            tb = q_trk_ps_seq_bits.get((cidx, iseq), 0)
                            if tb:
                                trk_ps_nsclc_mask[cidx] |= tb
            del q_ps_seqs
            del q_trk_ps_seq_bits

            reac_mem = find_zip_member(zf, "REAC")
            if reac_mem:
                with zf.open(reac_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_pt = hdr.index("pt")
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= i_pt:
                            continue
                        cidx = pid_to_idx.get(int(parts[i_pid])) if parts[i_pid].isdigit() else None
                        if cidx is None:
                            continue
                        pt_u = parts[i_pt].strip().upper()
                        m = reac_cache.get(pt_u)
                        if m is None:
                            m = pt_to_ae_mask(pt_u)
                            reac_cache[pt_u] = m
                        if m:
                            ae_mask[cidx] |= m

            outc_mem = find_zip_member(zf, "OUTC")
            if outc_mem:
                with zf.open(outc_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_oc = hdr.index("outc_cod")
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= i_oc:
                            continue
                        cidx = pid_to_idx.get(int(parts[i_pid])) if parts[i_pid].isdigit() else None
                        if cidx is None:
                            continue
                        oc = parts[i_oc].strip().upper()
                        if oc == "DE":
                            outc_mask[cidx] |= 1
                        elif oc == "HO":
                            outc_mask[cidx] |= 2

    # Build clean stratum masks (strictly enforce PS-sequence-linked solid & NSCLC indications)
    global_mask = np.ones(n_cases, dtype=np.bool_)
    solid_mask = has_ps_linked_solid_indi
    nsclc_mask = solid_mask & has_ps_linked_nsclc_indi
    non_nsclc_solid_mask = solid_mask & (~has_ps_linked_nsclc_indi)
    pediatric_onc_mask = solid_mask & (~np.isnan(case_age)) & (case_age < 18.0)
    monotherapy_mask = (active_drug_count == 1)
    solid_monotherapy_mask = solid_mask & monotherapy_mask

    def drug_exposed_mask(dname: str, sname: str, smask: np.ndarray) -> np.ndarray:
        """Enforce drug-specific PS-to-indication linkage in oncology strata."""
        bit = DRUG_BIT[dname]
        base = smask & ((ps_drug_mask & bit) != 0)
        if sname in ("Solid_Tumor_Oncology", "Non_NSCLC_Solid_TRK", "Pediatric_Oncology", "Solid_Tumor_Monotherapy"):
            base = base & ((trk_ps_solid_mask & bit) != 0)
        if sname == "Non_NSCLC_Solid_TRK":
            base = base & ((trk_ps_nsclc_mask & bit) == 0)
        elif sname == "NSCLC_Only":
            base = base & ((trk_ps_nsclc_mask & bit) != 0)
        return base

    print(
        f"[Pass 2] Complete ({time.time()-t0:.1f}s). Strata N: Global={int(global_mask.sum()):,}, "
        f"Solid_Onc(PS-linked)={int(solid_mask.sum()):,}, Non_NSCLC_Solid={int(non_nsclc_solid_mask.sum()):,}, "
        f"NSCLC_Only={int(nsclc_mask.sum()):,}, Pediatric_Onc(<18y)={int(pediatric_onc_mask.sum()):,}, "
        f"Monotherapy={int(monotherapy_mask.sum()):,}."
    )

    # -----------------------------------------------------------------------
    # PASS 3: Targeted THER date overlap & indication audit ONLY on TRK cases
    # -----------------------------------------------------------------------
    trk_case_set = set(np.where(any_drug_mask > 0)[0].tolist())
    ther_intervals: dict[int, dict[str, tuple[dt.date, dt.date]]] = defaultdict(dict)
    for q, zp in zip_paths:
        with zipfile.ZipFile(zp, "r") as zf:
            drug_mem = find_zip_member(zf, "DRUG")
            if drug_mem:
                with zf.open(drug_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid, i_seq, i_role, i_dn = hdr.index("primaryid"), hdr.index("drug_seq"), hdr.index("role_cod"), hdr.index("drugname")
                    i_ai = hdr.index("prod_ai") if "prod_ai" in hdr else i_dn
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_role, i_dn) or parts[i_role].strip().upper() == "DN":
                            continue
                        if not parts[i_pid].isdigit():
                            continue
                        cidx = pid_to_idx.get(int(parts[i_pid]))
                        if cidx not in trk_case_set:
                            continue
                        dtxt = (parts[i_dn] + " " + (parts[i_ai] if len(parts) > i_ai else "")).upper()
                        seq = parts[i_seq].strip()
                        for cname, pat in COMED_PATTERNS.items():
                            if pat.search(dtxt):
                                comed_drug_seqs[cidx][cname].add(seq)

            ther_mem = find_zip_member(zf, "THER")
            if ther_mem:
                with zf.open(ther_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid, i_seq, i_st, i_en = hdr.index("primaryid"), hdr.index("dsg_drug_seq"), hdr.index("start_dt"), hdr.index("end_dt")
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_seq, i_st, i_en) or not parts[i_pid].isdigit():
                            continue
                        cidx = pid_to_idx.get(int(parts[i_pid]))
                        if cidx not in trk_case_set:
                            continue
                        d1 = parse_valid_yyyymmdd(parts[i_st])
                        d2 = parse_valid_yyyymmdd(parts[i_en])
                        if d1 is not None and d2 is not None and d1 <= d2:
                            ther_intervals[cidx][parts[i_seq].strip()] = (d1, d2)

            indi_mem = find_zip_member(zf, "INDI")
            if indi_mem:
                with zf.open(indi_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid, i_iseq, i_pt = hdr.index("primaryid"), hdr.index("indi_drug_seq"), hdr.index("indi_pt")
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_iseq, i_pt) or not parts[i_pid].isdigit():
                            continue
                        cidx = pid_to_idx.get(int(parts[i_pid]))
                        if cidx not in trk_case_set:
                            continue
                        if parts[i_iseq].strip() in trk_ps_drug_seqs.get(cidx, ()):
                            ipt = parts[i_pt].strip().upper()
                            if ipt:
                                for dname in ["larotrectinib", "entrectinib", "repotrectinib", "taletrectinib"]:
                                    if (ps_drug_mask[cidx] & DRUG_BIT[dname]) != 0:
                                        trk_indi_by_drug[dname][ipt] += 1

            reac_mem = find_zip_member(zf, "REAC")
            if reac_mem:
                with zf.open(reac_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid, i_pt = hdr.index("primaryid"), hdr.index("pt")
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= i_pt or not parts[i_pid].isdigit():
                            continue
                        cidx = pid_to_idx.get(int(parts[i_pid]))
                        if cidx not in trk_case_set:
                            continue
                        pt_u = parts[i_pt].strip().upper()
                        if pt_u:
                            for dname in ["larotrectinib", "entrectinib", "repotrectinib", "taletrectinib"]:
                                if (ps_drug_mask[cidx] & DRUG_BIT[dname]) != 0:
                                    trk_reac_by_drug[dname][pt_u] += 1

    print(f"[Pass 3] THER & PS-linked indication forensics complete ({time.time()-t0:.1f}s).")

    # -----------------------------------------------------------------------
    # 1. Cohort Demographics & Pediatric / Indication Composition
    # -----------------------------------------------------------------------
    demo_rows: list[dict[str, Any]] = []
    for dname in DRUG_LIST:
        bit = DRUG_BIT[dname]
        m_ps_g = (ps_drug_mask & bit) != 0
        m_any_g = (any_drug_mask & bit) != 0
        m_ps_sol = drug_exposed_mask(dname, "Solid_Tumor_Oncology", solid_mask)
        m_ps_non_nsclc = drug_exposed_mask(dname, "Non_NSCLC_Solid_TRK", non_nsclc_solid_mask)
        m_ps_nsclc = drug_exposed_mask(dname, "NSCLC_Only", nsclc_mask)
        m_ps_ped = m_ps_g & (~np.isnan(case_age)) & (case_age < 18.0)
        m_ps_mono = m_ps_g & monotherapy_mask

        n_ps_g = int(m_ps_g.sum())
        ages = case_age[m_ps_g]
        ages = ages[~np.isnan(ages)]
        sex = case_sex[m_ps_g]
        ksex = int((sex > 0).sum())
        de_g = int(((outc_mask[m_ps_g] & 1) != 0).sum())
        ho_g = int(((outc_mask[m_ps_g] & 2) != 0).sum())
        de_sol = int(((outc_mask[m_ps_sol] & 1) != 0).sum())
        n_sol = int(m_ps_sol.sum())

        demo_rows.append({
            "drug": dname,
            "n_ps_global": n_ps_g,
            "n_any_role_global": int(m_any_g.sum()),
            "n_ps_solid_oncology": n_sol,
            "n_ps_non_nsclc_solid": int(m_ps_non_nsclc.sum()),
            "n_ps_nsclc_only": int(m_ps_nsclc.sum()),
            "pct_ps_nsclc_among_solid": round(100.0 * int(m_ps_nsclc.sum()) / n_sol, 2) if n_sol else np.nan,
            "n_ps_pediatric_lt18": int(m_ps_ped.sum()),
            "pct_ps_pediatric_of_known_age": round(100.0 * int(m_ps_ped.sum()) / len(ages), 2) if len(ages) else np.nan,
            "n_ps_monotherapy": int(m_ps_mono.sum()),
            "median_age_yr": round(float(np.median(ages)), 1) if len(ages) else np.nan,
            "age_iqr_yr": f"{float(np.percentile(ages, 25)):.1f}-{float(np.percentile(ages, 75)):.1f}" if len(ages) else "",
            "pct_female_known_sex": round(100.0 * float((sex == 1).sum()) / ksex, 2) if ksex else np.nan,
            "death_de_global_n": de_g,
            "death_de_global_pct": round(100.0 * de_g / n_ps_g, 2) if n_ps_g else np.nan,
            "hosp_ho_global_n": ho_g,
            "hosp_ho_global_pct": round(100.0 * ho_g / n_ps_g, 2) if n_ps_g else np.nan,
            "death_de_solid_pct": round(100.0 * de_sol / n_sol, 2) if n_sol else np.nan,
        })
    demo_df = pd.DataFrame(demo_rows)
    demo_df.to_csv(BASE_DIR / "faers_ntrk1_cohort_demographics.csv", index=False)

    # -----------------------------------------------------------------------
    # 2. Multi-Strata Disproportionality (6 Strata x 6 Drugs x 16 AE Clusters)
    # -----------------------------------------------------------------------
    strata = [
        ("Global_FAERS", global_mask),
        ("Solid_Tumor_Oncology", solid_mask),
        ("Non_NSCLC_Solid_TRK", non_nsclc_solid_mask),
        ("NSCLC_Only", nsclc_mask),
        ("Pediatric_Oncology", pediatric_onc_mask),
        ("Monotherapy_Only", monotherapy_mask),
        ("Solid_Tumor_Monotherapy", solid_monotherapy_mask),
    ]
    disp_rows: list[dict[str, Any]] = []
    for sname, smask in strata:
        n_coh = int(smask.sum())
        for dname in ["larotrectinib", "entrectinib", "repotrectinib", "taletrectinib", "selitrectinib"]:
            dmask = drug_exposed_mask(dname, sname, smask)
            n_d = int(dmask.sum())
            if n_d == 0:
                continue
            comp_mask = smask & (~dmask)
            n_comp = int(comp_mask.sum())
            for ae in AE_CLUSTERS:
                amask = (ae_mask & AE_BIT[ae]) != 0
                a = int((dmask & amask).sum())
                b = n_d - a
                c = int((comp_mask & amask).sum())
                d = n_comp - c
                met = compute_2x2_metrics(a, b, c, d)
                disp_rows.append({
                    "cohort": sname,
                    "cohort_total_n": n_coh,
                    "drug": dname,
                    "ae_cluster": ae,
                    "drug_ps_n": n_d,
                    **met,
                })
    disp_df = pd.DataFrame(disp_rows)
    disp_df["q_bh"] = np.nan
    for sname, _ in strata:
        idx_s = disp_df["cohort"] == sname
        if idx_s.any():
            disp_df.loc[idx_s, "q_bh"] = bh_fdr(disp_df.loc[idx_s, "fisher_p"].tolist())
    disp_df.to_csv(BASE_DIR / "faers_ntrk1_disproportionality.csv", index=False)

    # -----------------------------------------------------------------------
    # 3. Strictly Disjoint (0-Overlap) Head-to-Head Active-Comparator Contrasts
    #    + Within-Drug Pediatric (<18y) vs Adult (>=18y) Contrasts (Global & Non-NSCLC)
    # -----------------------------------------------------------------------
    all_key_aes = [
        "TRK_CNS_Neuro_Composite", "Dizziness_Ataxia_Balance", "Dizziness_Strict_NoFall",
        "Cognitive_Confusion_Delirium", "Peripheral_Neuropathy_Paresthesia", "Dysgeusia_Taste",
        "Weight_Gain_Hyperphagia", "Skeletal_Fractures", "TRK_Withdrawal_Pain_Flare",
        "Strict_Withdrawal_Syndrome", "Congestive_Heart_Failure", "QTc_Arrhythmia_Syncope",
        "Hyperuricemia_Gout", "Hepatotoxicity_Transaminitis", "Myalgia_CPK_Elevation",
        "Vision_Disorders", "ILD_Pneumonitis",
    ]
    h2h_specs = [
        ("Larotrectinib_vs_Entrectinib", "Global_FAERS", global_mask, 2020, "larotrectinib", "entrectinib", all_key_aes),
        ("Larotrectinib_vs_Entrectinib", "Solid_Tumor_Oncology", solid_mask, 2020, "larotrectinib", "entrectinib", all_key_aes),
        ("Larotrectinib_vs_Entrectinib", "Non_NSCLC_Solid_TRK", non_nsclc_solid_mask, 2020, "larotrectinib", "entrectinib", all_key_aes),
        ("Larotrectinib_vs_Entrectinib", "Pediatric_Oncology", pediatric_onc_mask, 2020, "larotrectinib", "entrectinib",
         ["TRK_CNS_Neuro_Composite", "Weight_Gain_Hyperphagia", "Skeletal_Fractures", "Hepatotoxicity_Transaminitis", "Congestive_Heart_Failure", "Dizziness_Ataxia_Balance"]),
        ("Larotrectinib_vs_Entrectinib", "Monotherapy_Only", monotherapy_mask, 2020, "larotrectinib", "entrectinib",
         ["TRK_CNS_Neuro_Composite", "Dizziness_Ataxia_Balance", "Peripheral_Neuropathy_Paresthesia", "Dysgeusia_Taste", "Weight_Gain_Hyperphagia", "Skeletal_Fractures", "Strict_Withdrawal_Syndrome", "Congestive_Heart_Failure", "QTc_Arrhythmia_Syncope", "Hepatotoxicity_Transaminitis"]),
        ("Larotrectinib_vs_Entrectinib", "Solid_Tumor_Monotherapy", solid_monotherapy_mask, 2020, "larotrectinib", "entrectinib",
         ["Dizziness_Ataxia_Balance", "Peripheral_Neuropathy_Paresthesia", "Dysgeusia_Taste", "Strict_Withdrawal_Syndrome", "Congestive_Heart_Failure", "QTc_Arrhythmia_Syncope", "Hepatotoxicity_Transaminitis"]),
        ("Repotrectinib_vs_Larotrectinib", "Global_FAERS", global_mask, 2020, "repotrectinib", "larotrectinib", all_key_aes),
        ("Repotrectinib_vs_Larotrectinib_2024_2026Q3", "Global_FAERS", (case_year >= 2024), 2024, "repotrectinib", "larotrectinib", all_key_aes),
        ("Repotrectinib_vs_Larotrectinib_2024_2026Q3", "Solid_Tumor_Oncology", solid_mask & (case_year >= 2024), 2024, "repotrectinib", "larotrectinib", all_key_aes),
        ("Repotrectinib_vs_Entrectinib", "Global_FAERS", global_mask, 2020, "repotrectinib", "entrectinib", all_key_aes),
        ("Repotrectinib_vs_Entrectinib_2024_2026Q3", "Solid_Tumor_Oncology", solid_mask & (case_year >= 2024), 2024, "repotrectinib", "entrectinib", all_key_aes),
        ("Repotrectinib_vs_Entrectinib_2024_2026Q3", "NSCLC_Only", nsclc_mask & (case_year >= 2024), 2024, "repotrectinib", "entrectinib", all_key_aes),
        ("Repotrectinib_vs_Taletrectinib_2024_2026Q3", "NSCLC_Only", nsclc_mask & (case_year >= 2024), 2024, "repotrectinib", "taletrectinib",
         ["Dizziness_Ataxia_Balance", "Dizziness_Strict_NoFall", "Dysgeusia_Taste", "Hepatotoxicity_Transaminitis", "Myalgia_CPK_Elevation", "Strict_Withdrawal_Syndrome"]),
        ("Larotrectinib_vs_Taletrectinib_2024_2026Q3", "Solid_Tumor_Oncology", solid_mask & (case_year >= 2024), 2024, "larotrectinib", "taletrectinib",
         ["TRK_CNS_Neuro_Composite", "Dizziness_Ataxia_Balance", "Dysgeusia_Taste", "Weight_Gain_Hyperphagia", "Skeletal_Fractures", "Strict_Withdrawal_Syndrome", "Hepatotoxicity_Transaminitis"]),
    ]

    h2h_rows: list[dict[str, Any]] = []
    for label, cname, cmask, ymin, da, db, aes in h2h_specs:
        ba, bb = DRUG_BIT[da], DRUG_BIT[db]
        m_a = drug_exposed_mask(da, cname, cmask) & ((any_drug_mask & bb) == 0)
        m_b = drug_exposed_mask(db, cname, cmask) & ((any_drug_mask & ba) == 0)
        assert int((m_a & m_b).sum()) == 0
        na, nb = int(m_a.sum()), int(m_b.sum())
        ov_ex = int((cmask & ((any_drug_mask & ba) != 0) & ((any_drug_mask & bb) != 0)).sum())
        for ae in aes:
            amask = (ae_mask & AE_BIT[ae]) != 0
            a = int((m_a & amask).sum())
            b = na - a
            c = int((m_b & amask).sum())
            d = nb - c
            met = compute_2x2_metrics(a, b, c, d)
            h2h_rows.append({
                "contrast": label,
                "cohort": cname,
                "window": f"{ymin}-2026Q3",
                "group_a": da,
                "group_b": db,
                "ae_cluster": ae,
                "n_group_a_disjoint": na,
                "n_group_b_disjoint": nb,
                "overlap_excluded_n": ov_ex,
                **met,
            })

    # Within-drug Pediatric (<18y) vs Adult (>=18y) contrasts (Global AND indication-restricted Non_NSCLC_Solid_TRK!)
    for dname in ["larotrectinib", "entrectinib"]:
        for coh_lbl, coh_mask in [("Known_Age_Global", global_mask), ("Known_Age_Non_NSCLC_Solid", non_nsclc_solid_mask)]:
            base_d = drug_exposed_mask(dname, "Non_NSCLC_Solid_TRK" if "Non_NSCLC" in coh_lbl else "Global_FAERS", coh_mask)
            m_ped = base_d & (~np.isnan(case_age)) & (case_age < 18.0)
            m_adu = base_d & (~np.isnan(case_age)) & (case_age >= 18.0)
            na, nb = int(m_ped.sum()), int(m_adu.sum())
            for ae in ["Skeletal_Fractures", "Weight_Gain_Hyperphagia", "Hepatotoxicity_Transaminitis",
                       "Dizziness_Ataxia_Balance", "Cognitive_Confusion_Delirium", "Congestive_Heart_Failure",
                       "TRK_Withdrawal_Pain_Flare", "Strict_Withdrawal_Syndrome"]:
                amask = (ae_mask & AE_BIT[ae]) != 0
                a = int((m_ped & amask).sum())
                c = int((m_adu & amask).sum())
                met = compute_2x2_metrics(a, na - a, c, nb - c)
                h2h_rows.append({
                    "contrast": f"Pediatric_vs_Adult_{dname}",
                    "cohort": coh_lbl,
                    "window": "2020-2026Q3",
                    "group_a": f"{dname}_pediatric_lt18",
                    "group_b": f"{dname}_adult_ge18",
                    "ae_cluster": ae,
                    "n_group_a_disjoint": na,
                    "n_group_b_disjoint": nb,
                    "overlap_excluded_n": 0,
                    **met,
                })

    h2h_df = pd.DataFrame(h2h_rows)
    h2h_df["q_bh"] = bh_fdr(h2h_df["fisher_p"].tolist())
    h2h_df.to_csv(BASE_DIR / "faers_ntrk1_head_to_head.csv", index=False)

    # -----------------------------------------------------------------------
    # 4. Co-Reporting DDIs + Calendar-Validated THER Forensics + Negative Controls
    # -----------------------------------------------------------------------
    core3_bits = DRUG_BIT["larotrectinib"] | DRUG_BIT["entrectinib"] | DRUG_BIT["repotrectinib"]
    ddi_specs = [
        ("Core3_TRK_TKIs", core3_bits, "CYP3A4_Inhib", "Hepatotoxicity_Transaminitis", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "CYP3A4_Inhib", "TRK_CNS_Neuro_Composite", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "CYP3A4_Inhib", "QTc_Arrhythmia_Syncope", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "CYP3A4_Inhib", "Congestive_Heart_Failure", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "CYP3A4_Inhib", "Hepatotoxicity_Transaminitis", "Solid_Tumor_Oncology", solid_mask),
        ("Core3_TRK_TKIs", core3_bits, "CNS_Depressant_Opioid", "Dizziness_Ataxia_Balance", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "CNS_Depressant_Opioid", "Cognitive_Confusion_Delirium", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "CNS_Depressant_Opioid", "TRK_CNS_Neuro_Composite", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "CNS_Depressant_Opioid", "Cognitive_Confusion_Delirium", "Solid_Tumor_Oncology", solid_mask),
        ("Core3_TRK_TKIs", core3_bits, "QTc_Drug", "QTc_Arrhythmia_Syncope", "Global_FAERS", global_mask),
        ("Entrectinib", DRUG_BIT["entrectinib"], "QTc_Drug", "QTc_Arrhythmia_Syncope", "Global_FAERS", global_mask),
        ("Larotrectinib", DRUG_BIT["larotrectinib"], "CYP3A4_Inhib", "Hepatotoxicity_Transaminitis", "Global_FAERS", global_mask),
        ("Entrectinib", DRUG_BIT["entrectinib"], "CYP3A4_Inhib", "Congestive_Heart_Failure", "Global_FAERS", global_mask),
        # Negative controls: Statin & Levothyroxine co-reporting
        ("Core3_TRK_TKIs", core3_bits, "Statin_NegCtrl", "Dizziness_Ataxia_Balance", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "Statin_NegCtrl", "Skeletal_Fractures", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "Statin_NegCtrl", "Dysgeusia_Taste", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "Statin_NegCtrl", "Hepatotoxicity_Transaminitis", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "Levothyroxine_NegCtrl", "Dizziness_Ataxia_Balance", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "Levothyroxine_NegCtrl", "Skeletal_Fractures", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "Levothyroxine_NegCtrl", "Dysgeusia_Taste", "Global_FAERS", global_mask),
        ("Core3_TRK_TKIs", core3_bits, "Levothyroxine_NegCtrl", "Hepatotoxicity_Transaminitis", "Global_FAERS", global_mask),
    ]
    ddi_rows: list[dict[str, Any]] = []
    for dlabel, dbits, clabel, ae, sname, smask in ddi_specs:
        cbit = COMED_BIT[clabel]
        base_tki = smask & ((ps_drug_mask & dbits) != 0)
        m_exp = base_tki & ((comed_mask & cbit) != 0)
        m_ref = base_tki & ((comed_mask & cbit) == 0)
        amask = (ae_mask & AE_BIT[ae]) != 0
        a_idx = np.where(m_exp & amask)[0]
        a = len(a_idx)
        b = int(m_exp.sum()) - a
        c = int((m_ref & amask).sum())
        d = int(m_ref.sum()) - c
        met = compute_2x2_metrics(a, b, c, d)

        n_both_valid = 0
        n_overlap = 0
        for ci in a_idx:
            t_map = ther_intervals.get(int(ci), {})
            if not t_map:
                continue
            r_ints = [t_map[s] for s in trk_drug_seqs.get(int(ci), set()) if s in t_map]
            c_ints = [t_map[s] for s in comed_drug_seqs.get(int(ci), {}).get(clabel, set()) if s in t_map]
            if r_ints and c_ints:
                n_both_valid += 1
                if any(max(r1, c1) <= min(r2, c2) for (r1, r2) in r_ints for (c1, c2) in c_ints):
                    n_overlap += 1

        ddi_rows.append({
            "tki_group": dlabel,
            "comed_class": clabel,
            "ae_cluster": ae,
            "cohort": sname,
            "n_tki_plus_comed": int(m_exp.sum()),
            "n_tki_alone": int(m_ref.sum()),
            "ther_ae_cases_both_valid_bounds": n_both_valid,
            "ther_ae_cases_confirmed_overlap": n_overlap,
            **met,
        })
    ddi_df = pd.DataFrame(ddi_rows)
    ddi_df["q_bh"] = bh_fdr(ddi_df["fisher_p"].tolist())
    ddi_df.to_csv(BASE_DIR / "faers_ntrk1_ddi_summary.csv", index=False)

    # -----------------------------------------------------------------------
    # 5. Annual Temporal Reporting Trends (2020-2026Q3) — Weber Launch Audit
    # -----------------------------------------------------------------------
    temp_rows: list[dict[str, Any]] = []
    for yr in range(2020, 2027):
        ymask = case_year == yr
        for dname in ["larotrectinib", "entrectinib", "repotrectinib"]:
            bit = DRUG_BIT[dname]
            m_g = ymask & ((ps_drug_mask & bit) != 0)
            n_g = int(m_g.sum())
            n_cns = int((m_g & ((ae_mask & AE_BIT["TRK_CNS_Neuro_Composite"]) != 0)).sum())
            n_chf = int((m_g & ((ae_mask & AE_BIT["Congestive_Heart_Failure"]) != 0)).sum())
            n_fx = int((m_g & ((ae_mask & AE_BIT["Skeletal_Fractures"]) != 0)).sum())
            n_hep = int((m_g & ((ae_mask & AE_BIT["Hepatotoxicity_Transaminitis"]) != 0)).sum())
            temp_rows.append({
                "year": yr,
                "year_note": "9 months (Q1-Q3)" if yr == 2026 else "Full year",
                "drug": dname,
                "n_ps_global": n_g,
                "n_trk_cns": n_cns,
                "pct_trk_cns": round(100.0 * n_cns / n_g, 2) if n_g else np.nan,
                "n_chf": n_chf,
                "pct_chf": round(100.0 * n_chf / n_g, 2) if n_g else np.nan,
                "n_fractures": n_fx,
                "pct_fractures": round(100.0 * n_fx / n_g, 2) if n_g else np.nan,
                "n_hepato": n_hep,
                "pct_hepato": round(100.0 * n_hep / n_g, 2) if n_g else np.nan,
            })
    temp_df = pd.DataFrame(temp_rows)
    temp_df.to_csv(BASE_DIR / "faers_ntrk1_temporal_trends.csv", index=False)

    # Save audit metadata including PT-level forensics for withdrawal/dysesthesia, QTc/syncope, dizziness
    pt_forensics: dict[str, dict[str, dict[str, int]]] = {}
    for dname in ["larotrectinib", "entrectinib", "repotrectinib", "taletrectinib"]:
        rc = trk_reac_by_drug[dname]
        pt_forensics[dname] = {
            "withdrawal_and_dysesthesia_pts": {
                k: rc[k] for k in sorted(STRICT_WITHDRAWAL_PTS | {"HYPERAESTHESIA", "ALLODYNIA"}) if rc[k] > 0
            },
            "qtc_arrhythmia_syncope_pts": {
                k: rc[k] for k in sorted(QTC_ARRHYTHMIA_PTS) if rc[k] > 0
            },
            "dizziness_fall_presyncope_pts": {
                k: rc[k] for k in sorted(DIZZINESS_ATAXIA_PTS) if rc[k] > 0
            },
        }
    meta_out = {
        "quarters": f"{QUARTERS[0]}-{QUARTERS[-1]} ({len(QUARTERS)} quarters)",
        "delete_files_loaded": len(delete_members_loaded),
        "pre_delete_cases": n_pre_delete,
        "deleted_cases_purged": n_deleted_removed,
        "canonical_surviving_cases": n_cases,
        "strata_counts": {sname: int(smask.sum()) for sname, smask in strata},
        "top_15_ps_linked_indications": {
            d: trk_indi_by_drug[d].most_common(15) for d in ["larotrectinib", "entrectinib", "repotrectinib", "taletrectinib"]
        },
        "pt_level_forensics_global_ps": pt_forensics,
    }
    (CACHE_DIR / "faers_ntrk1_audit_meta.json").write_text(json.dumps(meta_out, indent=2) + "\n", encoding="utf-8")

    print("\n=== PILLAR 3 SUMMARY: NTRK/TRK INHIBITOR FAERS (2020Q1-2026Q3) ===")
    print(demo_df[["drug", "n_ps_global", "n_ps_solid_oncology", "n_ps_non_nsclc_solid", "n_ps_nsclc_only", "pct_ps_nsclc_among_solid", "n_ps_pediatric_lt18", "median_age_yr", "death_de_global_pct"]].to_string(index=False))
    print("\n--- Core4 (incl. Taletrectinib) Solid_Tumor_Oncology Disproportionality ---")
    s_disp = disp_df[(disp_df["cohort"] == "Solid_Tumor_Oncology") & (disp_df["drug"].isin(["larotrectinib", "entrectinib", "repotrectinib", "taletrectinib"]))]
    print(s_disp[["drug", "ae_cluster", "a", "drug_ps_n", "pct_exposed", "ror", "ror_ci_low", "ror_ci_high", "ic025", "q_bh"]].to_string(index=False))
    print("\n--- Significant Head-to-Head & Pediatric-vs-Adult Contrasts (q_bh < 0.05) ---")
    s_h2h = h2h_df[h2h_df["q_bh"] < 0.05]
    print(s_h2h[["contrast", "cohort", "ae_cluster", "a", "n_group_a_disjoint", "c", "n_group_b_disjoint", "ror", "ror_ci_low", "ror_ci_high", "fisher_p", "q_bh"]].to_string(index=False))
    print("\n--- Non-NSCLC Key Contrasts (All rows for Larotrectinib_vs_Entrectinib Non_NSCLC & Pediatric Non_NSCLC) ---")
    nn_h2h = h2h_df[((h2h_df["contrast"] == "Larotrectinib_vs_Entrectinib") & (h2h_df["cohort"].isin(["Non_NSCLC_Solid_TRK", "Pediatric_Oncology", "Solid_Tumor_Monotherapy"]))) | (h2h_df["cohort"] == "Known_Age_Non_NSCLC_Solid")]
    print(nn_h2h[["contrast", "cohort", "ae_cluster", "a", "n_group_a_disjoint", "c", "n_group_b_disjoint", "ror", "ror_ci_low", "ror_ci_high", "fisher_p", "q_bh"]].to_string(index=False))
    print("\n--- PT-Level Forensics (Global PS) ---")
    print(json.dumps(pt_forensics, indent=2))
    print("\n--- 2026 DailyMed SPL XML Audit ---")
    print(label_df[["brand_name", "generic_name", "spl_version_verified", "published_date", "warn_cns", "warn_skeletal_fractures", "warn_chf", "warn_qtc_arrhythmia", "warn_weight_gain", "adr_weight_gain_any_section", "adr_neuropathy_any_section", "adr_withdrawal_any_section"]].to_string(index=False))


if __name__ == "__main__":
    main()
