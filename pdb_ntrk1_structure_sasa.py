#!/usr/bin/env python3
"""Pillar 4: 17-Structure Experimental Human TRKA (NTRK1) & TRKB/TRKC Atomic Atlas:
DFG-in vs DFG-out State, G595R/F589L/G667C Resistance Geometry, True Crystallographic
Symmetry-Mate Lattice-Packing Delta-SASA, and PROTAC Exit-Vector / Surface-Lysine Audit.

Computes directly from experimental RCSB PDB mmCIF coordinates (15 human TRKA [P04629] +
human TRKB [4AT3, Q16620] + human TRKC [6KZD, Q16288]):
  1. Conserved catalytic-site C-alpha Kabsch superposition (gatekeeper/hinge + HRD loop)
     onto 7VKN (G595R TRKA + repotrectinib) and 8J5W (F589L TRKA + Type II A4U).
  2. Quantitative DFG-in vs DFG-out classification (Phe669 CZ -> Lys544 NZ & Glu560 CD).
  3. Direct heavy-atom resistance geometry against experimental 7VKN Arg595 (G595R),
     8J5W Leu589 (F589L), WT Phe589, xDFG Gly667 (G667C steric liability), and Cys656.
  4. 160-point Fibonacci Shrake-Rupley SASA (1.40 A probe) on the isolated kinase monomer
     (Chain A + ligand; excluding zero-occupancy model atoms) AND true crystallographic
     space-group symmetry-mate lattice environment generated via gemmi using exact dynamic
     fractional-coordinate unit-cell bounds, quantifying true non-trivial crystal-packing
     Delta-SASA on ligand exit atoms and lysines.
  5. Strict positive-occupancy resolved-NZ surface lysine audit within 10-25 A (and 30 A)
     of each ligand's top solvent-exposed outward exit vector, disclosing resolution,
     B-factors, and missing loops, plus TRKA vs TRKB/TRKC paralog lysine divergence.

100% portable: uses Path(__file__).resolve().parent and .cache/pdb/.
"""

from __future__ import annotations

import json
import math
import ssl
import time
import urllib.request
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

# 17 experimental RCSB structures:
# (pdb_id, kinase, variant, drug_label, lig_ccd, binding_class, gk_res, sf_res, xdfg_res, dfg_d_res, aloop_start, aloop_end)
STRUCTURES = [
    ("7VKO", "TRKA", "WT",    "Repotrectinib (FDA)",          "7GI", "Type I Macrocycle",     589, 595, 667, 668, 668, 692),
    ("7VKN", "TRKA", "G595R", "Repotrectinib (FDA)",          "7GI", "Type I Macrocycle",     589, 595, 667, 668, 668, 692),
    ("7VKM", "TRKA", "G595R", "Apo G595R",                    None,  "Apo Mutant",            589, 595, 667, 668, 668, 692),
    ("5KVT", "TRKA", "WT",    "Entrectinib (FDA)",            "YMX", "Type I (1st-gen)",      589, 595, 667, 668, 668, 692),
    ("8J5W", "TRKA", "F589L", "A4U (Type II G595R/F589L)",    "A4U", "Type II DFG-out",       589, 595, 667, 668, 668, 692),
    ("8J5X", "TRKA", "G595R", "A4U (Type II G595R/F589L)",    "A4U", "Type II DFG-out",       589, 595, 667, 668, 668, 692),
    ("4YNE", "TRKA", "WT",    "4EK (Laro-class 2-Ph-pyrr)",   "4EK", "Type I (Laro-class)",   589, 595, 667, 668, 668, 692),
    ("4AOJ", "TRKA", "WT",    "AZ-23 (Type I)",               "V4Z", "Type I (1st-gen)",      589, 595, 667, 668, 668, 692),
    ("5WR7", "TRKA", "WT",    "CH7057288 (Type I1/2)",        "RCH", "Type I1/2 DFG-out",     589, 595, 667, 668, 668, 692),
    ("5JFX", "TRKA", "WT",    "PF-06273340 (Phase 1)",        "6K4", "Type II DFG-out",       589, 595, 667, 668, 668, 692),
    ("5JFW", "TRKA", "WT",    "PF-05247452 (1.52 A)",         "6K2", "Type II DFG-out",       589, 595, 667, 668, 668, 692),
    ("4PMP", "TRKA", "WT",    "31W (Type II 1.80 A)",         "31W", "Type II DFG-out",       589, 595, 667, 668, 668, 692),
    ("5KMI", "TRKA", "WT",    "6UE (Allosteric JM DFG-out)",  "6UE", "Type II/JM Allosteric", 589, 595, 667, 668, 668, 692),
    ("6PL1", "TRKA", "WT",    "OOJ (Type II)",                "OOJ", "Type II DFG-out",       589, 595, 667, 668, 668, 692),
    ("4F0I", "TRKA", "WT",    "Apo WT Inactive",              None,  "Apo WT DFG-out",        589, 595, 667, 668, 668, 692),
    ("4AT3", "TRKB", "WT",    "LTI (TRKB Paralog)",           "LTI", "TRKB Paralog Ref",      633, 639, 711, 712, 712, 736),
    ("6KZD", "TRKC", "WT",    "DZ6 (TRKC Type II Paralog)",   "DZ6", "TRKC Paralog Type II",  617, 623, 695, 696, 696, 720),
]

VDW_RADII = {
    "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "B": 1.92,
}
PROBE_RADIUS = 1.40
GK_OFFSETS = list(range(-4, 11))
HRD_OFFSETS = list(range(-2, 7))
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def clean_zero(val: float | int | None, ndigits: int = 3) -> float | None:
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return None
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def fibonacci_sphere(n_pts: int = 160) -> np.ndarray:
    idx = np.arange(n_pts, dtype=float)
    phi = np.arccos(1.0 - 2.0 * (idx + 0.5) / n_pts)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    return np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)


SPHERE_160 = fibonacci_sphere(160)


def compute_sasa_subset(
    target_coords: np.ndarray,
    target_radii: np.ndarray,
    env_coords: np.ndarray,
    env_radii: np.ndarray,
    self_indices_in_env: list[int] | None = None,
) -> np.ndarray:
    """Exact 160-point Fibonacci Shrake-Rupley SASA (A^2, 1.40 A probe)."""
    n_t = len(target_coords)
    out = np.zeros(n_t, dtype=float)
    env_r_ext = env_radii + PROBE_RADIUS
    env_r_ext2 = env_r_ext * env_r_ext
    for i in range(n_t):
        c_i = target_coords[i]
        r_i = target_radii[i] + PROBE_RADIUS
        diffs = env_coords - c_i
        dist2 = np.einsum("ij,ij->i", diffs, diffs)
        cutoff2 = (r_i + env_r_ext) ** 2
        nbr_mask = dist2 < cutoff2
        if self_indices_in_env is not None:
            nbr_mask[self_indices_in_env[i]] = False
        else:
            nbr_mask &= dist2 > 1e-6
        nbr_c = env_coords[nbr_mask]
        nbr_r2 = env_r_ext2[nbr_mask]
        pts = c_i + r_i * SPHERE_160
        if len(nbr_c) == 0:
            frac = 1.0
        else:
            d2 = np.sum((pts[:, None, :] - nbr_c[None, :, :]) ** 2, axis=2)
            buried = np.any(d2 < nbr_r2[None, :], axis=1)
            frac = float(np.mean(~buried))
        out[i] = 4.0 * math.pi * (r_i ** 2) * frac
    return out


def ensure_mmcif(pdb_id: str) -> Path:
    dest = CACHE_DIR / f"{pdb_id}.cif"
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    url = f"https://files.rcsb.org/download/{pdb_id}.cif"
    req = urllib.request.Request(url, headers={"User-Agent": "NTRK1-Translational-Pharmacology/1.0"})
    with urllib.request.urlopen(req, context=SSL_CTX, timeout=60) as resp:
        dest.write_bytes(resp.read())
    time.sleep(0.15)
    return dest


def kabsch_align(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Find rotation R and translation t such that P @ R + t ~ Q."""
    pc = P.mean(axis=0)
    qc = Q.mean(axis=0)
    P0 = P - pc
    Q0 = Q - qc
    H = P0.T @ Q0
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = U @ D @ Vt
    t = qc - pc @ R
    aligned = P @ R + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - Q) ** 2, axis=1))))
    return R, t, rmsd


def get_primary_chain_and_ligand(
    st: gemmi.Structure, lig_ccd: str | None
) -> tuple[gemmi.Chain, gemmi.Residue | None]:
    model = st[0]
    best_chain = None
    best_lig = None
    best_score = -1

    # Find polymer chains and match ligand closest to chain
    poly_chains = [ch for ch in model if len(ch.get_polymer()) >= 150]
    if not poly_chains:
        poly_chains = list(model)

    if lig_ccd is None:
        # Pick longest polymer chain (prefer Chain A)
        poly_chains.sort(key=lambda ch: (0 if ch.name == "A" else 1, -len(ch.get_polymer())))
        return poly_chains[0], None

    # Find all matching ligand residues across all chains in model 0
    cand_ligs: list[tuple[gemmi.Chain, gemmi.Residue]] = []
    for ch in model:
        for res in ch:
            if res.name.strip().upper() == lig_ccd.upper():
                cand_ligs.append((ch, res))
    if not cand_ligs:
        raise RuntimeError(f"Ligand {lig_ccd} not found in {st.name}")

    # Pair Chain A (or first polymer chain) with closest ligand instance
    for ch in poly_chains:
        poly_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in ch.get_polymer() for a in r if a.name == "CA"], dtype=float)
        if len(poly_pts) == 0:
            continue
        for _, lres in cand_ligs:
            l_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in lres if a.element.name != "H"], dtype=float)
            if len(l_pts) == 0:
                continue
            min_d = float(np.min(np.linalg.norm(poly_pts[:, None, :] - l_pts[None, :, :], axis=2)))
            score = (1000 if ch.name == "A" else 500) + len(ch.get_polymer()) - int(min_d * 20)
            if min_d < 8.0 and score > best_score:
                best_score = score
                best_chain = ch
                best_lig = lres

    if best_chain is None:
        return poly_chains[0], cand_ligs[0][1]
    return best_chain, best_lig


def extract_heavy_atoms_from_chain_and_lig(
    chain: gemmi.Chain, lig: gemmi.Residue | None
) -> tuple[np.ndarray, np.ndarray, list[dict[str, Any]]]:
    coords: list[list[float]] = []
    radii: list[float] = []
    meta: list[dict[str, Any]] = []

    for res in chain.get_polymer():
        seen_names: set[str] = set()
        for atom in res:
            el = atom.element.name.upper()
            if el == "H" or atom.occ <= 0.0 or atom.name in seen_names:
                continue
            seen_names.add(atom.name)
            coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
            radii.append(VDW_RADII.get(el, 1.70))
            meta.append({"kind": "protein", "resnum": res.seqid.num, "resname": res.name.strip(), "atom": atom.name.strip(), "elem": el, "bfac": atom.b_iso, "occ": atom.occ})

    if lig is not None:
        seen_l: set[str] = set()
        for atom in lig:
            el = atom.element.name.upper()
            if el == "H" or atom.occ <= 0.0 or atom.name in seen_l:
                continue
            seen_l.add(atom.name)
            coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
            radii.append(VDW_RADII.get(el, 1.70))
            meta.append({"kind": "ligand", "resnum": lig.seqid.num, "resname": lig.name.strip(), "atom": atom.name.strip(), "elem": el, "bfac": atom.b_iso, "occ": atom.occ})

    return np.asarray(coords, dtype=float), np.asarray(radii, dtype=float), meta


def build_crystal_lattice_environment(
    st: gemmi.Structure,
    target_coords: np.ndarray,
    mono_coords: np.ndarray,
    mono_radii: np.ndarray,
    cutoff_ang: float = 14.0,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Generate TRUE crystallographic space-group symmetry mates (plus all other chains in the
    asymmetric unit) within cutoff_ang of target_coords using gemmi UnitCell & SpaceGroup ops."""
    model = st[0]
    asu_coords: list[list[float]] = []
    asu_radii: list[float] = []
    for ch in model:
        for res in ch:
            if res.name.strip().upper() in {"HOH", "WAT", "DOD"}:
                continue
            seen: set[str] = set()
            for atom in res:
                el = atom.element.name.upper()
                if el == "H" or atom.occ <= 0.0 or atom.name in seen:
                    continue
                seen.add(atom.name)
                asu_coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
                asu_radii.append(VDW_RADII.get(el, 1.70))

    asu_c = np.asarray(asu_coords, dtype=float)
    asu_r = np.asarray(asu_radii, dtype=float)

    cell = st.cell
    sg = st.find_spacegroup()
    if sg is None or not cell.is_crystal():
        return mono_coords.copy(), mono_radii.copy(), 0

    t_min = target_coords.min(axis=0) - cutoff_ang
    t_max = target_coords.max(axis=0) + cutoff_ang

    # Start with monomer coords so indices 0..len(mono_coords)-1 are preserved identically!
    env_c_list = [mono_coords]
    env_r_list = [mono_radii]
    n_mate_atoms = 0

    # Convert ASU cartesian to fractional once
    frac_mat = np.array(cell.frac.mat.tolist(), dtype=float)
    frac_vec = np.array([cell.frac.vec.x, cell.frac.vec.y, cell.frac.vec.z], dtype=float)
    orth_mat = np.array(cell.orth.mat.tolist(), dtype=float)
    orth_vec = np.array([cell.orth.vec.x, cell.orth.vec.y, cell.orth.vec.z], dtype=float)
    asu_frac = asu_c @ frac_mat.T + frac_vec

    # Compute exact target fractional bounding box across all 8 Cartesian box corners
    corners = np.array(
        [[x, y, z] for x in (t_min[0], t_max[0]) for y in (t_min[1], t_max[1]) for z in (t_min[2], t_max[2])],
        dtype=float,
    )
    corners_frac = corners @ frac_mat.T + frac_vec
    tf_min = corners_frac.min(axis=0)
    tf_max = corners_frac.max(axis=0)

    # Generate all symmetry images whose fractional bounding box intersects target box
    ops = list(sg.operations())
    for op in ops:
        rot = np.array(op.rot, dtype=float) / float(op.DEN)
        tran = np.array(op.tran, dtype=float) / float(op.DEN)
        base_f = asu_frac @ rot.T + tran
        is_identity = np.allclose(rot, np.eye(3)) and np.allclose(tran, np.zeros(3))
        bf_min = base_f.min(axis=0)
        bf_max = base_f.max(axis=0)
        dx_lo, dx_hi = int(math.floor(tf_min[0] - bf_max[0])), int(math.ceil(tf_max[0] - bf_min[0]))
        dy_lo, dy_hi = int(math.floor(tf_min[1] - bf_max[1])), int(math.ceil(tf_max[1] - bf_min[1]))
        dz_lo, dz_hi = int(math.floor(tf_min[2] - bf_max[2])), int(math.ceil(tf_max[2] - bf_min[2]))
        for dx in range(dx_lo, dx_hi + 1):
            for dy in range(dy_lo, dy_hi + 1):
                for dz in range(dz_lo, dz_hi + 1):
                    shift = np.array([dx, dy, dz], dtype=float)
                    if is_identity and dx == 0 and dy == 0 and dz == 0:
                        # Include other chains in the same ASU (e.g., Chain B in homodimer ASU)
                        cand_c = asu_c
                    else:
                        cand_c = (base_f + shift) @ orth_mat.T + orth_vec
                    # Fast bounding-box cull
                    in_box = np.all((cand_c >= t_min) & (cand_c <= t_max), axis=1)
                    if not np.any(in_box):
                        continue
                    sub_c = cand_c[in_box]
                    sub_r = asu_r[in_box]
                    if is_identity and dx == 0 and dy == 0 and dz == 0:
                        # Remove atoms identical to mono_coords (distance < 0.05 A)
                        keep = np.ones(len(sub_c), dtype=bool)
                        for idx_s in range(len(sub_c)):
                            if np.min(np.sum((mono_coords - sub_c[idx_s]) ** 2, axis=1)) < 0.0025:
                                keep[idx_s] = False
                        sub_c = sub_c[keep]
                        sub_r = sub_r[keep]
                    if len(sub_c) > 0:
                        env_c_list.append(sub_c)
                        env_r_list.append(sub_r)
                        n_mate_atoms += len(sub_c)

    return np.vstack(env_c_list), np.concatenate(env_r_list), n_mate_atoms


def get_res_map(chain: gemmi.Chain) -> dict[int, gemmi.Residue]:
    return {res.seqid.num: res for res in chain.get_polymer()}


def find_motif_resnum(res_map: dict[int, gemmi.Residue], patterns: tuple[str, ...], min_num: int = -9999, max_num: int = 99999) -> int | None:
    nums = sorted(n for n in res_map if min_num <= n <= max_num)
    seq = "".join(AA3_TO_1.get(res_map[n].name.strip(), "X") for n in nums)
    for pat in patterns:
        idx = seq.find(pat)
        if idx >= 0:
            return nums[idx]
    return None


def find_hrd_num(res_map: dict[int, gemmi.Residue], gk_res: int) -> int:
    hit = find_motif_resnum(res_map, ("HRDL", "HRDI", "HRDV", "HRD"), min_num=gk_res + 30)
    if hit is None:
        raise RuntimeError("HRD motif not found")
    return hit


def find_gk_actual(res_map: dict[int, gemmi.Residue], expected_gk: int) -> int:
    """Resolve exact gatekeeper residue number (handles 790-aa vs 796-aa TRKA isoform offset)."""
    # TRKA/B/C hinge motif: FEYM / LEYM / FEYL (gatekeeper is position 0: F589/L589/F633/F617)
    hit = find_motif_resnum(res_map, ("FEYM", "LEYM", "FEYL", "MEYM"), min_num=expected_gk - 15, max_num=expected_gk + 15)
    return hit if hit is not None else expected_gk


def get_ca_anchors(res_map: dict[int, gemmi.Residue], gk_res: int) -> dict[str, np.ndarray]:
    hrd = find_hrd_num(res_map, gk_res)
    out: dict[str, np.ndarray] = {}
    for off in GK_OFFSETS:
        r = res_map.get(gk_res + off)
        if r is not None and r.find_atom("CA", "*") is not None:
            a = r.find_atom("CA", "*")
            out[f"GK{off:+d}"] = np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
    for off in HRD_OFFSETS:
        r = res_map.get(hrd + off)
        if r is not None and r.find_atom("CA", "*") is not None:
            a = r.find_atom("CA", "*")
            out[f"HRD{off:+d}"] = np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
    return out


def atom_pos(res: gemmi.Residue | None, atom_name: str) -> np.ndarray | None:
    if res is None:
        return None
    a = res.find_atom(atom_name, "*")
    if a is None or a.occ <= 0.0:
        return None
    return np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)


def virtual_l_cb_pos(res: gemmi.Residue | None) -> np.ndarray | None:
    """Reconstruct ideal tetrahedral L-amino-acid C-beta position from backbone N, CA, C."""
    n = atom_pos(res, "N")
    ca = atom_pos(res, "CA")
    c = atom_pos(res, "C")
    if n is None or ca is None or c is None:
        return None
    b = ca - n
    cvec = c - ca
    a = np.cross(b, cvec)
    cb = -0.58273431 * a + 0.56802827 * b - 0.54067466 * cvec + ca
    return cb


def main() -> None:
    print("=== Pillar 4: 17-Structure Human TRKA / TRKB / TRKC Atomic Atlas & Crystal-Packing SASA ===")

    # 1. Download all mmCIF structures and load anchor references (7VKN G595R & 8J5W F589L)
    loaded: dict[str, tuple[gemmi.Structure, gemmi.Chain, gemmi.Residue | None, dict[int, gemmi.Residue], dict[str, np.ndarray]]] = {}
    for rec in STRUCTURES:
        pdb_id, kinase, variant, dlabel, lig_ccd, bclass, gk_res, sf_res, xdfg_res, dfg_d, al_s, al_e = rec
        cif_path = ensure_mmcif(pdb_id)
        st = gemmi.read_structure(str(cif_path))
        st.setup_entities()
        ch, lig = get_primary_chain_and_ligand(st, lig_ccd)
        rmap = get_res_map(ch)
        gk_act = find_gk_actual(rmap, gk_res)
        anchors = get_ca_anchors(rmap, gk_act)
        loaded[pdb_id] = (st, ch, lig, rmap, anchors, gk_act)

    # Reference coordinates in 7VKN (G595R) frame
    _, _, _, rmap_7vkn, anc_7vkn, _ = loaded["7VKN"]
    arg595_atoms_7vkn = np.array(
        [[a.pos.x, a.pos.y, a.pos.z] for a in rmap_7vkn[595] if a.element.name != "H" and a.name not in {"N", "CA", "C", "O"}],
        dtype=float,
    )
    # Reference Leu589 side chain from 8J5W aligned into 7VKN frame
    _, _, _, rmap_8j5w, anc_8j5w, _ = loaded["8J5W"]
    common_8j5w = sorted(set(anc_7vkn) & set(anc_8j5w))
    R_8j5w, t_8j5w, rmsd_8j5w = kabsch_align(
        np.array([anc_8j5w[k] for k in common_8j5w]),
        np.array([anc_7vkn[k] for k in common_8j5w]),
    )
    leu589_atoms_ref = np.array(
        [[a.pos.x, a.pos.y, a.pos.z] for a in rmap_8j5w[589] if a.element.name != "H" and a.name not in {"N", "CA", "C", "O"}],
        dtype=float,
    ) @ R_8j5w + t_8j5w

    # Reference WT Phe589 side chain from 7VKO aligned into 7VKN frame
    _, _, _, rmap_7vko, anc_7vko, _ = loaded["7VKO"]
    common_7vko = sorted(set(anc_7vko) & set(anc_7vkn))
    R_7vko, t_7vko, _ = kabsch_align(
        np.array([anc_7vko[k] for k in common_7vko]),
        np.array([anc_7vkn[k] for k in common_7vko]),
    )
    phe589_atoms_ref = np.array(
        [[a.pos.x, a.pos.y, a.pos.z] for a in rmap_7vko[589] if a.element.name != "H" and a.name not in {"N", "CA", "C", "O"}],
        dtype=float,
    ) @ R_7vko + t_7vko

    summary_rows: list[dict[str, Any]] = []
    exit_rows: list[dict[str, Any]] = []
    lysine_rows: list[dict[str, Any]] = []

    for rec in STRUCTURES:
        pdb_id, kinase, variant, dlabel, lig_ccd, bclass, gk_res, sf_res, xdfg_res, dfg_d, al_s, al_e = rec
        st, ch, lig, rmap, anchors, gk_act = loaded[pdb_id]
        iso_shift = gk_act - gk_res

        # Extract crystallographic metadata
        res_ang = clean_zero(st.resolution, 2)
        sg_name = st.spacegroup_hm or "Unknown"
        # Missing activation-loop residues (shifted to structure numbering)
        missing_aloop = [r for r in range(al_s + iso_shift, al_e + iso_shift + 1) if r not in rmap]

        # Kabsch align onto 7VKN
        common_k = sorted(set(anchors) & set(anc_7vkn))
        R, t, align_rmsd = kabsch_align(
            np.array([anchors[k] for k in common_k]),
            np.array([anc_7vkn[k] for k in common_k]),
        )

        # Gold-standard Modi & Dunbrack (PNAS 2019, PMID:30867294) D1/D2 DFG classification:
        #   D1 = dist(alphaC Glu+4 CA [Leu564], DFG Phe CZ [Phe669])
        #   D2 = dist(beta3 Lys CA [Lys544], DFG Phe CZ [Phe669])
        #   DFG-in: D1 <= 11.0 and D2 >= 11.0; DFG-out: D1 > 11.0 and D2 <= 14.0
        dfg_hit = find_motif_resnum(rmap, ("DFGM", "DFGL", "DFG"), min_num=gk_act + 65, max_num=gk_act + 95)
        dfg_d_act = dfg_hit if dfg_hit is not None else (dfg_d + iso_shift)
        xdfg_act = dfg_d_act - 1
        p1 = atom_pos(rmap.get(dfg_d_act + 1), "CZ")
        phe_cz = p1 if p1 is not None else atom_pos(rmap.get(dfg_d_act + 1), "CG")
        lys_ca = atom_pos(rmap.get(gk_act - 45), "CA")
        ec4_ca = atom_pos(rmap.get(gk_act - 25), "CA")
        d1_md = float(np.linalg.norm(phe_cz - ec4_ca)) if (phe_cz is not None and ec4_ca is not None) else np.nan
        d2_md = float(np.linalg.norm(phe_cz - lys_ca)) if (phe_cz is not None and lys_ca is not None) else np.nan
        if pd.isna(d1_md) or pd.isna(d2_md):
            dfg_state = "DFG-disordered"
        elif d1_md <= 11.0 and d2_md >= 11.0:
            dfg_state = "DFG-in"
        elif d1_md > 11.0 and d2_md <= 14.0:
            dfg_state = "DFG-out"
        else:
            dfg_state = "DFG-inter"

        # Extract monomer heavy atoms + ligand heavy atoms
        mono_c, mono_r, mono_meta = extract_heavy_atoms_from_chain_and_lig(ch, lig)
        lig_indices = [i for i, m in enumerate(mono_meta) if m["kind"] == "ligand"]
        prot_b = [m["bfac"] for m in mono_meta if m["kind"] == "protein"]
        mean_prot_b = clean_zero(float(np.mean(prot_b)), 1) if prot_b else None

        # Build true crystal lattice environment
        lat_c, lat_r, n_mate_atoms = build_crystal_lattice_environment(st, mono_c, mono_c, mono_r, cutoff_ang=14.0)

        # Ligand metrics (if holo)
        lig_total_sasa_mono = None
        lig_total_sasa_lat = None
        lig_delta_sasa = None
        top_exit_atom = ""
        top_exit_sasa_mono = None
        top_exit_sasa_lat = None
        d_min_arg595 = None
        d_min_native_arg595 = None
        d_min_leu589 = None
        d_min_phe589 = None
        d_min_g667_ca = None
        d_min_g667_vcb = None
        d_min_c656_sg = None
        mean_lig_b = None
        n_lys_10_25 = 0
        best_lys_str = ""

        if lig is not None and lig_indices:
            lig_c = mono_c[lig_indices]
            lig_r = mono_r[lig_indices]
            lig_m = [mono_meta[i] for i in lig_indices]
            mean_lig_b = clean_zero(float(np.mean([m["bfac"] for m in lig_m])), 1)

            # SASA on monomer vs crystal lattice
            sasa_mono = compute_sasa_subset(lig_c, lig_r, mono_c, mono_r, self_indices_in_env=lig_indices)
            sasa_lat = compute_sasa_subset(lig_c, lig_r, lat_c, lat_r, self_indices_in_env=lig_indices)
            lig_total_sasa_mono = clean_zero(float(np.sum(sasa_mono)), 2)
            lig_total_sasa_lat = clean_zero(float(np.sum(sasa_lat)), 2)
            lig_delta_sasa = clean_zero(float(np.sum(sasa_lat) - np.sum(sasa_mono)), 2)

            # Resistance distances in 7VKN aligned frame
            lig_c_al = lig_c @ R + t
            d_min_arg595 = clean_zero(float(np.min(np.linalg.norm(lig_c_al[:, None, :] - arg595_atoms_7vkn[None, :, :], axis=2))), 2)
            d_min_leu589 = clean_zero(float(np.min(np.linalg.norm(lig_c_al[:, None, :] - leu589_atoms_ref[None, :, :], axis=2))), 2)
            d_min_phe589 = clean_zero(float(np.min(np.linalg.norm(lig_c_al[:, None, :] - phe589_atoms_ref[None, :, :], axis=2))), 2)

            # Native-frame Arg595 distance when G595R is natively crystallized (7VKN, 8J5X)
            sf_res_obj = rmap.get(sf_res + iso_shift)
            if sf_res_obj is not None and sf_res_obj.name.strip().upper() == "ARG":
                nat_arg_pts = np.array(
                    [[a.pos.x, a.pos.y, a.pos.z] for a in sf_res_obj if a.element.name != "H" and a.occ > 0.0 and a.name not in {"N", "CA", "C", "O"}],
                    dtype=float,
                )
                if len(nat_arg_pts) > 0:
                    d_min_native_arg595 = clean_zero(float(np.min(np.linalg.norm(lig_c[:, None, :] - nat_arg_pts[None, :, :], axis=2))), 2)

            # Native-frame distances to xDFG Gly667 CA, virtual L-C-beta, and Cys656 SG (or orthologues)
            g667_ca = atom_pos(rmap.get(xdfg_act), "CA")
            if g667_ca is not None:
                d_min_g667_ca = clean_zero(float(np.min(np.linalg.norm(lig_c - g667_ca, axis=1))), 2)
            g667_vcb = virtual_l_cb_pos(rmap.get(xdfg_act))
            if g667_vcb is not None:
                d_min_g667_vcb = clean_zero(float(np.min(np.linalg.norm(lig_c - g667_vcb, axis=1))), 2)
            c656_sg = atom_pos(rmap.get(xdfg_act - 11), "SG")
            if c656_sg is not None:
                d_min_c656_sg = clean_zero(float(np.min(np.linalg.norm(lig_c - c656_sg, axis=1))), 2)

            # Top 5 solvent-exposed exit atoms per holo structure with bond-based outward vector clearance
            prot_only_c = np.array([mono_c[i] for i, m in enumerate(mono_meta) if m["kind"] == "protein"], dtype=float)
            order_exit = np.argsort(-sasa_mono)
            top_idx_local = int(order_exit[0])
            top_exit_atom = lig_m[top_idx_local]["atom"]
            top_exit_sasa_mono = clean_zero(float(sasa_mono[top_idx_local]), 2)
            top_exit_sasa_lat = clean_zero(float(sasa_lat[top_idx_local]), 2)
            top_exit_pos = lig_c[top_idx_local]

            for rank_e, li in enumerate(order_exit[:5], 1):
                p_a = lig_c[li]
                # Find covalently bonded heavy neighbor(s) within 1.85 A
                dists_l = np.linalg.norm(lig_c - p_a, axis=1)
                bonded = np.where((dists_l > 0.4) & (dists_l < 1.85))[0]
                if len(bonded) > 0:
                    parent_c = lig_c[bonded].mean(axis=0)
                    vec = p_a - parent_c
                    vnorm = np.linalg.norm(vec)
                    uvec = vec / vnorm if vnorm > 1e-6 else np.array([1.0, 0.0, 0.0])
                    # Minimum protein heavy-atom clearance along 3.0-6.0 A ray along exit bond
                    ray_clear = min(
                        float(np.min(np.linalg.norm(prot_only_c - (p_a + step * uvec), axis=1)))
                        for step in (3.0, 4.0, 5.0, 6.0)
                    )
                else:
                    ray_clear = np.nan

                exit_rows.append({
                    "PDB_ID": pdb_id,
                    "Kinase": kinase,
                    "Variant": variant,
                    "Drug_Label": dlabel,
                    "Ligand_CCD": lig_ccd,
                    "DFG_State": dfg_state,
                    "Exit_Rank": rank_e,
                    "Atom_Name": lig_m[li]["atom"],
                    "Element": lig_m[li]["elem"],
                    "Mono_SASA_A2": clean_zero(float(sasa_mono[li]), 2),
                    "Lattice_SASA_A2": clean_zero(float(sasa_lat[li]), 2),
                    "Crystal_Packing_Delta_SASA_A2": clean_zero(float(sasa_lat[li] - sasa_mono[li]), 2),
                    "Ray_3to6A_Min_Protein_Clearance_A": clean_zero(ray_clear, 2),
                    "Atom_B_Factor": clean_zero(lig_m[li]["bfac"], 1),
                })

            # Strict resolved-NZ surface lysine audit within 30 A of top exit atom
            # Compute SASA of all resolved lysine side-chain atoms (CB,CG,CD,CE,NZ) in monomer & lattice
            lys_sc_indices_by_res: dict[int, list[int]] = {}
            lys_nz_pos: dict[int, tuple[np.ndarray, float]] = {}
            for idx_m, mm in enumerate(mono_meta):
                if mm["kind"] == "protein" and mm["resname"] == "LYS":
                    if mm["atom"] not in {"N", "CA", "C", "O"}:
                        lys_sc_indices_by_res.setdefault(mm["resnum"], []).append(idx_m)
                    if mm["atom"] == "NZ":
                        lys_nz_pos[mm["resnum"]] = (mono_c[idx_m], mm["bfac"])

            # Filter lysines that have a strictly resolved NZ within 30 A
            cand_lys = []
            for rnum, (nz_p, nz_b) in sorted(lys_nz_pos.items()):
                dist_exit = float(np.linalg.norm(nz_p - top_exit_pos))
                if dist_exit <= 30.0:
                    cand_lys.append((rnum, dist_exit, nz_b, lys_sc_indices_by_res.get(rnum, [])))

            if cand_lys:
                all_sc_idx = [ix for _, _, _, ixs in cand_lys for ix in ixs]
                sc_sasa_m = compute_sasa_subset(mono_c[all_sc_idx], mono_r[all_sc_idx], mono_c, mono_r, self_indices_in_env=all_sc_idx)
                sc_sasa_l = compute_sasa_subset(mono_c[all_sc_idx], mono_r[all_sc_idx], lat_c, lat_r, self_indices_in_env=all_sc_idx)
                s_map_m = dict(zip(all_sc_idx, sc_sasa_m))
                s_map_l = dict(zip(all_sc_idx, sc_sasa_l))

                valid_10_25 = []
                for rnum, dist_exit, nz_b, ixs in cand_lys:
                    tot_m = float(sum(s_map_m[i] for i in ixs))
                    tot_l = float(sum(s_map_l[i] for i in ixs))
                    in_window = (10.0 <= dist_exit <= 25.0) and (tot_m >= 40.0)
                    if in_window:
                        valid_10_25.append((rnum, dist_exit, tot_m, tot_l))
                    lysine_rows.append({
                        "PDB_ID": pdb_id,
                        "Kinase": kinase,
                        "Variant": variant,
                        "Drug_Label": dlabel,
                        "Top_Exit_Atom": top_exit_atom,
                        "Lys_ResNum": rnum,
                        "NZ_Dist_To_Exit_A": clean_zero(dist_exit, 2),
                        "SC_Mono_SASA_A2": clean_zero(tot_m, 2),
                        "SC_Lattice_SASA_A2": clean_zero(tot_l, 2),
                        "Crystal_Packing_Delta_SASA_A2": clean_zero(tot_l - tot_m, 2),
                        "NZ_B_Factor": clean_zero(nz_b, 1),
                        "Accessible_10_25A_Window": in_window,
                    })
                n_lys_10_25 = len(valid_10_25)
                valid_10_25.sort(key=lambda x: x[1])
                best_lys_str = "; ".join(f"K{r}({d:.1f}A,{sm:.0f}A2)" for r, d, sm, _ in valid_10_25[:4])

        # Also measure total protein monomer vs crystal-lattice burial on a representative conserved surface set
        summary_rows.append({
            "PDB_ID": pdb_id,
            "Kinase": kinase,
            "Variant": variant,
            "Drug_Label": dlabel,
            "Ligand_CCD": lig_ccd or "APO",
            "Binding_Class": bclass,
            "Resolution_A": res_ang,
            "Space_Group": sg_name,
            "Chain_Used": ch.name,
            "Align_RMSD_vs_7VKN_A": clean_zero(align_rmsd, 3),
            "DFG_State": dfg_state,
            "ModiDunbrack_D1_aC4_to_DFGPhe_A": clean_zero(d1_md, 2),
            "ModiDunbrack_D2_b3Lys_to_DFGPhe_A": clean_zero(d2_md, 2),
            "Missing_ALoop_Residues": len(missing_aloop),
            "Mean_Prot_B_Factor": mean_prot_b,
            "Mean_Lig_B_Factor": mean_lig_b,
            "Symmetry_Mate_Atoms_14A": n_mate_atoms,
            "Lig_Total_Mono_SASA_A2": lig_total_sasa_mono,
            "Lig_Total_Lattice_SASA_A2": lig_total_sasa_lat,
            "Lig_Crystal_Packing_Delta_SASA_A2": lig_delta_sasa,
            "Top_Exit_Atom": top_exit_atom,
            "Top_Exit_Mono_SASA_A2": top_exit_sasa_mono,
            "Top_Exit_Lattice_SASA_A2": top_exit_sasa_lat,
            "Min_Dist_7VKN_Arg595_G595R_A": d_min_arg595,
            "Min_Dist_Native_Arg595_A": d_min_native_arg595,
            "Min_Dist_8J5W_Leu589_F589L_A": d_min_leu589,
            "Min_Dist_WT_Phe589_A": d_min_phe589,
            "Min_Dist_xDFG_Gly667_CA_A": d_min_g667_ca,
            "Min_Dist_xDFG_Gly667_VirtualCB_A": d_min_g667_vcb,
            "Min_Dist_Cys656_SG_A": d_min_c656_sg,
            "Accessible_Lys_10_25A_Count": n_lys_10_25,
            "Top_Accessible_Lysines": best_lys_str,
        })

    sum_df = pd.DataFrame(summary_rows)
    exit_df = pd.DataFrame(exit_rows)
    lys_df = pd.DataFrame(lysine_rows)

    sum_df.to_csv(BASE_DIR / "ntrk1_pdb_sasa_summary.csv", index=False)
    exit_df.to_csv(BASE_DIR / "ntrk1_pdb_exit_vectors.csv", index=False)
    lys_df.to_csv(BASE_DIR / "ntrk1_pdb_lysines.csv", index=False)

    print("\n=== 17-Structure TRKA/TRKB/TRKC Summary ===")
    cols = ["PDB_ID", "Kinase", "Variant", "Ligand_CCD", "Resolution_A", "Space_Group", "DFG_State",
            "Lig_Total_Mono_SASA_A2", "Lig_Crystal_Packing_Delta_SASA_A2",
            "Min_Dist_7VKN_Arg595_G595R_A", "Min_Dist_xDFG_Gly667_CA_A", "Accessible_Lys_10_25A_Count"]
    print(sum_df[cols].to_string(index=False))

    print("\n=== Top Crystal-Packing Delta-SASA Effects on Exit Atoms & Surface Lysines ===")
    print("Non-zero ligand crystal-packing Delta-SASA count:", int((sum_df["Lig_Crystal_Packing_Delta_SASA_A2"].fillna(0.0).abs() > 0.01).sum()))
    print("Non-zero lysine crystal-packing Delta-SASA count:", int((lys_df["Crystal_Packing_Delta_SASA_A2"].abs() > 0.01).sum()), "/", len(lys_df))
    print(lys_df.sort_values("Crystal_Packing_Delta_SASA_A2")[["PDB_ID", "Kinase", "Lys_ResNum", "NZ_Dist_To_Exit_A", "SC_Mono_SASA_A2", "SC_Lattice_SASA_A2", "Crystal_Packing_Delta_SASA_A2", "Accessible_10_25A_Window"]].head(15).to_string(index=False))


if __name__ == "__main__":
    main()
