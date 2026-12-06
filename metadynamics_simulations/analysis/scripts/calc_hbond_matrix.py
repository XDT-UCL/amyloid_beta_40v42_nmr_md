# -*- coding: utf-8 -*-
"""
Protein backbone-NH → any-acceptor H-bond presence matrix
(no weights, no frame slicing, no atom slicing).

Assumes the trajectory already contains:
  • all heavy atoms (acceptors searched among these)
  • ONLY protein backbone NH hydrogens (as donors' H)

Outputs (per trajectory part i = 0..9):
  - has_hbond matrix (uint8; shape = n_frames x n_res)  → hbonds_backboneNH_{i}.npz
The per-part matrices are then concatenated over all frames → hbonds_backboneNH_all.npz
"""

import numpy as np
import mdtraj as md

# -----------------------------------------------------------------------------
# CONFIG
# -----------------------------------------------------------------------------

for i in range(0, 10):


    TRAJ_FILE = f'part_{i}.xtc'
    TOP_FILE  = 'ref_heavy_plus_bbH.gro'

    SKIP_FIRST_RESIDUE = True

    # If the .gro lacks explicit bonds, try this fallback finder
    USE_NH_FALLBACK_IF_NO_BONDS = True
    NH_NAME_CANDIDATES = {"H", "HN", "H1", "H2", "H3", "H0", "HT", "HNT"}
    NH_MAX_DIST_NM = 0.13  # ~1.3 Å cutoff for N–H bonding distance in first frame

    # -----------------------------------------------------------------------------
    # 1) Load trajectory (as-is; no slicing)
    # -----------------------------------------------------------------------------
    print("Loading trajectory...")
    traj = md.load(TRAJ_FILE, top=TOP_FILE)
    top = traj.topology
    print(f"Frames: {traj.n_frames}, Atoms: {traj.n_atoms}")

    # -----------------------------------------------------------------------------
    # 2) Map backbone NH donors → residue (global index)
    #    First try explicit bonds; if none, use a robust fallback
    # -----------------------------------------------------------------------------
    def build_nh_from_bonds(topology):
        """Use explicit bonds to find backbone N–H pairs."""
        m = {}
        for a, b in topology.bonds:
            A, B = a, b
            # Normalize so A is N, B is H if this is an N–H pair
            if A.element.symbol == 'H' and B.element.symbol == 'N':
                A, B = B, A
            if A.element.symbol == 'N' and B.element.symbol == 'H':
                if A.is_backbone and A.residue.is_protein:
                    if SKIP_FIRST_RESIDUE and A.residue.index == 0:
                        continue
                    m[(A.index, B.index)] = A.residue.index
        return m

    def build_nh_fallback(topology, traj0):
        """When bonds are missing (common with .gro), guess NH by residue:
        find backbone N; choose closest H with a backbone-H-like name."""
        m = {}
        xyz0 = traj0.xyz[0]  # first frame (nm)
        for r in topology.residues:
            if not r.is_protein:
                continue
            if SKIP_FIRST_RESIDUE and r.index == 0:
                continue
            N_atoms = [a for a in r.atoms if a.name == 'N' and a.element.symbol == 'N' and a.is_backbone]
            if not N_atoms:
                continue
            N = N_atoms[0]
            Hs = [a for a in r.atoms if a.element.symbol == 'H' and a.name in NH_NAME_CANDIDATES]
            if not Hs:
                continue
            best = None
            best_d = 1e9
            for h in Hs:
                d = np.linalg.norm(xyz0[h.index] - xyz0[N.index])
                if d < best_d:
                    best_d, best = d, h
            if best is not None and best_d <= NH_MAX_DIST_NM:
                m[(N.index, best.index)] = r.index
        return m

    nh_to_res = build_nh_from_bonds(top)
    if not nh_to_res and USE_NH_FALLBACK_IF_NO_BONDS:
        print("[info] No NH bonds found from explicit bonds; using fallback...")
        nh_to_res = build_nh_fallback(top, traj)
    if not nh_to_res:
        raise RuntimeError("Could not identify any backbone NH pairs. Check reduced files and naming.")

    # Protein residue list & compaction (skip first if requested)
    protein_res = [r for r in top.residues if r.is_protein]
    if SKIP_FIRST_RESIDUE and len(protein_res) > 0:
        protein_res = protein_res[1:]
    n_res = len(protein_res)
    res_global_to_row = {r.index: i for i, r in enumerate(protein_res)}
    print(f"Protein residues considered: {n_res}")

    # -----------------------------------------------------------------------------
    # 3) H-bonds on full traj (donors restricted by nh_to_res; acceptors = ANY heavy atom)
    # -----------------------------------------------------------------------------
    print("Computing H-bonds on full trajectory...")
    hb_per_frame = md.wernet_nilsson(traj, exclude_water=False, periodic=False)

    # -----------------------------------------------------------------------------
    # 4) Build (frames x residues) 0/1 matrix (by donor NH residue), no weights
    # -----------------------------------------------------------------------------
    has_hbond = np.zeros((traj.n_frames, n_res), dtype=np.uint8)

    # Use nh_to_res directly (indices are unchanged; we didn't slice)
    for f, hbonds in enumerate(hb_per_frame):
        for d_idx, h_idx, a_idx in hbonds:
            # (d_idx, h_idx) should match (N, H) for a backbone NH donor
            res_global = nh_to_res.get((int(d_idx), int(h_idx)))
            if res_global is None:
                continue
            row = res_global_to_row.get(res_global)
            if row is None:
                continue
            has_hbond[f, row] = 1

    print(f"has_hbond shape: {has_hbond.shape} (frames x residues)")

    # -----------------------------------------------------------------------------
    # 5) Save results for later analysis
    # -----------------------------------------------------------------------------
    # Main matrix (uint8). Load later with: np.load('hbonds_backboneNH_all.npz')['has_hbond']
    np.savez_compressed(f"hbonds_backboneNH_{i}.npz", has_hbond=has_hbond)

    print("Saved:")
    print(f"  - hbonds_backboneNH_{i}.npz  (has_hbond matrix)")




# Concatenate per-part hydrogen bond .npz files into a single array (frames × residues).

N_PARTS = 10

all_parts = []

for i in range(0, N_PARTS):
    fn = f"hbonds_backboneNH_{i}.npz"
    print(f"Loading {fn} ...")
    data = np.load(fn)
    arr = data["has_hbond"]
    all_parts.append(arr)
    print(f"  shape = {arr.shape}")

# Concatenate along frames (axis=0)
has_hbond_full = np.concatenate(all_parts, axis=0)
print("Final shape:", has_hbond_full.shape)

# Save combined result
np.savez_compressed("hbonds_backboneNH_all.npz", has_hbond=has_hbond_full)
print("Saved hbonds_backboneNH_all.npz")