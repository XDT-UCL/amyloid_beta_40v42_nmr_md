# -*- coding: utf-8 -*-
"""
Per-frame C-terminal β-sheet classification for AB42 with detailed hydrogen-bond analysis.

This script first classifies frames based on simple DSSP 'E' tags.
For frames where ALL target residues are 'E', a deep analysis is performed using
Bio.PDB.DSSP to check the backbone hydrogen-bond partner of each target residue.

Tight (deep) condition - a target residue counts only if it forms a genuine,
reciprocal backbone hydrogen bond whose partner is ANOTHER of the six target
residues:
    - nh_o1 != 0 and o_nh1 != 0 : a real H-bond exists (in Bio.PDB DSSP a relidx
      of 0 is the "no partner" sentinel, so it must be excluded);
    - nh_o1 == o_nh1            : reciprocal partner (antiparallel pair);
    - (resSeq + nh_o1) in the six target residues : the partner is intra-motif,
      i.e. the residue pairs with another of the six.

Labeling Scheme (label_multiclass):
    3 if ALL six are β AND at least one target residue meets the tight condition.
    1 if ALL six are β BUT none meet the tight condition.
    2 if ANY (but not all) are β.
    0 if NONE are β.
"""

import mdtraj as md
import numpy as np
import pandas as pd
import os
import tempfile

# Check for Bio.PDB dependency (required for deep check)
try:
    from Bio.PDB import PDBParser, DSSP
    from Bio.PDB.PDBExceptions import PDBConstructionWarning
    import warnings
    # Suppress warnings from PDBParser for cleaner output
    warnings.simplefilter('ignore', PDBConstructionWarning)
    # Silence the benign "does not seem to be an mmCIF file" UserWarning that
    # Bio.PDB.DSSP emits when it falls back to parsing the PDB input.
    warnings.filterwarnings('ignore', category=UserWarning, module='Bio.PDB.DSSP')

    _BIOPDB_AVAILABLE = True
except ImportError:
    print("FATAL ERROR: The 'Bio' library (Bio.PDB) is required for deep analysis.")
    print("Please install it: pip install biopython")
    _BIOPDB_AVAILABLE = False


# ---------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------

# Please change the base_path to wherever you downloaded the zenodo data
base_path = "../../../zenodo/metadynamics_simulations"

# mkdssp executable. Defaults to "mkdssp" on PATH; override with the MKDSSP
# environment variable (e.g. an absolute path inside a conda environment).
DSSP_EXE = os.environ.get("MKDSSP", "mkdssp")

# Target residues to analyse: L34, M35, V36, V39, V40, I41.
# TARGET_RESSEQ holds the real 1-based residue numbers (resSeq), used by the
# Bio.PDB deep check, which compares against the actual resSeq read from the PDB.
TARGET_RESSEQ = [34, 35, 36, 39, 40, 41]
# TARGET_COLS holds the corresponding 0-based DSSP column indices, used to slice
# the compute_dssp array. Here residue 1 is column 0, so column == resSeq - 1.
TARGET_COLS = [r - 1 for r in TARGET_RESSEQ]   # -> [33, 34, 35, 38, 39, 40]
TARGET_SET = set(TARGET_RESSEQ)

# Temporary path to save single-frame PDBs for Bio.PDB analysis.
# Written to the OS temp directory (portable) and removed at the end of the run.
TEMP_PDB_PATH = os.path.join(tempfile.gettempdir(), "temp_frame_for_dssp.pdb")


output_file = os.path.join(base_path, "ab42_data", "cterm_betasheet_classification_AB42.csv")

# ---------------------------------------------------------------------
# Deep Analysis Function
# ---------------------------------------------------------------------

def check_tight_beta_sheet_condition(pdb_filepath: str, target_resseq: list) -> bool:
    """
    Checks if at least one target residue forms a genuine, reciprocal
    backbone hydrogen bond (NH->O and O->NH) whose partner is another of the
    six target residues.

    If Bio.PDB/DSSP execution fails, this function raises the underlying exception.

    Returns: True if the condition is met for ANY target residue, False otherwise.
    """
    if not _BIOPDB_AVAILABLE:
        raise ImportError("Bio.PDB is unavailable. Cannot run tight condition check.")

    target_set = set(target_resseq)

    # 1. Parse PDB
    parser = PDBParser(QUIET=True)
    # The PDB parser will attempt to read the file; if it fails, it raises an exception
    structure = parser.get_structure("frame", pdb_filepath)
    model = structure[0]

    # 2. Run DSSP (requires the 'mkdssp' executable; see DSSP_EXE)
    # This step is the most fragile and likely to raise the "DSSP failed to produce an output" error
    dssp_analysis = DSSP(model, pdb_filepath, dssp=DSSP_EXE)

    # 3. Iterate residues and check condition
    for key in dssp_analysis.keys():
        # key is (chain_id, res_id). res_id is a tuple like (' ', 33, ' ')
        res_id = key[1]
        resseq = res_id[1]

        if resseq in target_set:
            # DSSP tuple indices: 6 is NH->O_1_relidx, 8 is O->NH_1_relidx
            nh_o1 = dssp_analysis[key][6]
            o_nh1 = dssp_analysis[key][8]

            # Condition:
            #   1. A real H-bond exists in both directions (relidx != 0; a relidx
            #      of 0 is DSSP's "no partner" sentinel and must be excluded).
            #   2. The two offsets are equal -> reciprocal (antiparallel) pair.
            #   3. The partner residue is ONE OF THE SIX target residues -> the
            #      hydrogen bond is intra-motif, not with an unrelated residue.
            partner_resseq = resseq + nh_o1
            if (nh_o1 != 0 and o_nh1 != 0 and nh_o1 == o_nh1
                    and partner_resseq in target_set):
                # Found at least one residue that meets the condition
                return True

    # If loop finishes, the condition was not met for any residue
    return False

# ---------------------------------------------------------------------
# 1) Load trajectory and compute DSSP for ALL frames (Initial Classification)
# ---------------------------------------------------------------------
# Load the AB42 trajectory if it wasn't already provided by the caller
# (e.g. when this script is run inside the analysis notebook).
if 'tab42' not in locals():
    print("Loading AB42 trajectory...")
    tab42 = md.load(f"{base_path}/ab42_data/traj_all-noW-whole.trr",
                    top=f"{base_path}/ab42_data/template.gro")

print("Computing DSSP (all frames, no weights)...")
dssp = md.compute_dssp(tab42, simplified=False)  # shape: (n_frames, n_protein_residues)
n_frames, n_res_dssp = dssp.shape
print(f"DSSP shape: frames={n_frames}, protein_residues={n_res_dssp}")
print(f"Using target residues (resSeq): {TARGET_RESSEQ}")
print(f"Corresponding DSSP column indices: {TARGET_COLS}")

# ---------------------------------------------------------------------
# 2) Build β-sheet mask and per-frame labels
# ---------------------------------------------------------------------
is_beta = (dssp == 'E')  # shape: (frames, residues)

# Extract just the target residues. compute_dssp columns follow topology order,
# so column i corresponds to resSeq i+1 (residue 1 is column 0 in this AB42 system).
# We therefore index with TARGET_COLS (= resSeq - 1), not the raw resSeq values.
is_beta_target = is_beta[:, TARGET_COLS]

# Binary labels (Any/All 'E' tags)
labels_any = is_beta_target.any(axis=1).astype(np.uint8)
labels_all = is_beta_target.all(axis=1).astype(np.uint8)

# Initial Multi-class label (0=None, 1=All, 2=Any but not all)
label_multiclass = np.where(
    labels_all == 1,
    1, # Initial guess: Label 1 if all are beta
    np.where(labels_any == 1, 2, 0) # Label 2 if any are beta, else 0
).astype(np.uint8)

# Identify frames that need deep checking (where initial label is 1)
frames_for_deep_check = np.where(label_multiclass == 1)[0]
print(f"Found {len(frames_for_deep_check)} frames labeled 'ALL β' (label 1) requiring deep hydrogen-bond analysis.")

# ---------------------------------------------------------------------
# 3) Deep Check Loop: Refine Label 1 frames to Label 3
# ---------------------------------------------------------------------

if len(frames_for_deep_check) > 0 and _BIOPDB_AVAILABLE:

    print("Starting deep β-sheet hydrogen-bond analysis...")
    counter = 0
    for frame_idx in frames_for_deep_check:
        try:
            # a) Save the specific frame to a temporary PDB file
            frame = tab42[frame_idx]
            frame.save_pdb(TEMP_PDB_PATH)

            with open(TEMP_PDB_PATH, "r") as f:
                lines = f.readlines()
            if not lines[0].startswith("HEADER"):
                lines.insert(0, "HEADER    GENERATED BY MDTRAJ                     25-OCT-25   XXXX\n")
            with open(TEMP_PDB_PATH, "w") as f:
                f.writelines(lines)

            # b) Perform the deep check (uses real resSeq values in TARGET_RESSEQ)
            tight_condition_met = check_tight_beta_sheet_condition(TEMP_PDB_PATH, TARGET_RESSEQ)

            # c) Update the label if the condition is met
            if tight_condition_met:
                label_multiclass[frame_idx] = 3

            counter += 1

        except Exception as e:
            # Log the specific frame and error, then skip this frame
            print(f"Error encountered during deep check of Frame {frame_idx}. Error: {e}")
            # The label for this frame will remain 1 (ALL β, Loose)

        finally:
            # Optional progress update
            if (counter + 1) % 100 == 0:
                print(f"Processed frame {counter + 1}...")

    # Clean up the temporary PDB file
    if os.path.exists(TEMP_PDB_PATH):
        os.remove(TEMP_PDB_PATH)

# ---------------------------------------------------------------------
# 4) Save outputs (CSV only)
# ---------------------------------------------------------------------
os.makedirs(os.path.dirname(output_file), exist_ok=True)

df_out = pd.DataFrame({
    "frame": np.arange(n_frames, dtype=int),
    "label_any": labels_any,
    "label_all": labels_all,
    "label_multiclass": label_multiclass,
})
df_out.to_csv(output_file, index=False)

# ---------------------------------------------------------------------
# 5) Quick summary
# ---------------------------------------------------------------------
print("\n--- Classification Summary ---")
print(f"Saved results to: {output_file}")
print(f"Total Frames: {n_frames}")
print("-" * 30)

# Calculate final counts based on the updated label_multiclass
count_3 = (label_multiclass == 3).sum()
count_1 = (label_multiclass == 1).sum()
count_2 = (label_multiclass == 2).sum()
count_0 = (label_multiclass == 0).sum()

print(f"Frames label==3 (ALL + Tight): {count_3}")
print(f"Frames label==1 (ALL β, Loose): {count_1}")
print(f"Frames label==2 (ANY β, Not All):     {count_2}")
print(f"Frames label==0 (NONE β):            {count_0}")
print("-" * 30)

if count_3 > 0:
    print(f"Successfully identified frames with the tight β-sheet condition.")
