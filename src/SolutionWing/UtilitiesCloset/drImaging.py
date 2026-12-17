"""
Periodic imaging for solution-phase (periodic box) outputs.

OpenMM keeps each molecule whole when it wraps coordinates into the box, but separate molecules
(protein chains, ligands) can end up in different periodic images, i.e. on opposite sides of the box.
These helpers move every solute molecule (one per chain ID, water and ions excluded) to the periodic
image whose centre is closest to the anchor (the largest solute molecule), so multi-chain and
protein-ligand systems stay together for analysis and in endpoint PDB files.
"""
from typing import List, Optional, Sequence

import numpy as np

## residue names treated as solvent (water models and ions); everything else is solute
SOLVENT_RES_NAMES = {"HOH", "WAT", "TIP3", "T3P", "SOL", "OPC", "T4E", "T4D",
                     "NA", "NA+", "CL", "CL-", "K", "K+"}


def solute_groups(chainIds: Sequence[str], resNames: Sequence[str]) -> List[np.ndarray]:
    """
    Groups solute atom indices by chain ID (one group per molecule), largest group first.
    Atoms whose residue name is a water or ion are left out.
    """
    chainIds = np.asarray([str(chainId) for chainId in chainIds])
    isSolute = ~np.isin(np.char.upper(np.asarray([str(resName) for resName in resNames])), list(SOLVENT_RES_NAMES))
    groups = [np.where(isSolute & (chainIds == chainId))[0] for chainId in dict.fromkeys(chainIds[isSolute])]
    groups = [group for group in groups if len(group) > 0]
    return sorted(groups, key=len, reverse=True)


def image_groups_together(positions: np.ndarray, boxVectors: Optional[np.ndarray],
                          groups: List[np.ndarray]) -> np.ndarray:
    """
    Translates each group by whole box vectors so its centre is the periodic image closest to the
    centre of groups[0] (the anchor). Works in any length unit, as long as positions and boxVectors match.

    Args:
        positions: (nAtoms, 3) coordinates, modified in place and returned
        boxVectors: (3, 3) box vectors as rows (a, b, c); nothing is done if None or degenerate
        groups: atom index arrays, the first is the anchor
    """
    if boxVectors is None or len(groups) < 2:
        return positions
    boxVectors = np.asarray(boxVectors, dtype=float)
    if abs(np.linalg.det(boxVectors)) < 1e-12:
        return positions
    inverseBox = np.linalg.inv(boxVectors)
    anchorCentre = positions[groups[0]].mean(axis=0)
    for group in groups[1:]:
        offset = positions[group].mean(axis=0) - anchorCentre
        ## the number of whole box vectors (in fractional coordinates) to move this group back by
        shiftFractional = np.round(offset @ inverseBox)
        if np.any(shiftFractional):
            positions[group] -= shiftFractional @ boxVectors
    return positions


def add_mda_imaging(universe) -> None:
    """
    Adds an on-the-fly transformation to an MDAnalysis Universe so every frame it reads has its solute
    molecules imaged together. Does nothing for trajectories without a periodic box.
    """
    chainIds = getattr(universe.atoms, "chainIDs", None)
    if chainIds is None:
        chainIds = universe.atoms.segids
    groups = solute_groups(chainIds, universe.atoms.resnames)
    if len(groups) < 2:
        return

    def image_frame(ts):
        if ts.dimensions is None or not np.all(ts.dimensions[:3] > 0):
            return ts
        ts.positions = image_groups_together(ts.positions.copy(), ts.triclinic_dimensions, groups)
        return ts

    universe.trajectory.add_transformations(image_frame)


def image_mdtraj(traj) -> None:
    """Images the solute molecules of an mdtraj Trajectory together, in place, frame by frame."""
    if traj.unitcell_vectors is None:
        return
    chainIds = [atom.residue.chain.chain_id if atom.residue.chain.chain_id is not None
                else str(atom.residue.chain.index) for atom in traj.topology.atoms]
    resNames = [atom.residue.name for atom in traj.topology.atoms]
    groups = solute_groups(chainIds, resNames)
    if len(groups) < 2:
        return
    for frame in range(traj.n_frames):
        image_groups_together(traj.xyz[frame], traj.unitcell_vectors[frame], groups)
