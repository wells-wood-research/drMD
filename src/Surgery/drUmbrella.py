"""
drUmbrella || umbrella sampling of torsional collective variables

Expands an "umbrellaInfo" config block into a grid of sampling windows, runs
them one after another, and reconstructs a potential of mean force with MBAR.

The design follows three decisions:

  1. A window is an ordinary NPT simulation with torsion restraints. It needs
     no new simulationType: drRestraints.restraints_handler already runs inside
     the normal drSim path, so a restrained NPT step IS an umbrella window.
     Metadynamics needs its own type only because it wraps the integrator.

  2. The system is prepared and solvated ONCE, not per window. Independent
     tleap runs would give every window a different box size and water count,
     which makes the windows non-comparable. Windows share the prepared system
     and differ only in where their restraints are centred.

  3. Windows run sequentially. No scheduler is assumed.

The restraint centres are referred to throughout as "centres" in degrees, which
is what a user writes in the config. Conversion to radians happens only where
OpenMM or MBAR needs it.
"""
import os
from os import path as p
import math
import json
import itertools
from typing import List, Dict, Tuple, Any

## drMD modules
from ExaminationRoom import drLogger
from UtilitiesCloset.drCustomClasses import FilePath, DirectoryPath

######################################################################################################
def wrap_degrees(delta: float) -> float:
    """
    Wrap a torsional deviation into [-180, 180).

    This is the same convention used by create_torsion_restraint, which applies
    min(dtheta, 2*pi - dtheta) to the absolute deviation. Every comparison of a
    dihedral against a window centre must go through this function, or windows
    either side of the +/-180 boundary will be treated as far apart when they
    are adjacent.

    Parameters:
        delta (float): a torsional difference in degrees

    Returns:
        float: the equivalent difference in [-180, 180)
    """
    return (delta + 180.0) % 360.0 - 180.0


######################################################################################################
def generate_centres(windowSpec: Dict) -> List[float]:
    """
    Turn a {start, stop, spacing} window specification into a list of restraint
    centres in degrees.

    A range spanning a full turn is treated as periodic and the final point is
    dropped, because start and stop are then the same physical angle and
    including both would duplicate a window.

    Parameters:
        windowSpec (Dict): must contain "start", "stop" and "spacing", in degrees

    Returns:
        List[float]: restraint centres in degrees
    """
    start: float = float(windowSpec["start"])
    stop: float = float(windowSpec["stop"])
    spacing: float = float(windowSpec["spacing"])

    span: float = stop - start
    nIntervals: int = int(round(span / spacing))

    ## a full turn is periodic: the last centre coincides with the first
    isFullTurn: bool = abs(abs(span) - 360.0) < 1e-9
    nCentres: int = nIntervals if isFullTurn else nIntervals + 1

    return [start + i * spacing for i in range(nCentres)]


######################################################################################################
def expand_windows(umbrellaInfo: Dict) -> List[Dict]:
    """
    Expand the collective variables into the full grid of sampling windows.

    With two collective variables this is the cartesian product of their
    centres, so a 24-point phi grid crossed with a 24-point psi grid gives 576
    windows. With one collective variable it is simply that variable's centres.

    Parameters:
        umbrellaInfo (Dict): the validated umbrellaInfo config block

    Returns:
        List[Dict]: one entry per window, each with "index", "name" and
                    "restraints" (a list of {name, centre, k} dictionaries)
    """
    collectiveVariables: List[Dict] = umbrellaInfo["collectiveVariables"]

    ## centres for each collective variable, in config order
    perVariableCentres: List[List[float]] = [
        generate_centres(cv["windows"]) for cv in collectiveVariables
    ]

    windows: List[Dict] = []
    for windowIndex, centreCombination in enumerate(itertools.product(*perVariableCentres)):
        restraints: List[Dict] = []
        for cv, centre in zip(collectiveVariables, centreCombination):
            restraints.append({
                "name": cv["name"],
                "centre": centre,
                "k": cv["k"],
            })
        ## a name that sorts correctly and states the centres, eg window_0042_phi-45_psi+60
        centreTag: str = "_".join(
            f"{r['name']}{r['centre']:+g}" for r in restraints
        )
        windows.append({
            "index": windowIndex,
            "name": f"window_{windowIndex:04d}_{centreTag}",
            "restraints": restraints,
        })

    return windows


######################################################################################################
def make_window_restraintInfo(window: Dict, collectiveVariables: List[Dict]) -> List[Dict]:
    """
    Build the restraintInfo list that biases one window.

    Each collective variable becomes a "torsion" restraint centred on this
    window's value of that variable. These are ordinary drMD restraints, so
    they are applied by drRestraints.restraints_handler with no special casing.

    Parameters:
        window (Dict): one entry from expand_windows
        collectiveVariables (List[Dict]): the config's collectiveVariables, used
                                          for the atom selections

    Returns:
        List[Dict]: a restraintInfo list ready to drop into a simulation step
    """
    selectionByName: Dict[str, Dict] = {cv["name"]: cv["selection"] for cv in collectiveVariables}

    restraintInfo: List[Dict] = []
    for restraint in window["restraints"]:
        restraintInfo.append({
            "restraintType": "torsion",
            "parameters": {
                "k": restraint["k"],
                ## wrapped so that a centre written as 270 means the same as -90
                "phi0": wrap_degrees(restraint["centre"]),
            },
            "selection": selectionByName[restraint["name"]],
        })

    return restraintInfo


######################################################################################################
def write_manifest(windows: List[Dict], umbrellaInfo: Dict, outDir: str) -> str:
    """
    Write a manifest describing every window.

    The manifest is what ties the sampling stage to the analysis stage: the PMF
    step reads it to learn each window's restraint centres and force constants,
    rather than trying to recover them from the configs.

    Parameters:
        windows (List[Dict]): output of expand_windows
        umbrellaInfo (Dict): the validated umbrellaInfo config block
        outDir (str): directory to write the manifest into

    Returns:
        str: path to the written manifest
    """
    os.makedirs(outDir, exist_ok=True)
    manifestFile: str = p.join(outDir, "umbrella_manifest.json")

    manifest: Dict[str, Any] = {
        "collectiveVariables": [
            {
                "name": cv["name"],
                "k": cv["k"],
                "windows": cv["windows"],
                "selection": cv["selection"],
            }
            for cv in umbrellaInfo["collectiveVariables"]
        ],
        "temperature": umbrellaInfo["temperature"],
        "nWindows": len(windows),
        "windows": windows,
    }

    with open(manifestFile, "w") as f:
        json.dump(manifest, f, indent=2)

    return manifestFile


######################################################################################################
def compute_cv_timeseries(trajectoryFile: FilePath,
                          topologyFile: FilePath,
                          collectiveVariables: List[Dict],
                          pdbFile: FilePath) -> "np.ndarray":
    """
    Read one window's trajectory and return its collective variables per frame.

    The atom indexes come from drSelector, the same code that placed the
    restraints, so the dihedral measured here is by construction the dihedral
    that was biased. Recomputing the selection independently would risk the two
    disagreeing.

    Parameters:
        trajectoryFile (FilePath): the window's trajectory
        topologyFile (FilePath): topology for the trajectory
        collectiveVariables (List[Dict]): validated collectiveVariables block
        pdbFile (FilePath): pdb used for atom selection

    Returns:
        np.ndarray: shape (nFrames, nCollectiveVariables), in DEGREES
    """
    import numpy as np
    import mdtraj
    from UtilitiesCloset import drSelector

    traj = mdtraj.load(trajectoryFile, top=topologyFile)

    atomQuartets: List[List[int]] = []
    for cv in collectiveVariables:
        indexes = drSelector.get_atom_indexes(cv["selection"], pdbFile)
        if len(indexes) != 4:
            raise ValueError(
                f"collective variable '{cv['name']}' selected {len(indexes)} atoms, "
                f"a torsion needs exactly four")
        atomQuartets.append(indexes)

    ## mdtraj returns radians in [-pi, pi]
    dihedrals = mdtraj.compute_dihedrals(traj, np.array(atomQuartets))

    return np.degrees(dihedrals)


######################################################################################################
def build_reduced_potentials(samples: List["np.ndarray"],
                             windows: List[Dict],
                             temperature: float) -> Tuple["np.ndarray", "np.ndarray", "np.ndarray"]:
    """
    Build the MBAR reduced potential matrix.

    u_kn[k, n] is the bias energy that window k would apply to sample n,
    divided by RT. The unbiased potential is common to every window and cancels
    in MBAR, so only the bias appears here.

    The deviation MUST be wrapped. OpenMM reports dihedrals in [-180, 180], so
    without wrapping a sample at -179 evaluated against a window centred on
    +170 would be scored as a 349 degree deviation and receive an enormous
    spurious bias, which silently corrupts the PMF near the periodic boundary.
    This mirrors create_torsion_restraint exactly.

    Parameters:
        samples (List[np.ndarray]): per window, shape (nFrames, nCVs), degrees
        windows (List[Dict]): the manifest's window list, same order as samples
        temperature (float): in kelvin

    Returns:
        (u_kn, N_k, x_n) where x_n is the pooled samples, shape (nTotal, nCVs)
    """
    import numpy as np

    GAS_CONSTANT = 0.00831446261815324          # kJ/mol/K
    RT: float = GAS_CONSTANT * temperature

    N_k = np.array([len(s) for s in samples])
    x_n = np.concatenate(samples, axis=0)        # (nTotal, nCVs), degrees

    nWindows: int = len(windows)
    u_kn = np.zeros((nWindows, x_n.shape[0]))

    for k, window in enumerate(windows):
        biasEnergy = np.zeros(x_n.shape[0])      # kJ/mol
        for cvIndex, restraint in enumerate(window["restraints"]):
            ## wrapped deviation, degrees -> radians
            deviation = np.radians(
                (x_n[:, cvIndex] - restraint["centre"] + 180.0) % 360.0 - 180.0
            )
            biasEnergy += 0.5 * restraint["k"] * deviation**2
        u_kn[k] = biasEnergy / RT

    return u_kn, N_k, x_n


######################################################################################################
def compute_pmf(samples: List["np.ndarray"],
                windows: List[Dict],
                temperature: float,
                binsPerCV: int = 36,
                subsample: bool = True) -> Dict[str, Any]:
    """
    Reconstruct the potential of mean force from the window samples with MBAR.

    Works for any number of collective variables: the histogram is built over
    the full cartesian grid, so one variable gives a curve and two give a
    surface with no change to this code.

    Parameters:
        samples (List[np.ndarray]): per window, shape (nFrames, nCVs), degrees
        windows (List[Dict]): the manifest's window list
        temperature (float): in kelvin
        binsPerCV (int): histogram bins along each collective variable
        subsample (bool): decorrelate each window before use. Correlated
                          samples do not add information and make MBAR
                          overconfident about its uncertainties.

    Returns:
        Dict with "pmf" (kJ/mol, nan where unsampled), "bin_centres" per CV,
        "overlap" (the MBAR overlap matrix) and "n_effective".
    """
    import numpy as np
    from pymbar import MBAR, FES
    from pymbar import timeseries

    GAS_CONSTANT = 0.00831446261815324
    RT: float = GAS_CONSTANT * temperature
    nCVs: int = samples[0].shape[1]

    ## decorrelate each window independently
    if subsample:
        decorrelated = []
        for s in samples:
            ## use the first CV to estimate the correlation time
            keep = timeseries.subsample_correlated_data(s[:, 0])
            decorrelated.append(s[keep])
        samples = decorrelated

    u_kn, N_k, x_n = build_reduced_potentials(samples, windows, temperature)

    mbar = MBAR(u_kn, N_k)
    overlap = mbar.compute_overlap()["matrix"]

    ## histogram over the full periodic range of every collective variable
    binEdges = [np.linspace(-180.0, 180.0, binsPerCV + 1) for _ in range(nCVs)]
    binCentres = [0.5 * (e[1:] + e[:-1]) for e in binEdges]

    fes = FES(u_kn, N_k)
    u_n = np.zeros(x_n.shape[0])                 # unbiased state
    fes.generate_fes(u_n, x_n if nCVs > 1 else x_n[:, 0],
                     fes_type="histogram",
                     histogram_parameters={"bin_edges": binEdges if nCVs > 1 else binEdges[0]})

    ## Only bins that actually contain samples can be evaluated. A histogram FES
    ## has no value for an empty bin, and asking for one raises a bare KeyError
    ## from inside pymbar rather than anything diagnosable. Empty bins are real
    ## information: they mean the windows left a gap, usually because k is too
    ## soft to hold the restraint against the underlying potential. They are
    ## reported as nan rather than silently interpolated over.
    occupancy, _ = np.histogramdd(x_n, bins=binEdges)
    occupied = occupancy > 0

    if nCVs == 1:
        allCentres = binCentres[0]
        grid = allCentres[occupied]
    else:
        mesh = np.meshgrid(*binCentres, indexing="ij")
        allCentres = np.stack([m.ravel() for m in mesh], axis=-1)
        grid = allCentres[occupied.ravel()]

    pmf = np.full(occupancy.shape, np.nan)
    if grid.shape[0] > 0:
        result = fes.get_fes(grid, reference_point="from-lowest")
        pmf[occupied] = result["f_i"] * RT        # reduced units -> kJ/mol

    emptyBins = int((~occupied).sum())

    return {
        "pmf": pmf,
        "bin_centres": binCentres,
        "overlap": overlap,
        "n_effective": N_k,
        "temperature": temperature,
        "empty_bins": emptyBins,
        "occupancy": occupancy,
    }
