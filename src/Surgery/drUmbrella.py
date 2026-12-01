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
import copy
import time
import itertools
from typing import List, Dict, Tuple, Any, Optional

## drMD modules
from Surgery import drSim, drFirstAid
from ExaminationRoom import drLogger
from UtilitiesCloset import drSelector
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
def resolve_cv_atom_indexes(collectiveVariables: List[Dict], pdbFile: FilePath) -> List[List[int]]:
    """
    Resolve each collective variable's four atoms into indexes of pdbFile.

    Kept separate from compute_cv_timeseries so that the indexes can be resolved
    ONCE, against a reference structure, and then reused for every window. They
    must not be re-resolved against each window's own PDB: drMD writes the
    endpoint PDB of an MD step with OpenMM, which renames chains ("1" instead of
    "A", because drFixer.reset_chains_residues is only applied after energy
    minimisation), so a selection naming a chain silently matches nothing there.

    Parameters:
        collectiveVariables (List[Dict]): validated collectiveVariables block
        pdbFile (FilePath): structure to resolve against

    Returns:
        List[List[int]]: one list of four atom indexes per collective variable
    """
    atomQuartets: List[List[int]] = []
    for cv in collectiveVariables:
        indexes = drSelector.get_atom_indexes(cv["selection"], pdbFile)
        if len(indexes) != 4:
            raise ValueError(
                f"collective variable '{cv['name']}' selected {len(indexes)} atoms of "
                f"{pdbFile}, a torsion needs exactly four")
        atomQuartets.append(indexes)
    return atomQuartets


######################################################################################################
def compute_cv_timeseries(trajectoryFile: FilePath,
                          topologyFile: FilePath,
                          collectiveVariables: List[Dict],
                          pdbFile: FilePath,
                          atomQuartets: Optional[List[List[int]]] = None) -> "np.ndarray":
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

    if atomQuartets is None:
        atomQuartets = resolve_cv_atom_indexes(collectiveVariables, pdbFile)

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


######################################################################################################
##                              ORCHESTRATION
##
##  Everything above turns config into windows, or trajectories into a PMF.
##  Everything below actually runs the windows, one after another, through the
##  ordinary drSim path.
######################################################################################################
def make_window_sim(template: Dict, stepName: str, restraintInfo: List[Dict]) -> Dict:
    """
    Build one simulation step dictionary for a window.

    The deep copy is not cosmetic. drSim.process_sim_data mutates the dictionary
    it is handed, replacing the "2 fs" strings with openmm Quantities and setting
    a "processed" flag. Handing the same template to a second window would make
    process_sim_data call .split() on a Quantity and raise. Every window gets its
    own copy.

    Parameters:
        template (Dict): umbrellaInfo["windowEquilibration"] or ["windowProduction"]
        stepName (str): directory name for this step inside the window directory
        restraintInfo (List[Dict]): the biasing restraints for this window

    Returns:
        Dict: a simulation step dictionary ready for drSim.run_molecular_dynamics
    """
    sim: Dict = copy.deepcopy(template)
    sim["stepName"] = stepName
    sim["restraintInfo"] = copy.deepcopy(restraintInfo)
    ## in case a template was reused and already processed elsewhere
    sim.pop("processed", None)
    return sim


######################################################################################################
def check_collective_variables_visible(config: Dict,
                                       collectiveVariables: List[Dict],
                                       pdbFile: FilePath,
                                       workDir: DirectoryPath) -> FilePath:
    """
    Fail before sampling if the collective variable atoms will not be written
    to the trajectories.

    drMD trajectories contain only the atoms matched by
    miscInfo.trajectorySelections, and the PMF is computed from those
    trajectories. If a collective variable atom is outside that selection the
    windows all run to completion and the analysis then fails, having spent the
    entire sampling budget. This check costs one PDB slice.

    It also catches the opposite mistake. drSelector concatenates the matches of
    each trajectorySelection without de-duplicating, so two overlapping
    selections write the same atom to the trajectory twice and the collective
    variable then resolves to eight atoms instead of four.

    Parameters:
        config (Dict): the full config
        collectiveVariables (List[Dict]): validated collectiveVariables block
        pdbFile (FilePath): the prepared, solvated system PDB
        workDir (DirectoryPath): somewhere to put the throwaway sliced PDB

    Returns:
        FilePath: the sliced reference PDB, whose atom order matches every
                  window trajectory and against which the collective variable
                  indexes should be resolved.
        Raises ValueError naming the offending collective variable.
    """
    preflightDir: str = p.join(workDir, "preflight")
    os.makedirs(preflightDir, exist_ok=True)
    slicedPdb: str = p.join(preflightDir, "trajectory_atoms.pdb")
    drSelector.slice_pdb_file(config["miscInfo"]["trajectorySelections"], pdbFile, slicedPdb)

    for cv in collectiveVariables:
        inSystem: List[int] = drSelector.get_atom_indexes(cv["selection"], pdbFile)
        if len(inSystem) != 4:
            raise ValueError(
                f"collective variable '{cv['name']}' selects {len(inSystem)} atoms of the "
                f"prepared system, a torsion needs exactly four. Check the customSelection "
                f"in your config against {pdbFile}")

        inTrajectory: List[int] = drSelector.get_atom_indexes(cv["selection"], slicedPdb)
        if len(inTrajectory) == 0:
            raise ValueError(
                f"collective variable '{cv['name']}' is not written to the trajectories. "
                f"miscInfo.trajectorySelections does not match its atoms, so the PMF could "
                f"not be computed after sampling. Add a selection that covers the collective "
                f"variable atoms.")
        if len(inTrajectory) != 4:
            raise ValueError(
                f"collective variable '{cv['name']}' resolves to {len(inTrajectory)} atoms "
                f"in the trajectory, expected four. Overlapping entries in "
                f"miscInfo.trajectorySelections duplicate atoms; make the selections "
                f"disjoint.")

    check_collective_variable_ordering(collectiveVariables, slicedPdb)

    drLogger.log_info("Umbrella preflight: all collective variable atoms are present in the trajectories", True)
    return slicedPdb


######################################################################################################
def check_collective_variable_ordering(collectiveVariables: List[Dict], pdbFile: FilePath) -> None:
    """
    Check that each torsion's four atoms are a bonded chain, in the order given.

    A torsion is defined by its atoms IN ORDER: a-b-c-d measures the angle
    between the a-b-c and b-c-d planes about the b-c bond. Transposing two atoms
    therefore restrains a different internal coordinate, and nothing about the
    selection's size reveals it. Every run would look healthy and the PMF would
    be of the wrong variable.

    Checking that consecutive atoms are bonded catches that, because the atoms
    of a real torsion form a connected path. It is not a complete check: a-b-c-d
    and d-c-b-a are both chains and give dihedrals of the same magnitude, which
    is harmless, and a selection could in principle name a different genuine
    torsion. It catches the mistakes people actually make.

    Bonds are inferred by mdtraj from residue templates. If none are found at
    all, the check is skipped rather than failing a valid run on a system mdtraj
    cannot template, such as an unusual ligand.

    Parameters:
        collectiveVariables (List[Dict]): validated collectiveVariables block
        pdbFile (FilePath): structure to resolve and check against

    Returns:
        None. Raises ValueError naming the offending collective variable.
    """
    import mdtraj

    topology = mdtraj.load(pdbFile).topology
    bondedPairs = {frozenset((bond[0].index, bond[1].index)) for bond in topology.bonds}
    if len(bondedPairs) == 0:
        drLogger.log_info(
            "Umbrella preflight: no bonds could be inferred, skipping torsion ordering check", True)
        return

    atomQuartets: List[List[int]] = resolve_cv_atom_indexes(collectiveVariables, pdbFile)
    for cv, quartet in zip(collectiveVariables, atomQuartets):
        atomNames = [f"{topology.atom(i).residue.name}{topology.atom(i).residue.resSeq}:"
                     f"{topology.atom(i).name}" for i in quartet]
        for position in range(3):
            pair = frozenset((quartet[position], quartet[position + 1]))
            if pair not in bondedPairs:
                raise ValueError(
                    f"collective variable '{cv['name']}' is not a bonded chain: "
                    f"{atomNames[position]} and {atomNames[position + 1]} are not bonded. "
                    f"The four atoms were read in the order "
                    f"{' - '.join(atomNames)}, and a torsion is defined by that order. "
                    f"Check the order of customSelection; phi is C(i-1)-N(i)-CA(i)-C(i) "
                    f"and psi is N(i)-CA(i)-C(i)-N(i+1).")

    drLogger.log_info("Umbrella preflight: collective variable atoms form bonded chains", True)


######################################################################################################
def run_one_window(window: Dict,
                   collectiveVariables: List[Dict],
                   umbrellaInfo: Dict,
                   config: Dict,
                   umbrellaDir: DirectoryPath,
                   prmtop: Any,
                   inpcrd: Any,
                   platform: Any,
                   pdbFile: FilePath,
                   saveFile: FilePath) -> FilePath:
    """
    Equilibrate and then run production for a single window.

    Both steps are ordinary restrained NPT simulations run through
    drSim.run_molecular_dynamics, which is why no new simulationType is needed.
    The equilibration output seeds the production run; the production output is
    returned so that it can seed the next window.

    Parameters:
        window (Dict): one entry from expand_windows
        collectiveVariables (List[Dict]): used for the atom selections
        umbrellaInfo (Dict): holds the two step templates
        config (Dict): the full config, passed through to drSim
        umbrellaDir (DirectoryPath): parent directory for all windows
        prmtop, inpcrd, platform: as built by drOperator
        pdbFile (FilePath): reference PDB
        saveFile (FilePath): state this window starts from

    Returns:
        FilePath: the production state XML for this window
    """
    windowDir: str = p.join(umbrellaDir, window["name"])
    os.makedirs(windowDir, exist_ok=True)

    restraintInfo: List[Dict] = make_window_restraintInfo(window, collectiveVariables)

    ## first aid wrapping, to match how drOperator treats ordinary MD steps
    runner = drSim.run_molecular_dynamics
    if config["miscInfo"]["firstAidMaxRetries"] > 0:
        runner = drFirstAid.firstAid_handler()(runner)

    for templateKey, stepName in (("windowEquilibration", "equilibration"),
                                  ("windowProduction", "production")):
        sim: Dict = make_window_sim(umbrellaInfo[templateKey], stepName, restraintInfo)
        saveFile = runner(prmtop=prmtop,
                          inpcrd=inpcrd,
                          sim=sim,
                          saveFile=saveFile,
                          outDir=windowDir,
                          platform=platform,
                          refPdb=pdbFile,
                          config=config)

    return saveFile


######################################################################################################
def collect_window_samples(windows: List[Dict],
                           collectiveVariables: List[Dict],
                           umbrellaDir: DirectoryPath,
                           referencePdb: FilePath) -> Tuple[List["np.ndarray"], List[Dict]]:
    """
    Read every window's production trajectory and measure its collective variables.

    Windows with no trajectory are dropped rather than faked, and the windows
    list returned is filtered to match the samples, so that MBAR is never handed
    a window it has no data for.

    Parameters:
        windows (List[Dict]): output of expand_windows
        collectiveVariables (List[Dict]): validated collectiveVariables block
        umbrellaDir (DirectoryPath): parent directory for all windows
        referencePdb (FilePath): the sliced reference written by the preflight.
                                 Atom indexes are resolved against this once and
                                 reused, because each window's own PDB is written
                                 by OpenMM and may carry different chain labels.

    Returns:
        (samples, sampledWindows): aligned lists
    """
    import mdtraj

    atomQuartets: List[List[int]] = resolve_cv_atom_indexes(collectiveVariables, referencePdb)
    referenceAtoms: int = mdtraj.load(referencePdb).n_atoms

    samples: List["np.ndarray"] = []
    sampledWindows: List[Dict] = []
    missing: List[str] = []

    for window in windows:
        productionDir: str = p.join(umbrellaDir, window["name"], "production")
        trajectory: str = p.join(productionDir, "trajectory.dcd")
        topology: str = p.join(productionDir, "trajectory.pdb")
        if not (p.isfile(trajectory) and p.isfile(topology)):
            missing.append(window["name"])
            continue
        ## the trajectory holds only the atoms in trajectorySelections, in the
        ## same order as the reference slice, so the pre-resolved indexes apply
        windowAtoms: int = mdtraj.load(topology).n_atoms
        if windowAtoms != referenceAtoms:
            raise ValueError(
                f"{window['name']} trajectory has {windowAtoms} atoms but the reference "
                f"slice has {referenceAtoms}. The trajectory selections changed between "
                f"windows, so their frames cannot be pooled.")
        samples.append(compute_cv_timeseries(trajectory, topology, collectiveVariables,
                                             referencePdb, atomQuartets=atomQuartets))
        sampledWindows.append(window)

    if missing:
        drLogger.log_info(f"Umbrella analysis: {len(missing)} windows have no trajectory and were skipped", True)

    return samples, sampledWindows


######################################################################################################
def write_pmf_outputs(result: Dict[str, Any], umbrellaDir: DirectoryPath) -> Dict[str, str]:
    """
    Write the PMF to disk as both a numpy archive and a flat CSV.

    The CSV has one row per bin with a column per collective variable, so a 1D
    PMF and a 2D surface are written by the same code and both are trivially
    plottable.

    Parameters:
        result (Dict): the dictionary returned by compute_pmf
        umbrellaDir (DirectoryPath): where to write

    Returns:
        Dict[str, str]: paths of the files written
    """
    import numpy as np

    pmf = result["pmf"]
    binCentres = result["bin_centres"]

    npzFile: str = p.join(umbrellaDir, "pmf.npz")
    np.savez(npzFile,
             pmf=pmf,
             occupancy=result["occupancy"],
             overlap=result["overlap"],
             n_effective=result["n_effective"],
             temperature=result["temperature"],
             **{f"bin_centres_{i}": c for i, c in enumerate(binCentres)})

    csvFile: str = p.join(umbrellaDir, "pmf.csv")
    nCVs: int = len(binCentres)
    with open(csvFile, "w") as f:
        header = ",".join([f"cv{i}" for i in range(nCVs)] + ["pmf_kJ_per_mol", "counts"])
        f.write(header + "\n")
        for index in itertools.product(*[range(len(c)) for c in binCentres]):
            coords = [f"{binCentres[i][index[i]]:.4f}" for i in range(nCVs)]
            value = pmf[index]
            counts = result["occupancy"][index]
            valueText = "" if (value != value) else f"{value:.6f}"     # NaN -> blank
            f.write(",".join(coords + [valueText, f"{int(counts)}"]) + "\n")

    return {"npz": npzFile, "csv": csvFile}


######################################################################################################
def seed_windows_from_trajectory(seedFrom: Dict,
                                 windows: List[Dict],
                                 collectiveVariables: List[Dict],
                                 prmtop: Any,
                                 platform: Any,
                                 pdbFile: FilePath,
                                 umbrellaDir: DirectoryPath) -> Dict[int, FilePath]:
    """
    Give every window a starting state taken from an existing trajectory.

    Each window is seeded from the frame whose collective variables are closest
    to that window's centre. This is much better than chaining whenever a
    trajectory already covers the coordinate: a chained window starts wherever
    its neighbour ended and has to be dragged to its own centre during
    equilibration, which for a separation coordinate means dragging a dimer
    apart one window at a time, in series. Seeding takes each window's starting
    point from a run that already visited it.

    The trajectory must contain EVERY atom of the system, because the whole
    solvated system has to be restored, not just the atoms someone chose to
    write. In drMD terms that means it must have been produced with a
    trajectorySelections of "all". This is checked rather than assumed, since
    the alternative is a confusing failure inside OpenMM.

    Parameters:
        seedFrom (Dict): {"trajectory": path, "topology": path}
        windows (List[Dict]): output of expand_windows
        collectiveVariables (List[Dict]): validated collectiveVariables block
        prmtop: the system topology, used to rebuild a context
        platform: the OpenMM platform to build that context on
        pdbFile (FilePath): the prepared system PDB, for atom selection
        umbrellaDir (DirectoryPath): where the seed states are written

    Returns:
        Dict[int, FilePath]: window index -> state XML to start that window from
    """
    import numpy as np
    import mdtraj
    import openmm
    import openmm.app as app
    import openmm.unit as unit

    if not isinstance(seedFrom, dict):
        raise ValueError(
            "umbrellaInfo.seedFrom must be a dictionary with 'trajectory' and 'topology' keys")
    trajectoryFile: FilePath = seedFrom.get("trajectory", None)
    topologyFile: FilePath = seedFrom.get("topology", None)
    for label, candidate in (("trajectory", trajectoryFile), ("topology", topologyFile)):
        if candidate is None:
            raise ValueError(f"umbrellaInfo.seedFrom needs a '{label}' key")
        if not p.isfile(candidate):
            raise FileNotFoundError(f"umbrellaInfo.seedFrom['{label}'] does not exist: {candidate}")

    traj = mdtraj.load(trajectoryFile, top=topologyFile)
    systemAtoms: int = prmtop.topology.getNumAtoms()
    if traj.n_atoms != systemAtoms:
        raise ValueError(
            f"the seed trajectory has {traj.n_atoms} atoms but the system has {systemAtoms}. "
            f"Seeding restores the positions of the whole solvated system, so the trajectory "
            f"must contain every atom. Re-run the seeding simulation with a "
            f"miscInfo.trajectorySelections of 'all', or leave seedFrom null to chain windows.")
    if traj.unitcell_vectors is None:
        raise ValueError(
            "the seed trajectory has no box vectors, so periodic simulations cannot be "
            "restarted from it")

    ## measure the collective variables over the seed trajectory. Indexes are
    ## resolved against the prepared system, because this trajectory is complete
    atomQuartets: List[List[int]] = resolve_cv_atom_indexes(collectiveVariables, pdbFile)
    seedValues = np.degrees(mdtraj.compute_dihedrals(traj, np.array(atomQuartets)))

    seedDir: str = p.join(umbrellaDir, "seed_states")
    os.makedirs(seedDir, exist_ok=True)

    ## one context, reused for every window: building a system is the slow part
    system = prmtop.createSystem(nonbondedMethod=app.PME,
                                 nonbondedCutoff=1 * unit.nanometer,
                                 constraints=app.HBonds)
    integrator = openmm.LangevinMiddleIntegrator(300 * unit.kelvin,
                                                 1 / unit.picosecond,
                                                 2 * unit.femtosecond)
    simulation = app.Simulation(prmtop.topology, system, integrator, platform)

    seedStates: Dict[int, FilePath] = {}
    chosenDeviations: List[float] = []
    for window in windows:
        centres = np.array([restraint["centre"] for restraint in window["restraints"]])
        ## wrapped distance in every collective variable at once
        deviation = (seedValues - centres + 180.0) % 360.0 - 180.0
        frameIndex = int(np.argmin(np.sum(deviation ** 2, axis=1)))
        chosenDeviations.append(float(np.sqrt(np.sum(deviation[frameIndex] ** 2))))

        simulation.context.setPositions(traj.xyz[frameIndex] * unit.nanometer)
        simulation.context.setPeriodicBoxVectors(*(traj.unitcell_vectors[frameIndex] * unit.nanometer))
        stateFile: str = p.join(seedDir, f"{window['name']}.xml")
        simulation.saveState(stateFile)
        seedStates[window["index"]] = stateFile

    worst: float = max(chosenDeviations)
    drLogger.log_info(
        f"Seeded {len(windows)} windows from {traj.n_frames} frames of {p.basename(trajectoryFile)}; "
        f"worst starting offset {worst:.1f} degrees from a window centre", True)
    if worst > 45.0:
        drLogger.log_info(
            f"WARNING: the seed trajectory does not cover every window. The worst seeded window "
            f"starts {worst:.1f} degrees from its centre and will have to be dragged into place "
            f"during its equilibration, which may not be long enough.", True)

    return seedStates


######################################################################################################
def run_umbrella_sampling(config: Dict,
                          outDir: DirectoryPath,
                          prmtop: Any,
                          inpcrd: Any,
                          platform: Any,
                          pdbFile: FilePath,
                          seedSaveFile: FilePath) -> Optional[Dict[str, Any]]:
    """
    Run the whole umbrella sampling stage: every window, then the PMF.

    Called by drOperator after the shared simulationInfo steps have prepared and
    equilibrated the system once. Windows run sequentially, each seeded from the
    previous window's production state, with the first seeded from the final
    shared preparation step. A window whose production state already exists is
    skipped, so an interrupted run resumes where it stopped.

    Parameters:
        config (Dict): the full validated config
        outDir (DirectoryPath): the run's output directory
        prmtop, inpcrd, platform: as built by drOperator
        pdbFile (FilePath): the prepared system PDB
        seedSaveFile (FilePath): final state of the shared preparation

    Returns:
        Dict: the compute_pmf result, or None if no window produced data
    """
    umbrellaInfo: Dict = config["umbrellaInfo"]
    collectiveVariables: List[Dict] = umbrellaInfo["collectiveVariables"]

    umbrellaDir: str = p.join(outDir, "umbrella_sampling")
    os.makedirs(umbrellaDir, exist_ok=True)

    windows: List[Dict] = expand_windows(umbrellaInfo)
    write_manifest(windows, umbrellaInfo, umbrellaDir)

    seedStates: Optional[Dict[int, FilePath]] = None
    if umbrellaInfo.get("seedFrom", None):
        seedStates = seed_windows_from_trajectory(seedFrom=umbrellaInfo["seedFrom"],
                                                  windows=windows,
                                                  collectiveVariables=collectiveVariables,
                                                  prmtop=prmtop,
                                                  platform=platform,
                                                  pdbFile=pdbFile,
                                                  umbrellaDir=umbrellaDir)

    referencePdb: FilePath = check_collective_variables_visible(config, collectiveVariables,
                                                               pdbFile, umbrellaDir)

    drLogger.log_info(f"Umbrella sampling: {len(windows)} windows, run sequentially", True)

    saveFile: FilePath = seedSaveFile
    startTime: float = time.time()

    for windowIndex, window in enumerate(windows):
        productionXml: str = p.join(umbrellaDir, window["name"], "production", "production.xml")
        if p.isfile(productionXml):
            drLogger.log_info(f"Skipping {window['name']}, already complete", True)
            saveFile = productionXml
            continue

        drLogger.log_info(f"Umbrella window {windowIndex + 1}/{len(windows)}: {window['name']}", True)
        ## seeded windows start from their own frame; unseeded ones chain from
        ## whatever ran last, so a failed seed never silently becomes a chain
        if seedStates is not None:
            saveFile = seedStates[window["index"]]
        saveFile = run_one_window(window=window,
                                  collectiveVariables=collectiveVariables,
                                  umbrellaInfo=umbrellaInfo,
                                  config=config,
                                  umbrellaDir=umbrellaDir,
                                  prmtop=prmtop,
                                  inpcrd=inpcrd,
                                  platform=platform,
                                  pdbFile=pdbFile,
                                  saveFile=saveFile)

    elapsed: float = time.time() - startTime
    drLogger.log_info(f"Umbrella sampling finished in {elapsed / 60:.1f} min", True)

    ## analysis
    samples, sampledWindows = collect_window_samples(windows, collectiveVariables,
                                                     umbrellaDir, referencePdb)
    if len(samples) == 0:
        drLogger.log_info("Umbrella analysis: no window trajectories found, no PMF computed", True)
        return None

    binsPerCV: int = int(umbrellaInfo.get("binsPerCV", 36))
    result: Dict[str, Any] = compute_pmf(samples,
                                         sampledWindows,
                                         umbrellaInfo["temperature"],
                                         binsPerCV=binsPerCV)

    written: Dict[str, str] = write_pmf_outputs(result, umbrellaDir)

    ## the diagnostics that decide whether the PMF can be believed
    import numpy as np
    overlap = result["overlap"]
    neighbourOverlap = [overlap[i, i + 1] for i in range(len(sampledWindows) - 1)]
    drLogger.log_info(
        f"PMF written to {written['csv']}; "
        f"empty bins {result['empty_bins']}/{result['pmf'].size}; "
        f"min effective samples per window {int(np.min(result['n_effective']))}; "
        f"median adjacent-window overlap {np.median(neighbourOverlap):.4f}", True)

    return result
