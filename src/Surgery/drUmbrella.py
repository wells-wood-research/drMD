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
