#!/usr/bin/env python3
"""Compute a protein convex hull and solvent-accessible surface area (SASA) from a PDB file."""

import subprocess
import shutil
import tempfile
## plotting libraries
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from ExaminationRoom.drCollisionsReport import create_ccs_report_html

## BASIC PYTHON LIBRARIES
import os
from os import path as p 
import MDAnalysis as mda
import mdtraj as md
import time

## drMD LIBRARIES
from ExaminationRoom import drLogger, drClusterizer
from UtilitiesCloset import drMethodsWriter

## PARALLELISATION LIBRARIES
from tqdm.contrib.concurrent import process_map
import matplotlib.pyplot as plt


## PDB // DATAFRAME UTILS


## CLEAN CODE
from typing import List
from UtilitiesCloset.drCustomClasses import DirectoryPath

## get ShadowScreen Executable
THISDIR = p.dirname(__file__)

## settings used for every trajectory-frame CCS in the CCS report (recorded in the methods log)
CCS_ROTATIONS: int = 300
CCS_RESOLUTION: float = 0.5
CCS_CORRECTION_TEXT: str = "To correct for concavity, each CCS was multiplied by the ratio of the solvent-accessible surface area to the convex hull area."


def log_ccs_to_methods(ccsReporterInfo: dict, simulationSteps: list) -> None:
    """Records the CCS analysis settings (user's and drMD's) in the methods log."""
    drMethodsWriter.add_analysis_step_to_log("CCS")
    drMethodsWriter.add_parameter_to_analysis_log("CCS", "stepNames", simulationSteps)
    drMethodsWriter.add_parameter_to_analysis_log("CCS", "gas", ccsReporterInfo["gas"])
    drMethodsWriter.add_parameter_to_analysis_log("CCS", "stride", ccsReporterInfo["stride"])
    drMethodsWriter.add_parameter_to_analysis_log("CCS", "model", ccsReporterInfo["model"])
    drMethodsWriter.add_parameter_to_analysis_log("CCS", "rotations", CCS_ROTATIONS)
    drMethodsWriter.add_parameter_to_analysis_log("CCS", "resolution", CCS_RESOLUTION)
    drMethodsWriter.add_parameter_to_analysis_log("CCS", "correction", CCS_CORRECTION_TEXT)
## ShadowScreen executables (all-atom, all-atom max-CCS frame, all-atom debug images, coarse-grained)
SHADOWSCREEN_EXE = p.join(THISDIR, "shadowScreenAA")
SHADOWSCREEN_FRAME_EXE = p.join(THISDIR, "shadowScreenAAFrame")
SHADOWSCREEN_IMAGE_EXE = p.join(THISDIR, "shadowScreenAAImage")
SHADOWSCREEN_CG_EXE = p.join(THISDIR, "shadowScreenCG")
PROTEIN_SASA_EXE = p.join(THISDIR, "protein_sasa")
PROTEIN_HULL_EXE = p.join(THISDIR, "protein_hull")
ALL_EXES = (SHADOWSCREEN_EXE, SHADOWSCREEN_FRAME_EXE, SHADOWSCREEN_IMAGE_EXE,
            SHADOWSCREEN_CG_EXE, PROTEIN_SASA_EXE, PROTEIN_HULL_EXE)
for _exe in ALL_EXES:
    if not p.isfile(_exe):
        raise FileNotFoundError(f"drCollision: required executable not found at {_exe}")

## representation names (ccsReporterInfo["model"]) that map to the coarse-grained model
COARSE_GRAINED_REPRESENTATIONS = ("CG", "CA")
## probe radii (Angstrom) used for the convex hull / SASA
PROBE_RADII = {"N2": 2.20, "HE": 1.41}


def ensure_executables() -> None:
    """Make sure the ShadowScreen / hull / SASA binaries have their execute bit set (only those files)."""
    for exe in ALL_EXES:
        if not os.access(exe, os.X_OK):
            os.chmod(exe, os.stat(exe).st_mode | 0o755)


def normalise_gas(probe: str) -> str:
    """Return the gas name the binaries expect (N2 or HE), accepting any case."""
    gas = str(probe).upper()
    if gas not in PROBE_RADII:
        raise ValueError(f"Unsupported CCS gas '{probe}': use N2 or He")
    return gas


def normalise_representation(representation: str) -> str:
    """Return "AA" or "CG" for a representation name (AA, CG or CA; any case)."""
    rep = str(representation).upper()
    if rep == "AA":
        return "AA"
    if rep in COARSE_GRAINED_REPRESENTATIONS:
        return "CG"
    raise ValueError(f"Unsupported CCS model '{representation}': use AA, CG or CA")


def run_binary(command: List[str]) -> subprocess.CompletedProcess:
    """Run one of the CCS binaries, raising a clear error if it fails."""
    ensure_executables()
    command = [str(arg) for arg in command]
    try:
        return subprocess.run(command, capture_output=True, check=True, text=True, env=os.environ)
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"{p.basename(command[0])} failed ({' '.join(command)}): {exc.stderr or exc.stdout}") from exc


def parse_labelled_value(stdout: str, label: str, command: str) -> float:
    """Return the value of the last '<label> <value> [Å²]' line of a binary's stdout."""
    values = [line.split(":", 1)[1].strip().removesuffix("Å²").strip()
              for line in stdout.splitlines() if line.strip().startswith(label)]
    if not values:
        raise RuntimeError(f"{command}: no '{label}' line in output:\n{stdout}")
    return float(values[-1])


def collect_coords(pdbFile, atomMode: str) -> np.ndarray:
    coords = []
    with open(pdbFile, "r") as f:
        lines= f.readlines()
        for line in lines:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                atom_name= line[12:16].strip()
                element= line[76:78].strip()
                x= float(line[30:38].strip())
                y= float(line[38:46].strip())
                z= float(line[46:54].strip())
                if atomMode == "all":
                    coords.append([x, y, z])
                elif atomMode == "heavy":
                    if element != "H":
                        coords.append([x, y, z])
                elif atomMode == "ca":
                    if atom_name == "CA":
                        coords.append([x, y, z])


    if not coords:
        raise ValueError(f"No atoms matched the requested mode '{atomMode}'")

    return np.asarray(coords, dtype=float)


def compute_convex_hull(pdbFile, probe_radius: float) -> float:
    ## per-call output file, so that parallel workers do not share one hull_output.txt in the cwd
    fd, hullOutput = tempfile.mkstemp(prefix="hull_", suffix=".txt", dir=p.dirname(p.abspath(pdbFile)))
    os.close(fd)
    try:
        result = run_binary([PROTEIN_HULL_EXE, pdbFile, hullOutput, str(probe_radius)])
    finally:
        if p.exists(hullOutput):
            os.remove(hullOutput)
    return parse_labelled_value(result.stdout, "Surface area:", "protein_hull")


def compute_sasa(pdbFile, probe_radius: float) -> float:
    result = run_binary([PROTEIN_SASA_EXE, pdbFile, str(probe_radius)])
    return parse_labelled_value(result.stdout, "Total SASA:", "protein_sasa")


def visualise_shadow(pdbFile, probe: str) -> float:
    from PIL import Image, ImageOps
    outDir= p.dirname(pdbFile)
    pdbName= p.basename(pdbFile).removesuffix(".pdb")
    output_image_path = p.join(outDir, f"{pdbName}_shadow.gif")
    shadowDir= outDir+"/debug_shadows"
    run_binary([SHADOWSCREEN_IMAGE_EXE, pdbFile, "250", "0.3", "--gas", normalise_gas(probe),
                "--output-dir", outDir, "--debug", "--smooth"])
    if not p.isdir(shadowDir):
        raise FileNotFoundError(f"shadowScreenAAImage wrote no debug_shadows directory for {pdbFile}")

    ppmFiles = [p.join(shadowDir, frameFile) for frameFile in os.listdir(shadowDir) if p.splitext(frameFile)[1] == ".ppm"]
    ppmFiles.sort(key=lambda x: int(x.split("_")[-1].split(".")[0]))
    
    invertedFrames = []
    for image_path in ppmFiles:
        # Open inside a context manager to ensure the file handle closes properly
        with Image.open(image_path) as img:
            img.load() # <-- CRITICAL: Forces Pillow to read the raw pixel data into RAM instantly
            rgbImg = img.convert("RGB")
            invertedRgb = ImageOps.invert(rgbImg)
            
            finalFrame = invertedRgb.convert("P", palette=Image.ADAPTIVE)
            invertedFrames.append(finalFrame) # Safely stored entirely in memory

    if invertedFrames:
        invertedFrames[0].save(
            output_image_path,
            format="GIF",
            save_all=True,
            append_images=invertedFrames[1:],
            duration=50,
            loop=0
        )

    normalFrames= []
    clusterNumber= pdbName.removesuffix(".pdb").split("_")[-1]
    output_image_path = p.join(outDir, f"cluster_{clusterNumber}.gif")
    for image_path in ppmFiles:
        # Open inside a context manager to ensure the file handle closes properly
        with Image.open(image_path) as img:
            img.load() # <-- CRITICAL: Forces Pillow to read the raw pixel data into RAM instantly
            normalFrames.append(img) # Safely stored entirely in memory
    if normalFrames:
        normalFrames[0].save(
            output_image_path,
            format="GIF",
            save_all=True,
            append_images=normalFrames[1:],
            duration=50,
            loop=0
        )


    # Now it is 100% safe to clear the directory, as Python no longer relies on the disk files
    shutil.rmtree(shadowDir, ignore_errors=True)
    shutil.rmtree(outDir + "/debug_gifs", ignore_errors=True)
    return output_image_path


def main(pdbFile, representation, probe, rotations, resolution) -> tuple:
    rep = normalise_representation(representation)
    gas = normalise_gas(probe)
    probe_radius = PROBE_RADII[gas]

    ## checks that the PDB file has atoms for this representation
    collect_coords(pdbFile, "all" if rep == "AA" else "ca")
    hullArea = compute_convex_hull(pdbFile, probe_radius)
    sasaArea = compute_sasa(pdbFile, probe_radius)

    ## coarse-grained CCS uses the dedicated CG binary (it has no --cg flag)
    shadowScreenExe = SHADOWSCREEN_EXE if rep == "AA" else SHADOWSCREEN_CG_EXE
    result = run_binary([shadowScreenExe, pdbFile, str(rotations), str(resolution), "--gas", gas, "--ccs"])
    stdoutLines = result.stdout.strip().splitlines()
    if not stdoutLines:
        raise RuntimeError(f"{p.basename(shadowScreenExe)} printed no CCS value for {pdbFile}")
    ccsRaw = float(stdoutLines[-1])
    ccsCorrected = ccsRaw*(sasaArea/hullArea)

    ## NOTE: the max-CCS frame image is always made with the all-atom frame binary (there is no CG one)
    get_frame_shadow(pdbFile, representation, gas)
    return ccsCorrected, hullArea, sasaArea


def read_image(filename):
    with open(filename, "rb") as f:

        def next_token():
            while True:
                token = b""
                c = f.read(1)
                while c and c.isspace():
                    c = f.read(1)
                if not c:
                    return None
                if c == b"#":
                    f.readline()
                    continue
                while c and not c.isspace():
                    token += c
                    c = f.read(1)
                return token

        magic = next_token().decode()

        width = int(next_token())
        height = int(next_token())
        maxval = int(next_token())

        if maxval > 255:
            raise ValueError("Only 8-bit images supported")

        if magic == "P2":
            pixels = bytes(int(next_token()) for _ in range(width * height))

        elif magic == "P5":
            pixels = f.read(width * height)

        elif magic == "P3":
            rgb = bytes(int(next_token()) for _ in range(width * height * 3))
            pixels = bytearray()
            for i in range(0, len(rgb), 3):
                r, g, b = rgb[i:i+3]
                pixels.append((299*r + 587*g + 114*b) // 1000)

        elif magic == "P6":
            rgb = f.read(width * height * 3)
            pixels = bytearray()
            for i in range(0, len(rgb), 3):
                r, g, b = rgb[i:i+3]
                pixels.append((299*r + 587*g + 114*b) // 1000)

        else:
            raise ValueError(f"Unsupported image format: {magic}")

        return width, height, pixels

def ppm_to_bitmap(width, height, pixels, threshold=128):
    """
    Convert a grayscale (P2/P5) image into a packed 1-bit bitmap.

    Parameters
    ----------
    width : int
        Image width.
    height : int
        Image height.
    pixels : iterable of int
        One grayscale value (0-255) per pixel.
    threshold : int
        Pixels >= threshold become 1, otherwise 0.

    Returns
    -------
    bytes
        Packed bitmap (8 pixels per byte).
    """

    threshold = int(threshold)

    out = bytearray()
    current_byte = 0
    bit_count = 0

    for value in pixels:
        # Ensure we have an integer
        value = int(value)

        # Threshold to binary
        bit = 1 if value >= threshold else 0

        current_byte = (current_byte << 1) | bit
        bit_count += 1

        if bit_count == 8:
            out.append(current_byte)
            current_byte = 0
            bit_count = 0

    # Pad the final byte if necessary
    if bit_count:
        current_byte <<= (8 - bit_count)
        out.append(current_byte)

    return bytes(out)

def get_frame_shadow(pdbFile, representation, probe):
    outDir= p.dirname(pdbFile)
    pdbBaseName = p.basename(pdbFile).removesuffix(".pdb")
    # Use a per-call temp directory so parallel workers do not race on debug_shadows.
    shadowOutDir = tempfile.mkdtemp(prefix=f"shadow_{pdbBaseName}_", dir=outDir)
    try:
        run_binary([SHADOWSCREEN_FRAME_EXE, pdbFile, "100", "0.25", "--gas", normalise_gas(probe),
                    "--debug", "--output-dir", shadowOutDir])
    except RuntimeError as exc:
        shutil.rmtree(shadowOutDir, ignore_errors=True)
        raise RuntimeError(f"Shadow frame generation failed for {pdbFile}: {exc}") from exc

    pdbName= pdbBaseName
    framePpm= p.join(shadowOutDir, "debug_shadows", pdbName +"_max_ccs.ppm")
    if not p.isfile(framePpm):
        shutil.rmtree(shadowOutDir, ignore_errors=True)
        raise FileNotFoundError(f"Shadow debug image not found for {pdbFile} at {framePpm}")

    width, height, pixels = read_image(framePpm)

    bitmap = ppm_to_bitmap(width, height, pixels, 128)

    frameDir= outDir+"/frames/frame_"+ pdbName +".bin"
    os.makedirs(outDir+"/frames", exist_ok=True)
    with open(frameDir, "wb") as f:
        f.write(width.to_bytes(4, "little"))
        f.write(height.to_bytes(4, "little"))
        f.write(bitmap)
    shutil.rmtree(shadowOutDir, ignore_errors=True)
if __name__ == "__main__":
    main()


######################################################################################################
"""
New code for CCS reporting and clustering.

Following code contains the following functions:
- plot_ccs_shadow_data: Plots the CCS data from a CSV file generated by the ShadowScreen
- cluster_ccs_shadow_data: Clusters the CCS data from a CSV file generated by the ShadowScreen and generates a KMeans distribution plot
- plot_kmeans_distribution: Plots the KMeans cluster distribution for the CCS array
- _process_ccs_frame_chunk: Processes a chunk of trajectory frames to compute CCS values
- calculate_ccs_for_protein: Calculates CCS values for all requested simulation steps for a single protein
- calculate_ccs_shadow: Uses the Shadow Screen to calculate CCS for all proteins in the batch configuration
"""
######################################################################################################
def plot_ccs_shadow_data(csvFile, gas: str, logTimeUnit: str) -> None:
    """
    Plots the CCS data from a CSV file generated by the ShadowScreen

    Args:
        csvFile (FilePath): The path to the CSV file containing CCS data
        gas (str): The gas used for the simulation
        logTimeUnit (str): The time unit for the log interval
    """


    # Read the CSV file into a DataFrame
    df = pd.read_csv(csvFile)

    # Plotting
    cmap = plt.get_cmap("viridis")
    x = pd.to_numeric(df.iloc[:, 0], errors="coerce").astype(float)
    y = pd.to_numeric(df.iloc[:, 1], errors="coerce").astype(float)
    shapeFactor = (
        pd.to_numeric(df.iloc[:, 3], errors="coerce").astype(float)
        / pd.to_numeric(df.iloc[:, 2], errors="coerce").astype(float)
    )

    fig, ax = plt.subplots(figsize=(10, 6))
    scatter = ax.scatter(x, y, c=shapeFactor, cmap=cmap, s=60, edgecolor='k', linewidth=0.3)

    valid = np.isfinite(x) & np.isfinite(y) & np.isfinite(shapeFactor)
    ## positional arrays: label lookups (x[i]) break after NaN rows are filtered out
    x = x[valid].to_numpy()
    y = y[valid].to_numpy()
    shapeFactor = shapeFactor[valid].to_numpy()

    if len(x) > 1:
        segments = [
            [(x[i], y[i]), (x[i + 1], y[i + 1])]
            for i in range(len(x) - 1)
        ]
        color_values = np.linspace(0, 1, len(segments))
        if len(shapeFactor) > 1:
            color_values = (shapeFactor[:-1] - np.nanmin(shapeFactor)) / (
                np.nanmax(shapeFactor) - np.nanmin(shapeFactor)
            )
        line_collection = plt.matplotlib.collections.LineCollection(
            segments,
            colors=cmap(color_values),
            linewidths=1.2,
            alpha=0.8,
        )
        ax.add_collection(line_collection)

    ax.set_title('CCS Analysis Over Time')
    ax.set_xlabel(f'Time Step ({logTimeUnit})')
    ax.set_ylabel(f'$^{{TH}}CCS_{{{gas}}} (Å^2)$')
    ax.legend()
    cbar = fig.colorbar(scatter, ax=ax)
    cbar.set_label('Shape Factor ( Solvent Accessable Surface Area/ Convex Hull Area)')
    ax.grid()
    fig.tight_layout()
    output_path = "CCSAnalysisOverTime".join(csvFile.split(".")[:-1]) + ".svg"
    fig.savefig(output_path, dpi=300)
    plt.close(fig)
    return output_path
######################################################################################################
def cluster_ccs_shadow_data(
    csvFile,
    trajectory: md.Trajectory,
    gas: str,
    proteinName: str,
    visualiseRep: bool,
    savePlots: bool = False,
) -> None:
    csvDir = p.dirname(p.abspath(csvFile))
    ccsDf = pd.read_csv(csvFile)
    ccsDataArray = ccsDf.to_numpy()
    ccsArray = ccsDataArray[:, 1:3]
    clusterDir = p.abspath(p.join(csvDir, "00_clustered_pdbs"))

    if len(ccsArray) < 2:
        drLogger.log_info(
            f"Not enough CCS points to cluster for {proteinName.removeprefix('/')}. Need at least 2 points.",
            True,
        )
        return None

    max_allowed_k = min(24, len(ccsArray) - 1)
    if max_allowed_k < 2:
        bestK = 1
    else:
        bestK = drClusterizer.find_best_k_with_silhouette(ccsArray)
        bestK = max(2, min(bestK, max_allowed_k))

    kmeans = KMeans(n_clusters=bestK, random_state=42)
    cluster_labels = kmeans.fit_predict(ccsArray)
    kmeans_centers = kmeans.cluster_centers_

    os.makedirs(clusterDir, exist_ok=True)
    existingClusterPdbs = [
        p.join(clusterDir, pdbFile)
        for pdbFile in os.listdir(clusterDir)
        if p.splitext(pdbFile)[1] == ".pdb"
    ]
    for existingPdb in existingClusterPdbs:
        os.remove(existingPdb)

    drClusterizer.kmeans_clusters_to_pdb(
        ccsArray,
        bestK=bestK,
        outDir=clusterDir,
        traj=trajectory,
        protName=str(proteinName.removeprefix("/")),
    )
    if savePlots is True:
        plot_kmeans_distribution(
            ccsArray,
            cluster_labels,
            kmeans_centers,
            clusterDir,
            proteinName,
            gas,
        )

    if visualiseRep is True:
        clusterPdbs = [p.join(clusterDir, pdbFile) for pdbFile in os.listdir(clusterDir) if p.splitext(pdbFile)[1] == ".pdb"]
        for clusterPdb in clusterPdbs:
            ## calculates the accurate CCS and each frame of the shadow GIF for the representative structure
            _ = visualise_shadow(clusterPdb, gas)
    
    return kmeans
######################################################################################
def plot_kmeans_distribution(
    data: np.ndarray,
    labels: np.ndarray,
    centers: np.ndarray,
    outDir,
    proteinName: str,
    gas: str,
    ) -> None:
    """
    Plot the KMeans cluster distribution for the CCS array.

    Args:
        data (np.ndarray): The 2D data array used for clustering.
        labels (np.ndarray): Cluster labels for each point.
        centers (np.ndarray): KMeans cluster centers.
        outDir (DirectoryPath): Directory to save the plot.
        proteinName (str): Protein name used for plot title.
        gas (str): Gas type used for the CCS calculation.
    """
    if data.shape[1] < 2:
        drLogger.log_info("KMeans distribution plot requires at least two dimensions.", True)
        return

    fig, ax = plt.subplots(figsize=(10, 7))
    scatter = ax.scatter(
        data[:, 0],
        data[:, 1],
        c=labels,
        cmap='tab20',
        s=50,
        edgecolor="k",
        linewidth=0.3,
        alpha=0.85,
    )


    ax.scatter(
        centers[:, 0],
        centers[:, 1],
        c=range(len(centers)),
        cmap='tab20',
        marker="X",
        s=150,
        edgecolor="Black",
        linewidth=1.0,
        label="Cluster centers",
    )

    ax.set_title(f"KMeans CCS Distribution for {proteinName.removeprefix('/')} ({gas})")
    ax.set_xlabel("CCS")
    ax.set_ylabel("Hull Area")
    ax.legend()
    ax.grid(True, linestyle="--", alpha=0.4)
    cbar = fig.colorbar(scatter, ax=ax)
    cbar.set_label("Cluster label")

    output_path = p.join(outDir, f"{proteinName.removeprefix('/')}__kmeans_ccs_distribution.svg")
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


######################################################################################################
## droplet residues (water models and ions) that are left out of the CCS: only the analyte is measured
DROPLET_RES_NAMES = ["HOH", "WAT", "TIP3", "T3P", "SOL", "OPC", "T4E", "T4D",
                     "NA", "Na+", "NA+", "CL", "Cl-", "CL-", "K", "K+"]

def analyte_atom_indices(universe: mda.Universe) -> np.ndarray:
    """Indices of every atom that is not droplet water or an ion (the protein plus any ligands)."""
    indices = np.where(~np.isin(universe.atoms.resnames, DROPLET_RES_NAMES))[0]
    if len(indices) == 0:
        raise ValueError("No analyte atoms found: every atom is water or an ion")
    return indices

######################################################################################################
def process_ccs_frame_chunk(frameArgs: tuple):
    """
    Process a chunk of trajectory frames to compute CCS values.
    """
    frameIndices, ccsDir, trajectoryPdb, trajectoryDcd, model, gas, logTimeStep = frameArgs
    results: List[tuple] = []
    universe: mda.Universe = mda.Universe(trajectoryPdb, trajectoryDcd)
    ## the droplet's water and ions are excluded, so the CCS is that of the analyte alone
    analyteAtoms = universe.atoms[analyte_atom_indices(universe)]

    for timeStep in frameIndices:
        universe.trajectory[timeStep]
        trajPdb = p.join(ccsDir, f"{timeStep}.pdb")
        analyteAtoms.write(trajPdb)
        ccs, hullArea, sasaArea = main(trajPdb, model, gas, str(CCS_ROTATIONS), str(CCS_RESOLUTION))
        ## DCDReporter writes its first frame at step = logInterval, so frame i is at (i+1) * interval (as in vitals/RMSD)
        results.append(((timeStep + 1) * logTimeStep, ccs, hullArea, sasaArea))

    return results


######################################################################################################
def get_log_interval(step: dict) -> tuple:
    """
    Returns the time between trajectory frames of a simulation step as (value, unit), e.g. (100.0, "ps").

    logInterval is a string such as "100 ps" in the config file, but drSim.process_sim_data converts it
    in place to a number of steps (and timestep to an OpenMM Quantity) when the step is run, so the
    per-step reports see the converted form. Both forms are handled here.
    """
    logInterval = step.get("logInterval")
    if logInterval is None:
        return None, None
    if isinstance(logInterval, str):
        value, timeUnit = logInterval.split()[:2]
        return float(value), timeUnit
    ## processed: logInterval is in steps, timestep is an OpenMM Quantity (or a string if not yet converted)
    timestep = step.get("timestep")
    if isinstance(timestep, str):
        timestepValue, timestepUnit = timestep.split()[:2]
        timestepPs = float(timestepValue) * {"fs": 0.001, "ps": 1.0, "ns": 1000.0}[timestepUnit]
    else:
        from openmm import unit
        timestepPs = timestep.value_in_unit(unit.picoseconds)
    return round(float(logInterval) * timestepPs, 6), "ps"


######################################################################################################
def calculate_ccs_for_protein(proteinArgs: tuple) -> None:
    """
    Calculate CCS values for all requested simulation steps for a single protein.
    """
    (
        pdbName,
        batchConfig,
        outDir,
        model,
        gas,
        trajectoryStride,
        simulationSteps,
        visualiseRep
    ) = proteinArgs

    subprocessCpus = max(1, int(batchConfig["hardwareInfo"].get("subprocessCpus", 1)))
    simInfo = batchConfig["simulationInfo"]
    savePlots = batchConfig.get("aftercareInfo", {}).get("ccsReporterInfo", {}).get("savePlots", False)

    for simulationStep in simulationSteps:
        timeForStep = time.time()
        stepInfo = next((step for step in simInfo if step["stepName"] == simulationStep), {})
        logTimeStep, logTimeUnit = get_log_interval(stepInfo)
        if not logTimeStep:
            continue
        simDir = p.join(outDir, pdbName, simulationStep)
        ccsDir = p.join(outDir, "00_ccs_analysis", pdbName, simulationStep)

        try:
            os.makedirs(ccsDir, exist_ok=True)
        except FileExistsError:
            pass
        except PermissionError:
            print(f"Permission denied: Unable to create {ccsDir}.")
            continue
        except Exception as exc:
            print(f"An error occurred: {exc}")
            continue

        if not p.isdir(simDir):
            print(f"Directory {simDir} does not exist. Skipping CCS calculation for {pdbName} at step {simulationStep}.")
            continue

        trajectoryDcd = p.join(simDir, "trajectory.dcd")
        trajectoryPdb = p.join(simDir, "trajectory.pdb")
        universe: mda.Universe = mda.Universe(trajectoryPdb, trajectoryDcd)
        ## cluster structures are written without the droplet, matching the CCS values
        traj: md.Trajectory = md.load(trajectoryDcd, top=trajectoryPdb).atom_slice(analyte_atom_indices(universe))
        trajectoryLength = len(universe.trajectory)
        timeSteps = list(range(0, trajectoryLength, trajectoryStride))

        if not timeSteps:
            continue
        if p.exists(p.join(ccsDir, "ccsReport.csv")):
            drLogger.log_info(f"Skipping CCS Analysis for {pdbName}", True)
        else:
            frameChunks = np.array_split(timeSteps, max(1, min(subprocessCpus, len(timeSteps))))
            frameChunks = [list(chunk) for chunk in frameChunks if len(chunk) > 0]
            chunkArgs = [
                (chunk, ccsDir, trajectoryPdb, trajectoryDcd, model, gas, logTimeStep)
                for chunk in frameChunks
            ]

            chunkResults = process_map(process_ccs_frame_chunk, chunkArgs, max_workers=max(1, len(chunkArgs)))
            allResults = [row for chunkResult in chunkResults for row in chunkResult]

            with open(p.join(ccsDir, "ccsReport.csv"), "w", encoding="utf-8") as f:
                f.write(f"Time ({logTimeUnit}), CCS (Å²), Convex Hull Area (Å²), SASA (Å²)\n")
                for timeValue, ccs, hullArea, sasaArea in sorted(allResults, key=lambda item: item[0]):
                    f.write(f"{timeValue}, {ccs}, {hullArea}, {sasaArea}\n")

            ccsPdbs = [p.join(ccsDir, pdbFile) for pdbFile in os.listdir(ccsDir) if p.splitext(pdbFile)[1] == ".pdb"]
            for ccsPdb in ccsPdbs:
                os.remove(ccsPdb)
        timeForStep = time.time() - timeForStep
        if  savePlots is True:
            plot_ccs_shadow_data(p.join(ccsDir, "ccsReport.csv"), gas, logTimeUnit)
        kmeansData = cluster_ccs_shadow_data(
            p.join(ccsDir, "ccsReport.csv"),
            traj,
            gas,
            pdbName,
            visualiseRep,
            savePlots,
        )
        create_ccs_report_html(
            ccsDir=ccsDir,
            rawCsv=p.join(ccsDir, "ccsReport.csv"),
            kmeansData=kmeansData,
            gas=gas,
            logTimeUnit=logTimeUnit,
            stride= trajectoryStride
        )


######################################################################################################
def calculate_ccs_shadow(batchConfig: dict):
    """
    Uses the Shadow Screen to calculate CCS.

    Proteins are distributed across the available parallelCPU workers, and each protein's
    frames are split into chunks for the available subprocessCpus workers.
    """
    parallelCPU = max(1, int(batchConfig["hardwareInfo"].get("parallelCPU", 1)))

    aftercareInfo = batchConfig.get("aftercareInfo", {})
    ccsReporterInfo = aftercareInfo.get("ccsReporterInfo", False)
    if not ccsReporterInfo:
        return

    outDir: DirectoryPath = batchConfig["pathInfo"]["outputDir"]
    pdbDir: DirectoryPath = batchConfig["pathInfo"]["inputDir"]

    
    pdbFilesInt = [p.join(pdbDir, pdbFile) for pdbFile in os.listdir(pdbDir) if p.splitext(pdbFile)[1] == ".pdb"]
    pdbNames = []
    for file in pdbFilesInt:
        pdbNames.append(file.removesuffix(".pdb").removeprefix(pdbDir+"/"))

    trajectoryStride = ccsReporterInfo["stride"]
    model = ccsReporterInfo["model"]
    gas = ccsReporterInfo["gas"]
    simulationSteps = ccsReporterInfo["steps"]
    visualiseRep= ccsReporterInfo.get("visualiseRepresentation")

    proteinArgs = [
        (pdbName, batchConfig, outDir, model, gas, trajectoryStride, simulationSteps, visualiseRep)
        for pdbName in pdbNames
    ]

    process_map(
        calculate_ccs_for_protein,
        proteinArgs,
        max_workers=max(1, min(parallelCPU, len(proteinArgs))),
    )
    log_ccs_to_methods(ccsReporterInfo, simulationSteps)
    return
######################################################################################################