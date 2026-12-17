#!/usr/bin/env python3
"""CCS analysis of ESI trajectories with ShadowScreen (the same binary and settings as the GasWing): per-frame CCS of the
analyte with the droplet's water and ions removed, CCS clustering and the CCS report."""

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
from typing import List, Optional
from UtilitiesCloset.drCustomClasses import DirectoryPath

## get ShadowScreen Executable
THISDIR = p.dirname(__file__)
## A single ShadowScreen binary handles every mode:
##   all-atom (default) or coarse-grained (--cg), CCS only (--ccs),
##   per-rotation debug grids (--debug [--smooth]) and the max-CCS grid (--save-max)
SHADOWSCREEN_EXE = p.join(THISDIR, "ShadowScreen")

## representation names (ccsReporterInfo["model"]) that map to the coarse-grained model
COARSE_GRAINED_REPRESENTATIONS = ("CG", "CA")

## settings used for every trajectory-frame CCS in the CCS report (recorded in the methods log)
CCS_ROTATIONS: int = 200
CCS_RESOLUTION: float = 0.75
CCS_CORRECTION_TEXT: str = "No empirical correction was applied: the calibrated ShadowScreen CCS was used directly."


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


def ensure_shadowscreen_executable() -> None:
    """Make sure the ShadowScreen binary exists and has its execute bit set."""
    if not p.isfile(SHADOWSCREEN_EXE):
        raise FileNotFoundError(f"ShadowScreen binary not found at {SHADOWSCREEN_EXE}")
    if not os.access(SHADOWSCREEN_EXE, os.X_OK):
        os.chmod(SHADOWSCREEN_EXE, os.stat(SHADOWSCREEN_EXE).st_mode | 0o755)


def representation_flags(representation: Optional[str]) -> List[str]:
    """Return the ShadowScreen flags for a representation: [] for all-atom, ["--cg"] for coarse-grained."""
    if representation is not None and str(representation).upper() in COARSE_GRAINED_REPRESENTATIONS:
        return ["--cg"]
    return []


def run_shadowscreen(arguments: List[str]) -> subprocess.CompletedProcess:
    """Run the ShadowScreen binary with the given arguments, raising a clear error if it fails."""
    ensure_shadowscreen_executable()
    shadowScreenArgs: List[str] = [SHADOWSCREEN_EXE] + [str(arg) for arg in arguments]
    try:
        return subprocess.run(
            shadowScreenArgs,
            capture_output=True,
            check=True,
            text=True,
            env=os.environ,
        )
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"ShadowScreen failed ({' '.join(shadowScreenArgs)}): {exc.stderr or exc.stdout}") from exc


def correct_ccs(ccsRaw: float, probe: Optional[str] = None) -> float:
    """
    Return the CCS reported by ShadowScreen. The binary is calibrated, so no empirical correction is applied.
    Kept as the single place to adjust CCS values should a correction ever be needed again;
    probe is accepted so that callers (e.g. drMeta) can pass it.
    """
    return ccsRaw


def visualise_shadow(pdbFile, probe: str) -> float:
    from PIL import Image, ImageOps
    outDir= p.dirname(pdbFile)
    pdbName= p.basename(pdbFile).removesuffix(".pdb")
    outputImagePath = p.join(outDir, f"{pdbName}_shadow.gif")
    shadowDir= outDir+"/debug_shadows"
    ## --ccs keeps stdout to the CCS value; --debug writes debug_shadows/<pdbName>_rot_NNN.ppm
    run_shadowscreen([pdbFile, "250", "0.3", "--gas", probe, "--output-dir", outDir, "--debug", "--smooth", "--ccs"])

    ppmFiles = [p.join(shadowDir, frameFile) for frameFile in os.listdir(shadowDir) if p.splitext(frameFile)[1] == ".ppm"]
    ppmFiles.sort(key=lambda x: int(x.split("_")[-1].split(".")[0]))
    
    invertedFrames = []
    for imagePath in ppmFiles:
        # Open inside a context manager to ensure the file handle closes properly
        with Image.open(imagePath) as img:
            img.load() # <-- CRITICAL: Forces Pillow to read the raw pixel data into RAM instantly
            rgbImg = img.convert("RGB")
            invertedRgb = ImageOps.invert(rgbImg)
            
            finalFrame = invertedRgb.convert("P", palette=Image.ADAPTIVE)
            invertedFrames.append(finalFrame) # Safely stored entirely in memory

    if invertedFrames:
        invertedFrames[0].save(
            outputImagePath,
            format="GIF",
            save_all=True,
            append_images=invertedFrames[1:],
            duration=50,
            loop=0
        )

    normalFrames= []
    clusterNumber= pdbName.removesuffix(".pdb").split("_")[-1]
    outputImagePath = p.join(outDir, f"cluster_{clusterNumber}.gif")
    for imagePath in ppmFiles:
        # Open inside a context manager to ensure the file handle closes properly
        with Image.open(imagePath) as img:
            img.load() # <-- CRITICAL: Forces Pillow to read the raw pixel data into RAM instantly
            normalFrames.append(img) # Safely stored entirely in memory
    if normalFrames:
        normalFrames[0].save(
            outputImagePath,
            format="GIF",
            save_all=True,
            append_images=normalFrames[1:],
            duration=50,
            loop=0
        )


    # Now it is 100% safe to clear the directory, as Python no longer relies on the disk files
    shutil.rmtree(shadowDir, ignore_errors=True)
    shutil.rmtree(outDir + "/debug_gifs", ignore_errors=True)
    return outputImagePath


def main(pdbFile, representation, probe, rotations, resolution) -> float:
    result = run_shadowscreen(
        [pdbFile, str(rotations), str(resolution), "--gas", probe, "--ccs"] + representation_flags(representation)
    )
    ccsRaw = float(result.stdout.strip().splitlines()[-1])
    ccsCorrected = correct_ccs(ccsRaw, probe)
    get_frame_shadow(pdbFile, representation, probe)
    return ccsCorrected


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
    currentByte = 0
    bitCount = 0

    for value in pixels:
        # Ensure we have an integer
        value = int(value)

        # Threshold to binary
        bit = 1 if value >= threshold else 0

        currentByte = (currentByte << 1) | bit
        bitCount += 1

        if bitCount == 8:
            out.append(currentByte)
            currentByte = 0
            bitCount = 0

    # Pad the final byte if necessary
    if bitCount:
        currentByte <<= (8 - bitCount)
        out.append(currentByte)

    return bytes(out)

def _find_max_ccs_debug_ppm(outputDir: str, pdbBaseName: str) -> str:
    """
    Locate the max-CCS PPM written by ShadowScreen --save-max.
    The binary names it <pdbName>_max_ccs_rot_NNN.ppm; <pdbName>_max_ccs.ppm is also accepted.
    """
    prefix = f"{pdbBaseName}_max_ccs"
    for root, _, files in os.walk(outputDir):
        for filename in files:
            if not filename.lower().endswith(".ppm"):
                continue
            stem = filename[:-4]
            if stem == prefix or stem.startswith(f"{prefix}_rot_"):
                return p.join(root, filename)
    return ""


def get_frame_shadow(pdbFile, representation, probe):
    outDir= p.dirname(pdbFile)
    pdbBaseName = p.basename(pdbFile).removesuffix(".pdb")
    # Use a per-call temp directory so parallel workers do not race on output files.
    shadowOutDir = tempfile.mkdtemp(prefix=f"shadow_{pdbBaseName}_", dir=outDir)
    try:
        run_shadowscreen(
            [pdbFile, "100", "0.25", "--gas", probe, "--save-max", "--output-dir", shadowOutDir, "--ccs"]
            + representation_flags(representation)
        )
    except RuntimeError as exc:
        shutil.rmtree(shadowOutDir, ignore_errors=True)
        raise RuntimeError(f"Shadow frame generation failed for {pdbFile}: {exc}") from exc

    pdbName = pdbBaseName
    framePpm = _find_max_ccs_debug_ppm(shadowOutDir, pdbBaseName)
    if not framePpm or not p.isfile(framePpm):
        generatedFiles = os.listdir(shadowOutDir) if os.path.isdir(shadowOutDir) else "n/a"
        shutil.rmtree(shadowOutDir, ignore_errors=True)
        raise FileNotFoundError(f"Shadow debug image not found for {pdbFile} under {shadowOutDir}. Generated files: {generatedFiles}")

    width, height, pixels = read_image(framePpm)

    bitmap = ppm_to_bitmap(width, height, pixels, 128)

    frameDir= outDir+"/frames/frame_"+ pdbName +".bin"
    os.makedirs(outDir+"/frames", exist_ok=True)
    with open(frameDir, "wb") as f:
        f.write(width.to_bytes(4, "little"))
        f.write(height.to_bytes(4, "little"))
        f.write(bitmap)
    shutil.rmtree(shadowOutDir, ignore_errors=True)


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
    x = pd.to_numeric(df.iloc[:, 0], errors="coerce").astype(float)
    y = pd.to_numeric(df.iloc[:, 1], errors="coerce").astype(float)

    valid = np.isfinite(x) & np.isfinite(y)
    x = x[valid]
    y = y[valid]

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.scatter(x, y, s=60, edgecolor='k', linewidth=0.3, label=f"CCS ({gas})")

    ax.set_title('CCS Analysis Over Time')
    ax.set_xlabel(f'Time Step ({logTimeUnit})')
    ax.set_ylabel(f'$^{{TH}}CCS_{{{gas}}} (Å^2)$')
    ax.legend()
    ax.grid()
    fig.tight_layout()
    outputPath = p.splitext(csvFile)[0] + "_CCSAnalysisOverTime.svg"
    fig.savefig(outputPath, dpi=300)
    plt.close(fig)
    return outputPath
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

    maxAllowedK = min(24, len(ccsArray) - 1)
    if maxAllowedK < 2:
        bestK = 1
    else:
        bestK = drClusterizer.find_best_k_with_silhouette(ccsArray)
        bestK = max(2, min(bestK, maxAllowedK))

    kmeans = KMeans(n_clusters=bestK, random_state=42)
    clusterLabels = kmeans.fit_predict(ccsArray)
    kmeansCenters = kmeans.cluster_centers_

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
        kmeansModel=kmeans,
    )
    if savePlots is True:
        plot_kmeans_distribution(
            ccsArray,
            clusterLabels,
            kmeansCenters,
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
    ax.set_xlabel("CCS (Å²)")
    ax.set_ylabel("Radius of Gyration (Å)")
    ax.legend()
    ax.grid(True, linestyle="--", alpha=0.4)
    cbar = fig.colorbar(scatter, ax=ax)
    cbar.set_label("Cluster label")

    outputPath = p.join(outDir, f"{proteinName.removeprefix('/')}__kmeans_ccs_distribution.svg")
    fig.tight_layout()
    fig.savefig(outputPath, dpi=300)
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
    ## the droplet's water and ions are excluded, so the CCS (and Rg) is that of the analyte alone
    analyteAtoms = universe.atoms[analyte_atom_indices(universe)]

    for timeStep in frameIndices:
        universe.trajectory[timeStep]
        trajPdb = p.join(ccsDir, f"{timeStep}.pdb")
        rg = analyteAtoms.radius_of_gyration()
        analyteAtoms.write(trajPdb)
        ccs= main(trajPdb, model, gas, str(CCS_ROTATIONS), str(CCS_RESOLUTION))
        ## DCDReporter writes its first frame at step = logInterval, so frame i is at (i+1) * interval (as in vitals/RMSD)
        results.append(((timeStep + 1) * logTimeStep, ccs, rg))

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
                f.write(f"Time ({logTimeUnit}), CCS (Å²), Radius of Gyration (Å)\n")
                for timeValue, ccs, rg in sorted(allResults, key=lambda item: item[0]):
                    f.write(f"{timeValue}, {ccs}, {rg}\n")

            ccsPdbs = [p.join(ccsDir, pdbFile) for pdbFile in os.listdir(ccsDir) if p.splitext(pdbFile)[1] == ".pdb"]
            for ccsPdb in ccsPdbs:
                os.remove(ccsPdb)
        timeForStep = time.time() - timeForStep
        if  savePlots is True:
            plot_ccs_shadow_data(p.join(ccsDir, "ccsReport.csv"), gas, logTimeUnit)
        ## the CCS table has one row per sampled frame, so clusters are looked up in the strided trajectory
        kmeansData = cluster_ccs_shadow_data(
            p.join(ccsDir, "ccsReport.csv"),
            traj[::trajectoryStride],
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
    simInfo = batchConfig["simulationInfo"]
    
    pdbFiles = [p.join(pdbDir, pdbFile) for pdbFile in os.listdir(pdbDir) if p.splitext(pdbFile)[1] == ".pdb"]
    pdbNames = []
    for file in pdbFiles:
        pdbNames.append(p.splitext(p.basename(file))[0])

    trajectoryStride = ccsReporterInfo["stride"]
    model = ccsReporterInfo["model"]
    gas = ccsReporterInfo["gas"]
    simulationSteps = ccsReporterInfo["steps"]
    visualiseRep= ccsReporterInfo.get("visualiseRepresentation")

    for simulationStep in simulationSteps:
        stepInfo = next((step for step in simInfo if step["stepName"] == simulationStep), {})
        logTimeStep, logTimeUnit = get_log_interval(stepInfo)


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