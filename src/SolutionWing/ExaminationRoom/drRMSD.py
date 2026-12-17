from __future__ import annotations

import argparse
from pathlib import Path
from typing import Tuple
from os import path as p
import MDAnalysis as mda
from UtilitiesCloset import drImaging
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from jinja2 import Environment, FileSystemLoader
from MDAnalysis.analysis import align, rms
from UtilitiesCloset import drMethodsWriter
from ExaminationRoom import drReportAssets
from UtilitiesCloset.drCustomClasses import FilePath


DEFAULT_RMSD_SELECTION = "name CA"
DEFAULT_RMSF_SELECTION = "protein and name CA"
DEFAULT_STRIDE = 1
REPORT_PLOT_HEIGHT = 780


def calculate_rmsd(
    universe: mda.Universe,
    reference: mda.Universe,
    selection: str = DEFAULT_RMSD_SELECTION,
    refFrame: int = 0,
) -> np.ndarray:
    rmsdRunner = rms.RMSD(universe, reference, select=selection, ref_frame=refFrame)
    rmsdRunner.run()

    results = np.asarray(rmsdRunner.results.rmsd)
    if results.ndim == 1:
        results = results[None, :]

    if results.shape[1] >= 3:
        frameNumbers = results[:, 0]
        times = results[:, 1]
        rmsdValues = results[:, 2]
    else:
        frameNumbers = np.arange(results.shape[0], dtype=int)
        times = np.zeros(results.shape[0], dtype=float)
        rmsdValues = results[:, 0]

    return np.column_stack([frameNumbers, times, rmsdValues])


def frame_times_ps(simPath: Path, nFrames: int) -> np.ndarray | None:
    """
    Simulation time (ps) of each trajectory frame.

    drMD writes trajectories with mdtraj's DCDReporter, which stores no timing in the DCD header,
    so the times MDAnalysis reports (1 AKMA unit = 0.0489 ps per frame) are meaningless.
    vitals_report.csv is written by a StateDataReporter with the same report interval as the DCD,
    so it has one row per frame with the true time.

    Returns:
        np.ndarray | None: One time per frame, or None if vitals_report.csv is missing or does not match
    """
    vitalsCsv = drReportAssets.find_reporter_file(str(simPath), "vitals_report.csv")
    if vitalsCsv is None:
        return None
    try:
        times = pd.read_csv(vitalsCsv)["Time (ps)"].to_numpy(dtype=float)
    except (KeyError, ValueError, pd.errors.ParserError):
        return None
    return times if len(times) == nFrames else None


def calculate_rmsf(
    pdbFile: Path,
    universe: mda.Universe,
    selection: str = DEFAULT_RMSF_SELECTION,
    stride: int = DEFAULT_STRIDE,
) -> Tuple[np.ndarray, np.ndarray]:
    sampledPositions = np.array([ts.positions.copy() for ts in universe.trajectory[:: max(1, stride)]])
    if sampledPositions.size == 0:
        raise ValueError(f"No frames were available for RMSF calculation in {pdbFile}")

    sampledUniverse = mda.Universe(str(pdbFile))
    sampledUniverse.load_new(sampledPositions)

    average = align.AverageStructure(sampledUniverse, sampledUniverse, select=selection, ref_frame=0).run()
    reference = average.results.universe
    align.AlignTraj(sampledUniverse, reference, select=selection, in_memory=True).run()

    selectedAtoms = sampledUniverse.select_atoms(selection)
    if len(selectedAtoms) == 0:
        raise ValueError(f"Selection '{selection}' returned no atoms for {pdbFile}")

    rmsfRunner = rms.RMSF(selectedAtoms).run()
    return selectedAtoms.resids.copy(), np.asarray(rmsfRunner.results.rmsf)


def write_output_files(
    rmsdPath: Path,
    rmsfPath: Path,
    rmsdInitialData: np.ndarray,
    rmsdAverageData: np.ndarray,
    rmsfResids: np.ndarray,
    rmsfValues: np.ndarray,
    xLabel: str = "Time (ps)",
) -> None:
    rmsdRowCount = max(rmsdInitialData.shape[0], rmsdAverageData.shape[0])
    rmsdCombined = np.full((rmsdRowCount, 4), np.nan, dtype=float)

    if rmsdInitialData.size:
        initialRows = rmsdInitialData.shape[0]
        rmsdCombined[:initialRows, 0] = rmsdInitialData[:, 0]
        rmsdCombined[:initialRows, 1] = rmsdInitialData[:, 1]
        rmsdCombined[:initialRows, 2] = rmsdInitialData[:, 2]

    if rmsdAverageData.size:
        averageRows = rmsdAverageData.shape[0]
        rmsdCombined[:averageRows, 3] = rmsdAverageData[:, 2]

    np.savetxt(
        rmsdPath.with_suffix(".csv"),
        rmsdCombined,
        header=f"Frame,{xLabel.replace(' ', '')},RMSD initial(A),RMSD average(A)",
        fmt=["%.0f", "%.3f", "%.4f", "%.4f"],
        delimiter=",",
    )

    np.savetxt(
        rmsfPath.with_suffix(".csv"),
        np.column_stack([rmsfResids, rmsfValues]),
        header="ResidueID, RMSF(A)",
        fmt=["%d", "%.6f"],
        delimiter=",",
    )


def build_rmsd_figure(rmsdData: np.ndarray, title: str, lineColor: str, xLabel: str = "Time (ps)") -> go.Figure:
    fig = go.Figure()
    if rmsdData.size:
        fig.add_trace(
            go.Scatter(
                x=rmsdData[:, 1],
                y=rmsdData[:, 2],
                mode="lines",
                name="RMSD",
                line=dict(color=lineColor, width=2),
                hovertemplate=f"{xLabel}: %{{x:.3f}}<br>RMSD: %{{y:.4f}} Å<extra></extra>",
            )
        )
    fig.update_layout(
        template="plotly_dark",
        title=title,
        xaxis_title=xLabel,
        yaxis_title="RMSD (Å)",
        height=REPORT_PLOT_HEIGHT,
        margin=dict(l=60, r=30, t=60, b=60),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1),
    )
    if not rmsdData.size:
        fig.add_annotation(
            text="No RMSD data available.",
            x=0.5,
            y=0.5,
            xref="paper",
            yref="paper",
            showarrow=False,
        )
    return fig


def build_rmsf_figure(rmsfResids: np.ndarray, rmsfValues: np.ndarray) -> go.Figure:
    fig = go.Figure()
    if rmsfValues.size:
        fig.add_trace(
            go.Scatter(
                x=rmsfResids,
                y=rmsfValues,
                mode="lines+markers",
                name="RMSF",
                line=dict(color="#ffe14d", width=2),
                marker=dict(size=6),
                hovertemplate="Residue %{x}<br>RMSF: %{y:.4f} Å<extra></extra>",
            )
        )
    fig.update_layout(
        template="plotly_dark",
        title="Residue RMSF",
        xaxis_title="Residue ID",
        yaxis_title="RMSF (Å)",
        height=REPORT_PLOT_HEIGHT,
        margin=dict(l=60, r=30, t=60, b=60),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1),
    )
    if not rmsfValues.size:
        fig.add_annotation(
            text="No RMSF data available.",
            x=0.5,
            y=0.5,
            xref="paper",
            yref="paper",
            showarrow=False,
        )
    return fig


def render_rmsd_report(
    reportPath: Path,
    simPath: Path,
    topologyPath: Path,
    trajectoryPath: Path,
    rmsdSelection: str,
    rmsfSelection: str,
    stride: int,
    rmsdInitialData: np.ndarray,
    rmsdAverageData: np.ndarray,
    rmsfResids: np.ndarray,
    rmsfValues: np.ndarray,
    rmsdPath: Path,
    rmsfPath: Path,
    xLabel: str = "Time (ps)",
) -> None:
    templateDir = Path(__file__).resolve().parent
    env = Environment(loader=FileSystemLoader(str(templateDir)), autoescape=True)
    template = env.get_template("rmsd_template.html")

    rmsdCsv = rmsdPath.with_suffix(".csv")
    rmsfCsv = rmsfPath.with_suffix(".csv")

    plotDir = reportPath.parent / "00_plotly_plots"
    assetsDir = drReportAssets.assets_dir_for_step(str(reportPath.parent))
    cssHref = drReportAssets.copy_report_css(str(reportPath.parent))
    rmsdInitialPlotPath = plotDir / "rmsd_initial_plot.html"
    rmsdAveragePlotPath = plotDir / "rmsd_average_plot.html"
    rmsfPlotPath = plotDir / "rmsf_plot.html"

    drReportAssets.write_plotly_figure(
        build_rmsd_figure(rmsdInitialData, "RMSD to Initial Structure", "#39ff7a", xLabel),
        str(rmsdInitialPlotPath), assetsDir)
    drReportAssets.write_plotly_figure(
        build_rmsd_figure(rmsdAverageData, "RMSD to Average Structure", "#33e6ff", xLabel),
        str(rmsdAveragePlotPath), assetsDir)
    drReportAssets.write_plotly_figure(
        build_rmsf_figure(rmsfResids, rmsfValues),
        str(rmsfPlotPath), assetsDir)

    embeddedCsvFiles = []
    for csvLabel, csvPath in (
        ("RMSD", rmsdCsv),
        ("RMSF", rmsfCsv),
    ):
        if csvPath.is_file():
            embeddedCsvFiles.append(
                {
                    "label": csvLabel,
                    "fileName": csvPath.name,
                    "href": Path(p.relpath(csvPath, reportPath.parent)).as_posix(),
                }
            )

    context = {
        "cssHref": cssHref,
        "rmsd_data": {
            "systemName": simPath.parent.name,
            "stepName": simPath.name,
            "nFrames": int(rmsdInitialData.shape[0]),
            "reportPath": reportPath.name,
            "description": "Interactive RMSD and RMSF analysis for a single trajectory.",
            "inputRoot": str(simPath),
            "analysisStep": "RMSD / RMSF",
            "reportTitle": f"RMSD Report - {simPath.name}",
            "topologyPdb": str(topologyPath),
            "trajectoryDcd": str(trajectoryPath),
            "outputDir": str(reportPath.parent),
            "rmsdSelection": rmsdSelection,
            "rmsfSelection": rmsfSelection,
            "stride": stride,
            "frameCount": int(rmsdInitialData.shape[0]),
            "rmsdInitialMean": f"{float(np.nanmean(rmsdInitialData[:, 2])):.3f}" if rmsdInitialData.size else "nan",
            "rmsdAverageMean": f"{float(np.nanmean(rmsdAverageData[:, 2])):.3f}" if rmsdAverageData.size else "nan",
            "rmsfMax": f"{float(np.nanmax(rmsfValues)):.3f}" if rmsfValues.size else "nan",
            "rmsdReport": rmsdPath.name,
            "rmsfReport": rmsfPath.name,
            "rmsdInitialPlot": Path(p.relpath(rmsdInitialPlotPath, reportPath.parent)).as_posix(),
            "rmsdAveragePlot": Path(p.relpath(rmsdAveragePlotPath, reportPath.parent)).as_posix(),
            "rmsfPlot": Path(p.relpath(rmsfPlotPath, reportPath.parent)).as_posix(),
            "embeddedCsvFiles": embeddedCsvFiles,
            "trajectoryRows": [
                {
                    "run": simPath.name,
                    "frames": int(rmsdInitialData.shape[0]),
                    "rmsdInitialMean": f"{float(np.nanmean(rmsdInitialData[:, 2])):.3f}" if rmsdInitialData.size else "nan",
                    "rmsdAverageMean": f"{float(np.nanmean(rmsdAverageData[:, 2])):.3f}" if rmsdAverageData.size else "nan",
                    "rmsfPoints": int(rmsfValues.size),
                    "rmsdFile": rmsdPath.name,
                    "rmsfFile": rmsfPath.name,
                }
            ],
        }
    }

    reportPath.write_text(template.render(**context), encoding="utf-8")


def main(simDir: FilePath) -> None:
    outputDir = simDir
    stride = DEFAULT_STRIDE
    rmsdSelection = DEFAULT_RMSD_SELECTION
    rmsfSelection = DEFAULT_RMSF_SELECTION
    
    drMethodsWriter.add_analysis_step_to_log("RMSD")
    drMethodsWriter.add_parameter_to_analysis_log("RMSD", "stepName", "all")
    drMethodsWriter.add_parameter_to_analysis_log("RMSD", "selectionRMSD", rmsdSelection)
    drMethodsWriter.add_parameter_to_analysis_log("RMSD", "selectionRMSF", rmsfSelection)
    drMethodsWriter.add_parameter_to_analysis_log("RMSD", "stride", stride)

    simPath = Path(simDir).expanduser().resolve()
    if not simPath.is_dir():
        raise NotADirectoryError(f"Simulation directory does not exist: {simPath}")

    trajectoryPath = simPath / "trajectory.dcd"
    topologyPath = simPath / "trajectory.pdb"
    if not trajectoryPath.is_file():
        raise FileNotFoundError(f"Trajectory file does not exist: {trajectoryPath}")
    if not topologyPath.is_file():
        raise FileNotFoundError(f"Topology file does not exist: {topologyPath}")

    outputPath = Path(outputDir).expanduser().resolve() if outputDir else simPath
    outputPath.mkdir(parents=True, exist_ok=True)

    ## data files live with the other reporters (drCheckup.tidy_up's folder)
    dataPath = outputPath / drReportAssets.REPORTERS_DIRNAME
    dataPath.mkdir(parents=True, exist_ok=True)
    rmsdPath = dataPath / "rmsd.dat"
    rmsfPath = dataPath / "rmsf.dat"
    reportPath = outputPath / "rmsd_report.html"

    universe = mda.Universe(str(topologyPath), str(trajectoryPath))
    ## keep chains / ligands in the same periodic image (solution-phase boxes)
    drImaging.add_mda_imaging(universe)

    referenceInitial = mda.Universe(str(topologyPath), str(trajectoryPath))
    drImaging.add_mda_imaging(referenceInitial)
    rmsdInitialData = calculate_rmsd(universe, referenceInitial, rmsdSelection, refFrame=0)

    averageStructure = align.AverageStructure(universe, universe, select=rmsdSelection, ref_frame=0).run()
    referenceAverage = averageStructure.results.universe
    rmsdAverageData = calculate_rmsd(universe, referenceAverage, rmsdSelection, refFrame=0)

    rmsfResids, rmsfValues = calculate_rmsf(topologyPath, universe, rmsfSelection, stride)

    ## replace MDAnalysis's DCD-header times (meaningless for drMD trajectories) with the real ones
    times = frame_times_ps(simPath, rmsdInitialData.shape[0])
    if times is not None:
        xLabel = "Time (ps)"
    else:
        times, xLabel = rmsdInitialData[:, 0], "Frame"
    rmsdInitialData[:, 1] = times
    rmsdAverageData[:, 1] = times

    write_output_files(
        rmsdPath,
        rmsfPath,
        rmsdInitialData,
        rmsdAverageData,
        rmsfResids,
        rmsfValues,
        xLabel,
    )
    render_rmsd_report(
        reportPath=reportPath,
        simPath=simPath,
        topologyPath=topologyPath,
        trajectoryPath=trajectoryPath,
        rmsdSelection=rmsdSelection,
        rmsfSelection=rmsfSelection,
        stride=stride,
        rmsdInitialData=rmsdInitialData,
        rmsdAverageData=rmsdAverageData,
        rmsfResids=rmsfResids,
        rmsfValues=rmsfValues,
        rmsdPath=rmsdPath,
        rmsfPath=rmsfPath,
        xLabel=xLabel,
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Generate RMSD and RMSF report for a simulation directory.")
    parser.add_argument("simDir", help="Path to the simulation directory")
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    main(simDir=args.simDir)
