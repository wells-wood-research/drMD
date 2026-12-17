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
    ref_frame: int = 0,
) -> np.ndarray:
    rmsd_runner = rms.RMSD(universe, reference, select=selection, ref_frame=ref_frame)
    rmsd_runner.run()

    results = np.asarray(rmsd_runner.results.rmsd)
    if results.ndim == 1:
        results = results[None, :]

    if results.shape[1] >= 3:
        frame_numbers = results[:, 0]
        times = results[:, 1]
        rmsd_values = results[:, 2]
    else:
        frame_numbers = np.arange(results.shape[0], dtype=int)
        times = np.zeros(results.shape[0], dtype=float)
        rmsd_values = results[:, 0]

    return np.column_stack([frame_numbers, times, rmsd_values])


def frame_times_ps(sim_dir: Path, n_frames: int) -> np.ndarray | None:
    """
    Simulation time (ps) of each trajectory frame.

    drMD writes trajectories with mdtraj's DCDReporter, which stores no timing in the DCD header,
    so the times MDAnalysis reports (1 AKMA unit = 0.0489 ps per frame) are meaningless.
    vitals_report.csv is written by a StateDataReporter with the same report interval as the DCD,
    so it has one row per frame with the true time.

    Returns:
        np.ndarray | None: One time per frame, or None if vitals_report.csv is missing or does not match
    """
    vitals_csv = drReportAssets.find_reporter_file(str(sim_dir), "vitals_report.csv")
    if vitals_csv is None:
        return None
    try:
        times = pd.read_csv(vitals_csv)["Time (ps)"].to_numpy(dtype=float)
    except (KeyError, ValueError, pd.errors.ParserError):
        return None
    return times if len(times) == n_frames else None


def calculate_rmsf(
    pdb_file: Path,
    universe: mda.Universe,
    selection: str = DEFAULT_RMSF_SELECTION,
    stride: int = DEFAULT_STRIDE,
) -> Tuple[np.ndarray, np.ndarray]:
    sampled_positions = np.array([ts.positions.copy() for ts in universe.trajectory[:: max(1, stride)]])
    if sampled_positions.size == 0:
        raise ValueError(f"No frames were available for RMSF calculation in {pdb_file}")

    sampled_universe = mda.Universe(str(pdb_file))
    sampled_universe.load_new(sampled_positions)

    average = align.AverageStructure(sampled_universe, sampled_universe, select=selection, ref_frame=0).run()
    reference = average.results.universe
    align.AlignTraj(sampled_universe, reference, select=selection, in_memory=True).run()

    selected_atoms = sampled_universe.select_atoms(selection)
    if len(selected_atoms) == 0:
        raise ValueError(f"Selection '{selection}' returned no atoms for {pdb_file}")

    rmsf_runner = rms.RMSF(selected_atoms).run()
    return selected_atoms.resids.copy(), np.asarray(rmsf_runner.results.rmsf)


def write_output_files(
    rmsd_path: Path,
    rmsf_path: Path,
    rmsd_initial_data: np.ndarray,
    rmsd_average_data: np.ndarray,
    rmsf_resids: np.ndarray,
    rmsf_values: np.ndarray,
    x_label: str = "Time (ps)",
) -> None:
    rmsd_row_count = max(rmsd_initial_data.shape[0], rmsd_average_data.shape[0])
    rmsd_combined = np.full((rmsd_row_count, 4), np.nan, dtype=float)

    if rmsd_initial_data.size:
        initial_rows = rmsd_initial_data.shape[0]
        rmsd_combined[:initial_rows, 0] = rmsd_initial_data[:, 0]
        rmsd_combined[:initial_rows, 1] = rmsd_initial_data[:, 1]
        rmsd_combined[:initial_rows, 2] = rmsd_initial_data[:, 2]

    if rmsd_average_data.size:
        average_rows = rmsd_average_data.shape[0]
        rmsd_combined[:average_rows, 3] = rmsd_average_data[:, 2]

    np.savetxt(
        rmsd_path.with_suffix(".csv"),
        rmsd_combined,
        header=f"Frame,{x_label.replace(' ', '')},RMSD initial(A),RMSD average(A)",
        fmt=["%.0f", "%.3f", "%.4f", "%.4f"],
        delimiter=",",
    )

    np.savetxt(
        rmsf_path.with_suffix(".csv"),
        np.column_stack([rmsf_resids, rmsf_values]),
        header="ResidueID, RMSF(A)",
        fmt=["%d", "%.6f"],
        delimiter=",",
    )


def build_rmsd_figure(rmsd_data: np.ndarray, title: str, line_color: str, x_label: str = "Time (ps)") -> go.Figure:
    fig = go.Figure()
    if rmsd_data.size:
        fig.add_trace(
            go.Scatter(
                x=rmsd_data[:, 1],
                y=rmsd_data[:, 2],
                mode="lines",
                name="RMSD",
                line=dict(color=line_color, width=2),
                hovertemplate=f"{x_label}: %{{x:.3f}}<br>RMSD: %{{y:.4f}} Å<extra></extra>",
            )
        )
    fig.update_layout(
        template="plotly_dark",
        title=title,
        xaxis_title=x_label,
        yaxis_title="RMSD (Å)",
        height=REPORT_PLOT_HEIGHT,
        margin=dict(l=60, r=30, t=60, b=60),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1),
    )
    if not rmsd_data.size:
        fig.add_annotation(
            text="No RMSD data available.",
            x=0.5,
            y=0.5,
            xref="paper",
            yref="paper",
            showarrow=False,
        )
    return fig


def build_rmsf_figure(rmsf_resids: np.ndarray, rmsf_values: np.ndarray) -> go.Figure:
    fig = go.Figure()
    if rmsf_values.size:
        fig.add_trace(
            go.Scatter(
                x=rmsf_resids,
                y=rmsf_values,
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
    if not rmsf_values.size:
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
    report_path: Path,
    sim_dir: Path,
    topology_path: Path,
    trajectory_path: Path,
    rmsd_selection: str,
    rmsf_selection: str,
    stride: int,
    rmsd_initial_data: np.ndarray,
    rmsd_average_data: np.ndarray,
    rmsf_resids: np.ndarray,
    rmsf_values: np.ndarray,
    rmsd_path: Path,
    rmsf_path: Path,
    x_label: str = "Time (ps)",
) -> None:
    template_dir = Path(__file__).resolve().parent
    env = Environment(loader=FileSystemLoader(str(template_dir)), autoescape=True)
    template = env.get_template("rmsd_template.html")

    rmsd_csv = rmsd_path.with_suffix(".csv")
    rmsf_csv = rmsf_path.with_suffix(".csv")

    plot_dir = report_path.parent / "00_plotly_plots"
    assets_dir = drReportAssets.assets_dir_for_step(str(report_path.parent))
    css_href = drReportAssets.copy_report_css(str(report_path.parent))
    rmsd_initial_plot_path = plot_dir / "rmsd_initial_plot.html"
    rmsd_average_plot_path = plot_dir / "rmsd_average_plot.html"
    rmsf_plot_path = plot_dir / "rmsf_plot.html"

    drReportAssets.write_plotly_figure(
        build_rmsd_figure(rmsd_initial_data, "RMSD to Initial Structure", "#39ff7a", x_label),
        str(rmsd_initial_plot_path), assets_dir)
    drReportAssets.write_plotly_figure(
        build_rmsd_figure(rmsd_average_data, "RMSD to Average Structure", "#33e6ff", x_label),
        str(rmsd_average_plot_path), assets_dir)
    drReportAssets.write_plotly_figure(
        build_rmsf_figure(rmsf_resids, rmsf_values),
        str(rmsf_plot_path), assets_dir)

    embedded_csv_files = []
    for csv_label, csv_path in (
        ("RMSD", rmsd_csv),
        ("RMSF", rmsf_csv),
    ):
        if csv_path.is_file():
            embedded_csv_files.append(
                {
                    "label": csv_label,
                    "fileName": csv_path.name,
                    "href": Path(p.relpath(csv_path, report_path.parent)).as_posix(),
                }
            )

    context = {
        "cssHref": css_href,
        "rmsd_data": {
            "systemName": sim_dir.parent.name,
            "stepName": sim_dir.name,
            "nFrames": int(rmsd_initial_data.shape[0]),
            "reportPath": report_path.name,
            "description": "Interactive RMSD and RMSF analysis for a single trajectory.",
            "inputRoot": str(sim_dir),
            "analysisStep": "RMSD / RMSF",
            "reportTitle": f"RMSD Report - {sim_dir.name}",
            "topologyPdb": str(topology_path),
            "trajectoryDcd": str(trajectory_path),
            "outputDir": str(report_path.parent),
            "rmsdSelection": rmsd_selection,
            "rmsfSelection": rmsf_selection,
            "stride": stride,
            "frameCount": int(rmsd_initial_data.shape[0]),
            "rmsdInitialMean": f"{float(np.nanmean(rmsd_initial_data[:, 2])):.3f}" if rmsd_initial_data.size else "nan",
            "rmsdAverageMean": f"{float(np.nanmean(rmsd_average_data[:, 2])):.3f}" if rmsd_average_data.size else "nan",
            "rmsfMax": f"{float(np.nanmax(rmsf_values)):.3f}" if rmsf_values.size else "nan",
            "rmsdReport": rmsd_path.name,
            "rmsfReport": rmsf_path.name,
            "rmsdInitialPlot": Path(p.relpath(rmsd_initial_plot_path, report_path.parent)).as_posix(),
            "rmsdAveragePlot": Path(p.relpath(rmsd_average_plot_path, report_path.parent)).as_posix(),
            "rmsfPlot": Path(p.relpath(rmsf_plot_path, report_path.parent)).as_posix(),
            "embeddedCsvFiles": embedded_csv_files,
            "trajectoryRows": [
                {
                    "run": sim_dir.name,
                    "frames": int(rmsd_initial_data.shape[0]),
                    "rmsdInitialMean": f"{float(np.nanmean(rmsd_initial_data[:, 2])):.3f}" if rmsd_initial_data.size else "nan",
                    "rmsdAverageMean": f"{float(np.nanmean(rmsd_average_data[:, 2])):.3f}" if rmsd_average_data.size else "nan",
                    "rmsfPoints": int(rmsf_values.size),
                    "rmsdFile": rmsd_path.name,
                    "rmsfFile": rmsf_path.name,
                }
            ],
        }
    }

    report_path.write_text(template.render(**context), encoding="utf-8")


def main(simDir: FilePath) -> None:
    output_dir = simDir
    stride = DEFAULT_STRIDE
    rmsd_selection = DEFAULT_RMSD_SELECTION
    rmsf_selection = DEFAULT_RMSF_SELECTION
    
    drMethodsWriter.add_analysis_step_to_log("RMSD")
    drMethodsWriter.add_parameter_to_analysis_log("RMSD", "stepName", "all")
    drMethodsWriter.add_parameter_to_analysis_log("RMSD", "selectionRMSD", rmsd_selection)
    drMethodsWriter.add_parameter_to_analysis_log("RMSD", "selectionRMSF", rmsf_selection)
    drMethodsWriter.add_parameter_to_analysis_log("RMSD", "stride", stride)

    sim_dir = Path(simDir).expanduser().resolve()
    if not sim_dir.is_dir():
        raise NotADirectoryError(f"Simulation directory does not exist: {sim_dir}")

    trajectory_path = sim_dir / "trajectory.dcd"
    topology_path = sim_dir / "trajectory.pdb"
    if not trajectory_path.is_file():
        raise FileNotFoundError(f"Trajectory file does not exist: {trajectory_path}")
    if not topology_path.is_file():
        raise FileNotFoundError(f"Topology file does not exist: {topology_path}")

    output_path = Path(output_dir).expanduser().resolve() if output_dir else sim_dir
    output_path.mkdir(parents=True, exist_ok=True)

    ## data files live with the other reporters (drCheckup.tidy_up's folder)
    data_path = output_path / drReportAssets.REPORTERS_DIRNAME
    data_path.mkdir(parents=True, exist_ok=True)
    rmsd_path = data_path / "rmsd.dat"
    rmsf_path = data_path / "rmsf.dat"
    report_path = output_path / "rmsd_report.html"

    universe = mda.Universe(str(topology_path), str(trajectory_path))
    ## keep chains / ligands in the same periodic image (solution-phase boxes)
    drImaging.add_mda_imaging(universe)

    reference_initial = mda.Universe(str(topology_path), str(trajectory_path))
    drImaging.add_mda_imaging(reference_initial)
    rmsd_initial_data = calculate_rmsd(universe, reference_initial, rmsd_selection, ref_frame=0)

    average_structure = align.AverageStructure(universe, universe, select=rmsd_selection, ref_frame=0).run()
    reference_average = average_structure.results.universe
    rmsd_average_data = calculate_rmsd(universe, reference_average, rmsd_selection, ref_frame=0)

    rmsf_resids, rmsf_values = calculate_rmsf(topology_path, universe, rmsf_selection, stride)

    ## replace MDAnalysis's DCD-header times (meaningless for drMD trajectories) with the real ones
    times = frame_times_ps(sim_dir, rmsd_initial_data.shape[0])
    if times is not None:
        x_label = "Time (ps)"
    else:
        times, x_label = rmsd_initial_data[:, 0], "Frame"
    rmsd_initial_data[:, 1] = times
    rmsd_average_data[:, 1] = times

    write_output_files(
        rmsd_path,
        rmsf_path,
        rmsd_initial_data,
        rmsd_average_data,
        rmsf_resids,
        rmsf_values,
        x_label,
    )
    render_rmsd_report(
        report_path=report_path,
        sim_dir=sim_dir,
        topology_path=topology_path,
        trajectory_path=trajectory_path,
        rmsd_selection=rmsd_selection,
        rmsf_selection=rmsf_selection,
        stride=stride,
        rmsd_initial_data=rmsd_initial_data,
        rmsd_average_data=rmsd_average_data,
        rmsf_resids=rmsf_resids,
        rmsf_values=rmsf_values,
        rmsd_path=rmsd_path,
        rmsf_path=rmsf_path,
        x_label=x_label,
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Generate RMSD and RMSF report for a simulation directory.")
    parser.add_argument("simDir", help="Path to the simulation directory")
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    main(simDir=args.simDir)
