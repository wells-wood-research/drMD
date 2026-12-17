## BASIC PYTHON LIBRARIES
import os
import sys
import argparse
from os import path as p

## PLOTTING LIBRARIES
import numpy as np
import plotly.graph_objects as go
from jinja2 import Environment, FileSystemLoader
import yaml

## allow this module to be run as a standalone script from anywhere
sys.path.insert(0, p.dirname(p.dirname(p.abspath(__file__))))

## drMD LIBRARIES
from ExaminationRoom import drLogger, drReportAssets

## CLEAN CODE
from typing import Dict, List, Optional
from UtilitiesCloset.drCustomClasses import FilePath, DirectoryPath

REPORT_PLOT_HEIGHT = 780
REPORT_PLOT_WIDTH = "100%"

BIAS_UNITS: Dict[str, str] = {
    "RMSD": "Å",
    "DISTANCE": "Å",
    "RG": "Å",
    "ANGLE": "°",
    "TORSION": "°",
    "COORDINATION": "",
    "CCS": "Å²",
}


######################################################################################################


######################################################################################################
def create_free_energy_report(stepDir: DirectoryPath, sim: Dict) -> Optional[FilePath]:
    """
    Plots freeEnergy.csv (written by drMeta) against the bias variable(s) and writes
    free_energy_report.html into the step directory, alongside the vitals and RMSD reports.

    Args:
        stepDir (DirectoryPath): The metadynamics step directory
        sim (dict): The simulationInfo entry for this step (must contain metaDynamicsInfo)
    Returns:
        FilePath | None: The path to the report, or None if no freeEnergy.csv was found
    """
    freeEnergyCsv: Optional[FilePath] = find_free_energy_csv(stepDir)
    if freeEnergyCsv is None:
        drLogger.log_info(f"No freeEnergy.csv found in {stepDir}, skipping free energy report", True)
        return None

    biases: List[Dict] = sim["metaDynamicsInfo"]["biases"]
    ## getFreeEnergy() returns a grid with axes in reverse order to the bias variables
    freeEnergy: np.ndarray = np.atleast_1d(np.loadtxt(freeEnergyCsv, delimiter=",", comments="#"))
    ## report free energy relative to the global minimum
    freeEnergy = freeEnergy - np.nanmin(freeEnergy)

    biasAxes: List[Dict] = []
    for bias, nPoints in zip(biases, freeEnergy.shape[::-1]):
        biasAxes.append(build_bias_axis(bias, nPoints))

    if freeEnergy.ndim == 1:
        fig = build_1d_figure(freeEnergy, biasAxes[0])
    elif freeEnergy.ndim == 2:
        fig = build_2d_figure(freeEnergy, biasAxes[0], biasAxes[1])
    else:
        drLogger.log_info(f"Cannot plot {freeEnergy.ndim}D free energy surface in {stepDir}", True)
        return None

    plotDir: DirectoryPath = p.join(stepDir, "00_plotly_plots")
    plotPath: FilePath = p.join(plotDir, "free_energy_plot.html")
    drReportAssets.write_plotly_figure(fig, plotPath, drReportAssets.assets_dir_for_step(stepDir))
    cssHref: str = drReportAssets.copy_report_css(stepDir)

    minIndex = np.unravel_index(np.nanargmin(freeEnergy), freeEnergy.shape)[::-1]
    ## drSim converts the temperature to an OpenMM Quantity (kelvin) before the report is written
    temperature = sim.get("temperature", "N/A")
    temperature = getattr(temperature, "_value", temperature)
    temperatureText: str = f"{temperature:g} K" if isinstance(temperature, (int, float)) else str(temperature)
    summaryRows: List[Dict[str, str]] = [
        {"label": "Height", "value": str(sim["metaDynamicsInfo"].get("height", "N/A"))},
        {"label": "Bias Factor", "value": str(sim["metaDynamicsInfo"].get("biasFactor", "N/A"))},
        {"label": "Frequency", "value": str(sim["metaDynamicsInfo"].get("frequency", "N/A"))},
        {"label": "Temperature", "value": temperatureText},
        {"label": "Max ΔG", "value": f"{np.nanmax(freeEnergy):.2f} kJ/mol"},
    ]
    for axis, idx in zip(biasAxes, minIndex):
        summaryRows.append({"label": f"Minimum ({axis['name']})", "value": f"{axis['values'][idx]:.2f} {axis['unit']}".strip()})

    instrumentsDir: DirectoryPath = p.dirname(__file__)
    env: Environment = Environment(loader=FileSystemLoader(instrumentsDir), autoescape=True)
    template = env.get_template("free_energy_template.html")
    context = {
        "cssHref": cssHref,
        "fe_data": {
            "systemName": p.basename(p.dirname(stepDir)),
            "stepName": p.basename(stepDir),
            "biasNames": ", ".join(axis["name"] for axis in biasAxes),
            "csvLink": p.relpath(freeEnergyCsv, stepDir).replace(os.sep, "/"),
            "plotPath": p.relpath(plotPath, stepDir).replace(os.sep, "/"),
            "biasAxes": biasAxes,
            "summaryRows": summaryRows,
        }
    }

    outHtml: FilePath = p.join(stepDir, "free_energy_report.html")
    with open(outHtml, "w", encoding="utf-8") as reportFile:
        reportFile.write(template.render(context))

    drLogger.log_info(f"Created free energy report HTML: {outHtml}", True)
    return outHtml


######################################################################################################
def find_free_energy_csv(stepDir: DirectoryPath) -> Optional[FilePath]:
    """drCheckup.tidy_up moves CSVs into 00_reporters_and_plots, so look there as well."""
    for candidate in [p.join(stepDir, "freeEnergy.csv"),
                      p.join(stepDir, "00_reporters_and_plots", "freeEnergy.csv")]:
        if p.isfile(candidate):
            return candidate
    return None


def build_bias_axis(bias: Dict, nPoints: int) -> Dict:
    """Build the x-axis for one bias variable from its minValue / maxValue in the config."""
    biasVar: str = str(bias["biasVar"])
    unit: str = BIAS_UNITS.get(biasVar.upper(), "")
    ## a CCS bias is only in Angstrom^2 with the (default) SMS proxy: RG / CN proxies bias Rg or a coordination number
    if biasVar.upper() == "CCS":
        proxy: str = str(bias.get("proxy", "SMS")).upper()
        if proxy != "SMS":
            biasVar, unit = f"CCS ({proxy} proxy)", {"RG": "Å"}.get(proxy, "")
    if "ccsAxisRange" in bias:
        ## SMS CCS bias with a refitted slope: drMeta maps the grid onto the final predicted CCS
        values = np.linspace(float(bias["ccsAxisRange"][0]), float(bias["ccsAxisRange"][1]), nPoints)
        label = f"Predicted CCS ({unit})"
        rangeText = f"{bias['ccsAxisRange'][0]} – {bias['ccsAxisRange'][1]} {unit} (final slope {bias.get('finalSlope', 'N/A')} Å³)"
    elif "minValue" in bias and "maxValue" in bias:
        values = np.linspace(float(bias["minValue"]), float(bias["maxValue"]), nPoints)
        label = f"{biasVar} ({unit})" if unit else biasVar
        rangeText = f"{bias['minValue']} – {bias['maxValue']} {unit}".strip()
    else:
        ## fall back to grid index if the range is not in the config
        values = np.arange(nPoints, dtype=float)
        label, unit = f"{biasVar} (grid index)", ""
        rangeText = "not set in config"
    return {"name": biasVar, "unit": unit, "label": label, "values": values,
            "rangeText": rangeText, "biasWidth": str(bias.get("biasWidth", "N/A")), "nPoints": nPoints}


def build_1d_figure(freeEnergy: np.ndarray, axis: Dict) -> go.Figure:
    fig = go.Figure()
    fig.add_trace(
        go.Scatter(
            x=axis["values"],
            y=freeEnergy,
            mode="lines",
            line=dict(color="#39ff7a", width=2.5),
            fill="tozeroy",
            fillcolor="rgba(57, 255, 122, 0.08)",
            hovertemplate=f"{axis['name']}: %{{x:.2f}}<br>ΔG: %{{y:.2f}} kJ/mol<extra></extra>",
            showlegend=False,
        )
    )
    fig.update_layout(
        template="plotly_dark",
        title=f"Free Energy Profile: {axis['name']}",
        xaxis_title=axis["label"],
        yaxis_title="ΔG (kJ/mol)",
        height=REPORT_PLOT_HEIGHT,
        margin=dict(l=60, r=30, t=60, b=60),
        hovermode="x unified",
        showlegend=False,
    )
    return fig


def build_2d_figure(freeEnergy: np.ndarray, xAxis: Dict, yAxis: Dict) -> go.Figure:
    fig = go.Figure(
        go.Heatmap(
            x=xAxis["values"],
            y=yAxis["values"],
            z=freeEnergy,
            colorscale="Viridis",
            colorbar=dict(title="ΔG (kJ/mol)"),
            hovertemplate=f"{xAxis['name']}: %{{x:.2f}}<br>{yAxis['name']}: %{{y:.2f}}<br>ΔG: %{{z:.2f}} kJ/mol<extra></extra>",
        )
    )
    fig.update_layout(
        template="plotly_dark",
        title=f"Free Energy Surface: {xAxis['name']} vs {yAxis['name']}",
        xaxis_title=xAxis["label"],
        yaxis_title=yAxis["label"],
        height=REPORT_PLOT_HEIGHT,
        margin=dict(l=60, r=30, t=60, b=60),
    )
    return fig


def _find_step_config(config: Dict, stepName: str) -> Optional[Dict]:
    """Find a META step by name in either a per-operation or condensed (Operations) config."""
    simInfoLists = [config.get("simulationInfo", [])]
    simInfoLists += [op.get("simulationInfo", []) for op in config.get("Operations", [])]
    for simInfo in simInfoLists:
        for sim in simInfo:
            if sim.get("stepName") == stepName and "metaDynamicsInfo" in sim:
                return sim
    return None


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Create free energy HTML reports for existing drMD metadynamics step directories."
    )
    parser.add_argument("step_dirs", nargs="+", help="Metadynamics step directories, e.g. .../8A3K_1AF/06_MetaDynamics")
    parser.add_argument("--config", required=True, help="drMD config file containing the metaDynamicsInfo biases")
    args = parser.parse_args()

    with open(args.config, "r") as f:
        config: Dict = yaml.safe_load(f)

    for stepDir in args.step_dirs:
        stepDir = p.abspath(stepDir.rstrip(os.sep))
        sim = _find_step_config(config, p.basename(stepDir))
        if sim is None:
            print(f"No META step named '{p.basename(stepDir)}' in {args.config}, skipping {stepDir}")
            continue
        outHtml = create_free_energy_report(stepDir, sim)
        if outHtml:
            print(f"Created {outHtml}")


if __name__ == "__main__":
    main()
