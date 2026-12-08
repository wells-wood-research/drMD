"""free_energy.py - helper functions for the drmd-metadynamics agent skill (drMD main @ 1bcde0c).

Load a drMD freeEnergy.csv with physical CV axes, and plot it.

Command line (from the drMD repo root):
    uv run python .claude/skills/drmd-metadynamics/scripts/free_energy.py <function> key=value ...
    uv run python .claude/skills/drmd-metadynamics/scripts/free_energy.py --help      # list functions and signatures
Python:
    import sys; sys.path.insert(0, ".claude/skills/drmd-metadynamics/scripts"); from free_energy import *
"""
"""drmd-metadynamics helpers: put physical CV axes on drMD's freeEnergy.csv.

drMeta.run_metadynamics writes np.savetxt(meta.getFreeEnergy()) with no axis values.
OpenMM (openmm.app.metadynamics, checked on 8.6.1) stores the bias with shape
tuple(v.gridWidth for v in reversed(variables)), so for 2 CVs rows = bias 2 and
columns = bias 1. Grid node i sits at np.linspace(minValue, maxValue, gridWidth)[i]
(Metadynamics._addGaussian; Continuous1D/2DFunction tables include both endpoints).
"""
import os
import math
import numpy as np
import yaml

CV_UNITS = {"distance": "Angstrom", "rmsd": "Angstrom", "torsion": "degrees", "angle": "degrees"}


def find_meta_step(config, stepName):
    """Return the simulationInfo entry named stepName (config = dict or YAML path)."""
    if isinstance(config, (str, os.PathLike)):
        with open(config, "r", encoding="utf-8") as fh:
            config = yaml.safe_load(fh)
    for sim in config.get("simulationInfo", []) or []:
        if sim.get("stepName") == stepName:
            if str(sim.get("simulationType", "")).upper() != "META":
                raise ValueError(f"step {stepName} is simulationType {sim.get('simulationType')}, not META")
            return sim
    names = [s.get("stepName") for s in config.get("simulationInfo", []) or []]
    raise KeyError(f"stepName {stepName!r} not in simulationInfo {names}")


def describe_bias_selection(bias):
    """Short atom label for a custom selection, e.g. 'A:ASP3:O-A:GLY7:N'."""
    sel = bias.get("selection", {}) or {}
    if sel.get("keyword") != "custom":
        return str(sel.get("keyword"))
    parts = []
    for entry in sel.get("customSelection", []) or []:
        parts.append(f"{entry.get('CHAIN_ID')}:{entry.get('RES_NAME')}{entry.get('RES_ID')}:{entry.get('ATOM_NAME')}")
    return "-".join(parts)


def expected_grid_width(bias):
    """OpenMM BiasVariable default: ceil(5*(maxValue-minValue)/biasWidth) (drMeta never sets gridWidth)."""
    return int(math.ceil(5 * (float(bias["maxValue"]) - float(bias["minValue"])) / float(bias["biasWidth"])))


def load_free_energy_grid(freeEnergyCsv, config, stepName, shiftToZero=False):
    """Load drMD freeEnergy.csv and attach CV axes in the config's physical units.

    freeEnergyCsv: path to freeEnergy.csv (normally <out>/<pdb>/<step>/00_reporters_and_plots/),
        or the step directory itself.
    config: drMD config dict or YAML path; stepName: the META step's stepName.
    Returns dict: freeEnergy (kJ/mol; 1D (n1,) or 2D (n2, n1) = rows CV2, cols CV1),
        axes [cv1Values, cv2Values], labels, units, gridWidths, table (pandas DataFrame:
        index = CV2 values, columns = CV1 values; a Series for 1 CV).
    """
    import pandas as pd
    if os.path.isdir(freeEnergyCsv):
        for cand in (os.path.join(freeEnergyCsv, "00_reporters_and_plots", "freeEnergy.csv"),
                     os.path.join(freeEnergyCsv, "freeEnergy.csv")):
            if os.path.isfile(cand):
                freeEnergyCsv = cand
                break
    if not os.path.isfile(freeEnergyCsv):
        raise FileNotFoundError(f"no freeEnergy.csv at {freeEnergyCsv}")
    sim = find_meta_step(config, stepName)
    biases = sim["metaDynamicsInfo"]["biases"]
    grid = np.loadtxt(freeEnergyCsv, delimiter=",", comments="#", ndmin=2)
    nCv = len(biases)
    if nCv == 1:
        grid = grid.ravel()
        shape = (grid.size,)
    elif nCv == 2:
        shape = grid.shape
    else:
        raise ValueError(f"{nCv} biases: drMeta cannot write a {nCv}-D grid with np.savetxt")
    # OpenMM order: axis k of the array belongs to bias (nCv-1-k)
    gridWidths = [shape[nCv - 1 - i] for i in range(nCv)]
    axes, labels, units, warnings = [], [], [], []
    for i, bias in enumerate(biases):
        kind = str(bias["biasVar"]).lower()
        expected = expected_grid_width(bias)
        if expected != gridWidths[i]:
            warnings.append(f"bias {i + 1}: csv has {gridWidths[i]} points, config predicts {expected}"
                            " (config edited after the run, or wrong stepName?)")
        axes.append(np.linspace(float(bias["minValue"]), float(bias["maxValue"]), gridWidths[i]))
        units.append(CV_UNITS.get(kind, "?"))
        labels.append(f"CV{i + 1} {kind} {describe_bias_selection(bias)} ({units[-1]})")
    if shiftToZero:
        grid = grid - np.nanmin(grid)
    if nCv == 1:
        table = pd.Series(grid, index=pd.Index(axes[0], name=labels[0]), name="freeEnergy_kJ_per_mol")
    else:
        table = pd.DataFrame(grid, index=pd.Index(axes[1], name=labels[1]),
                             columns=pd.Index(axes[0], name=labels[0]))
    for w in warnings:
        print("WARNING:", w)
    return {"freeEnergy": grid, "axes": axes, "labels": labels, "units": units,
            "gridWidths": gridWidths, "table": table, "csv": freeEnergyCsv, "warnings": warnings}


def plot_free_energy_grid(feData, outPng="freeEnergy_labelled.png", shiftToZero=True, cmap="viridis"):
    """Labelled plot of load_free_energy_grid output: heatmap (2 CVs) or line (1 CV)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    grid = np.asarray(feData["freeEnergy"], dtype=float)
    if shiftToZero:
        grid = grid - np.nanmin(grid)
    zLabel = "free energy (kJ/mol)" + (", min = 0" if shiftToZero else "")
    fig, ax = plt.subplots(figsize=(6.5, 5))
    if grid.ndim == 1:
        ax.plot(feData["axes"][0], grid)
        ax.set_xlabel(feData["labels"][0])
        ax.set_ylabel(zLabel)
    else:
        mesh = ax.pcolormesh(feData["axes"][0], feData["axes"][1], grid, shading="nearest", cmap=cmap)
        fig.colorbar(mesh, ax=ax, label=zLabel)
        ax.set_xlabel(feData["labels"][0])
        ax.set_ylabel(feData["labels"][1])
    stepDir = os.path.dirname(os.path.dirname(os.path.abspath(feData["csv"])))  # <run>/<step>/00_reporters_and_plots/freeEnergy.csv
    ax.set_title(f"{os.path.basename(os.path.dirname(stepDir))} / {os.path.basename(stepDir)}")
    fig.tight_layout()
    fig.savefig(outPng, dpi=150)
    plt.close(fig)
    return outPng


# ---------------------------------------------------------------------------
# Command-line wrapper: python <this file> <function> key=value ...
# Add --json to also print the return value when the function prints its own report.
# Values are parsed as YAML (numbers, booleans, lists like [AIB,CRO], dicts like {keyword: protein}).
# Arguments that point at the drMD checkout (repoDir, drmdSrc) default to this repository.
# ---------------------------------------------------------------------------
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))


def cli(argv=None):
    import inspect
    import json
    import sys
    import yaml
    argv = sys.argv[1:] if argv is None else argv
    funcs = {n: f for n, f in globals().items()
             if inspect.isfunction(f) and f.__module__ == __name__ and n != "cli"}
    if not argv or argv[0] in ("-h", "--help") or argv[0] not in funcs:
        print(__doc__)
        print("Functions:")
        for n in sorted(funcs):
            print(f"  {n}{inspect.signature(funcs[n])}")
        return 0 if (not argv or argv[0] in ("-h", "--help")) else 2
    func = funcs[argv[0]]
    kwargs = {}
    for arg in argv[1:]:
        key, sep, val = arg.partition("=")
        kwargs[key] = yaml.safe_load(val) if sep else True
    params = inspect.signature(func).parameters
    for repoArg in ("repoDir", "drmdSrc"):
        if repoArg in params and repoArg not in kwargs and params[repoArg].default in (inspect.Parameter.empty, "", None):
            kwargs[repoArg] = REPO_ROOT
    if func.__name__ == "load_drmd_sources" and "path" not in kwargs:
        kwargs["path"] = REPO_ROOT
    wantJson = kwargs.pop("--json", False)
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        result = func(**kwargs)
    printed = buf.getvalue()
    sys.stdout.write(printed)
    if result is not None and (wantJson or not printed.strip()):
        text = json.dumps(result, indent=1, default=str)
        print(text if len(text) < 20000 else text[:20000] + "\n... (truncated; import the function for the full result)")
    return 0


if __name__ == "__main__":
    raise SystemExit(cli())
