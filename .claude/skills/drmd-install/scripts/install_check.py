"""install_check.py - helper functions for the drmd-install agent skill (drMD main @ 1bcde0c).

Install preflight, dependency-report parsing, and a tiny smoke-test run.

Command line (from the drMD repo root):
    uv run python .claude/skills/drmd-install/scripts/install_check.py <function> key=value ...
    uv run python .claude/skills/drmd-install/scripts/install_check.py --help      # list functions and signatures
Python:
    import sys; sys.path.insert(0, ".claude/skills/drmd-install/scripts"); from install_check import *
"""
"""Helpers for the drmd-install skill: preflight a drMD checkout, parse drDependencies output,
write a tiny CPU smoke test, and judge the smoke test from the files drMD writes (main @ 1bcde0c)."""
import os
import re
import json
import shutil
import yaml

TOOLS_ENV_NAME = "drMD-tools"
SMOKE_PDB_REL = "ExampleInputs/Worked_Example_6_Metadynamics_of_Chignolin/Chignolin.pdb"
FIX_HINTS = {
    "Python package": "uv sync  (add the same --extra flags you used before: uv sync is exact and drops extras you omit)",
    "program 'tleap'": "micromamba env create -f drMD_tools.yaml  (or export DRMD_TOOLS_PREFIX=/path/to/ambertools/env)",
    "program 'pdb2pqr'": "uv sync  (pdb2pqr is a core PyPI dependency; run drMD with `uv run` so the .venv bin dir is used)",
    "program 'obabel'": "micromamba env create -f drMD_tools.yaml  (openbabel lives in drMD-tools)",
    "program 'antechamber'": "micromamba env create -f drMD_tools.yaml  (ambertools=23)",
    "program 'parmchk2'": "micromamba env create -f drMD_tools.yaml  (ambertools=23)",
    "program 'packmol-memgen'": "micromamba env create -f drMD_tools.yaml  (packmol-memgen ships with ambertools)",
    "MemPrO": "uv sync --extra membrane",
    "no orientation method": "uv sync --extra membrane  (MemPrO), and/or create drMD-tools (MEMEMBED)",
    "no CUDA platform": "uv sync --extra cuda12  (or cuda13 to match the driver); run the check on a GPU node",
    "could not query OpenMM": "uv sync  (openmm missing or broken in .venv)",
}


def install_preflight(repoDir, workDir=None, verbose=True):
    """Static checks before/after installing drMD: repo layout, .venv Python, tools env discovery
    (same order as drDependencies.find_tools_prefix), spaces in paths, OS. Returns a dict."""
    repoDir = os.path.abspath(repoDir)
    errors, warnings, info = [], [], []
    for rel in ("src/drMD.py", "src/UtilitiesCloset/drDependencies.py", "pyproject.toml", "uv.lock", "drMD_tools.yaml"):
        if not os.path.isfile(os.path.join(repoDir, rel)):
            errors.append(f"missing {rel}: not a drMD checkout (or an old one without the uv layout)")
    pyFile = os.path.join(repoDir, ".python-version")
    if os.path.isfile(pyFile):
        info.append(f".python-version = {open(pyFile).read().strip()}")
    cfg = os.path.join(repoDir, ".venv", "pyvenv.cfg")
    if os.path.isfile(cfg):
        txt = open(cfg).read()
        m = re.search(r"version(?:_info)?\s*=\s*(\d+)\.(\d+)", txt)
        if m:
            ver = (int(m.group(1)), int(m.group(2)))
            info.append(f".venv Python {ver[0]}.{ver[1]}")
            if not (3, 11) <= ver < (3, 13):
                errors.append(f".venv uses Python {ver[0]}.{ver[1]}; the lock only covers 3.11-3.12 (delete .venv, uv sync --python 3.11)")
    else:
        warnings.append(".venv not found: run `uv sync` in the repo root")
    if os.name == "nt":
        errors.append("native Windows: AmberTools/tleap are not available and drSplash.print_drMD_logo runs `clear`; use WSL2 or Linux/macOS")
    for path in [repoDir] + ([os.path.abspath(workDir)] if workDir else []):
        if " " in path:
            errors.append(f"space in path '{path}': drPrep.run_with_log splits commands on whitespace, so tleap/obabel/antechamber get broken arguments")
    tools = None
    source = None
    for var in ("DRMD_TOOLS_PREFIX", "AMBERHOME"):
        val = os.environ.get(var)
        if val and os.path.isdir(val):
            tools, source = val, f"${var}"
            break
        if val:
            warnings.append(f"${var}={val} is not a directory; drDependencies ignores it")
    if tools is None:
        tl = shutil.which("tleap")
        if tl:
            tools, source = os.path.dirname(os.path.dirname(os.path.realpath(tl))), "tleap on PATH"
    if tools is None:
        envs = os.path.join(os.path.expanduser("~"), ".conda", "environments.txt")
        if os.path.isfile(envs):
            for line in open(envs):
                c = line.strip()
                if os.path.basename(c.rstrip("/\\")) == TOOLS_ENV_NAME and os.path.isfile(os.path.join(c, "bin", "tleap")):
                    tools, source = c, "~/.conda/environments.txt"
                    break
    if tools is None:
        warnings.append("tools env not found by the env-var/PATH/environments.txt routes (drDependencies also scans standard <root>/envs dirs): create it with `micromamba env create -f drMD_tools.yaml`")
    else:
        info.append(f"tools env: {tools}  (via {source})")
        if source == "$AMBERHOME" and os.environ.get("DRMD_TOOLS_PREFIX") is None:
            warnings.append("AMBERHOME wins over the drMD-tools env; make sure it is AmberTools >= 23 (or set DRMD_TOOLS_PREFIX)")
    res = {"repoDir": repoDir, "errors": errors, "warnings": warnings, "info": info, "toolsPrefix": tools}
    if verbose:
        for k in ("errors", "warnings", "info"):
            for line in res[k]:
                print(f"{ {'errors': 'ERROR', 'warnings': 'WARNING', 'info': 'INFO'}[k]:8s} {line}")
    return res


def parse_dependency_report(text):
    """Parse the output of `uv run python src/UtilitiesCloset/drDependencies.py` (drDependencies.report)
    and/or the 'Feature ... is missing dependencies' blocks drMD.main prints before exit(1).
    Returns {pythonEnv, toolsEnv, features: {name: {ok, problems}}, fixes: [..]}."""
    out = {"pythonEnv": None, "toolsEnv": None, "features": {}, "fixes": []}
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("Python environment"):
            out["pythonEnv"] = s.split(":", 1)[1].strip()
        elif s.startswith("Tools environment"):
            v = s.split(":", 1)[1].strip()
            out["toolsEnv"] = None if v.startswith("NOT FOUND") else v
        m = re.match(r"^\s{2}(core|ligands|membrane|cuda|\w+)\s{2,}.*?\s(OK|missing: .*)$", line)
        if m and not s.startswith(("Python environment", "Tools environment")):
            ok = m.group(2) == "OK"
            probs = [] if ok else [x.strip() for x in m.group(2)[len("missing: "):].split(";")]
            out["features"][m.group(1)] = {"ok": ok, "problems": probs}
    for block in re.finditer(r"Feature '(\w+)' \((.*?)\) is missing dependencies:\n((?:\s+- .*\n?)+)", text):
        probs = [p.strip()[2:] for p in block.group(3).strip().splitlines()]
        out["features"][block.group(1)] = {"ok": False, "problems": probs}
    if text.strip() and out["toolsEnv"] is None and "Tools environment" in text:
        out["fixes"].append("tools env NOT FOUND: " + FIX_HINTS["program 'tleap'"])
    for name, feat in out["features"].items():
        for prob in feat["problems"]:
            hint = next((v for k, v in FIX_HINTS.items() if k in prob), "see drmd-install 'Common failures'")
            fix = f"[{name}] {prob} -> {hint}"
            if fix not in out["fixes"]:
                out["fixes"].append(fix)
    out["commands"] = list(dict.fromkeys(f.split("-> ", 1)[-1].split("  (")[0].replace("tools env NOT FOUND: ", "") for f in out["fixes"]))
    return out


def write_smoke_test(repoDir, workDir, platform="CPU", stripHydrogens=True, includeMD=True):
    """Write a minimal drMD run: Chignolin (WE6, 10 residues) -> EM (+ 10 ps NVT) on one CPU core.
    stripHydrogens=True removes H so pdb2pqr/propka are exercised too. Returns paths + the command."""
    repoDir, workDir = os.path.abspath(repoDir), os.path.abspath(workDir)
    src = os.path.join(repoDir, SMOKE_PDB_REL)
    if not os.path.isfile(src):
        raise FileNotFoundError(src)
    inDir, outDir = os.path.join(workDir, "inputs"), os.path.join(workDir, "outputs")
    os.makedirs(inDir, exist_ok=True)
    lines = [l for l in open(src).read().splitlines() if l.startswith(("ATOM", "HETATM", "TER", "END"))]
    if stripHydrogens:
        lines = [l for l in lines if not (l.startswith(("ATOM", "HETATM")) and (l[76:78].strip() == "H" or l[12:16].strip().startswith("H")))]
    pdbOut = os.path.join(inDir, "smoke.pdb")
    with open(pdbOut, "w") as f:
        f.write("\n".join(lines) + "\n")
    others = [x for x in os.listdir(inDir) if x.endswith(".pdb") and x != "smoke.pdb"]
    steps = [{"stepName": "01_energy_minimisation", "simulationType": "EM", "temperature": 300, "maxIterations": 1000}]
    if includeMD:
        steps.append({"stepName": "02_NVT_smoke", "simulationType": "NVT", "temperature": 300,
                      "duration": "10 ps", "timestep": "2 fs", "logInterval": "1 ps"})
    config = {"pathInfo": {"inputDir": inDir, "outputDir": outDir},
              "hardwareInfo": {"platform": platform, "parallelCPU": 1, "subprocessCpus": 1},
              "miscInfo": {"pH": 7.4, "firstAidMaxRetries": 0, "boxGeometry": "cubic", "boxSize": 10,
                           "writeMyMethodsSection": False, "skipPdbTriage": False},
              "simulationInfo": steps}
    cfgFile = os.path.join(workDir, "smoke_config.yaml")
    with open(cfgFile, "w") as f:
        yaml.safe_dump(config, f, sort_keys=False)
    cmd = f'cd "{repoDir}" && uv run python src/drMD.py --config "{cfgFile}"'
    nAtoms = sum(l.startswith(("ATOM", "HETATM")) for l in lines)
    res = {"config": cfgFile, "pdb": pdbOut, "nAtoms": nAtoms, "outputDir": outDir,
           "stepNames": [s["stepName"] for s in steps], "command": cmd,
           "warnings": ([f"other PDBs in inputDir will also run: {others}"] if others else []) +
                       ([f"space in '{workDir}' breaks drPrep.run_with_log"] if " " in workDir else [])}
    print(json.dumps(res, indent=1))
    return res


def check_smoke_outputs(outputDir, pdbName="smoke", stepNames=None):
    """Judge a drMD run from its files (drMD exits 0 even when a run fails).
    Prep: 00_prep/{PROT|WHOLE}/<pdb>.prmtop, .inpcrd, *_solvated.pdb (drPrep.choose_to_skip_prep).
    Steps: <step>/<step>.xml (drSim saveState) and <step>/<pdb>.pdb."""
    runDir = os.path.join(outputDir, pdbName)
    logDir = os.path.join(outputDir, "00_drMD_logs")
    rep = {"prep": {}, "steps": {}, "logErrors": [], "ok": False}
    prepDir = None
    for sub in ("WHOLE", "PROT"):
        d = os.path.join(runDir, "00_prep", sub)
        if os.path.isfile(os.path.join(d, f"{pdbName}.prmtop")):
            prepDir = d
            break
    rep["prep"]["dir"] = prepDir
    if prepDir:
        files = os.listdir(prepDir)
        rep["prep"]["prmtop"] = True
        rep["prep"]["inpcrd"] = f"{pdbName}.inpcrd" in files
        rep["prep"]["solvatedPdb"] = any(x.endswith("_solvated.pdb") for x in files)
        leap = os.path.join(prepDir, "leap.log")
        if os.path.isfile(leap):
            txt = open(leap, errors="replace").read()
            m = re.findall(r"Errors = (\d+)", txt)
            rep["prep"]["leapErrors"] = int(m[-1]) if m else None
    if stepNames is None:
        stepNames = sorted(x for x in os.listdir(runDir) if os.path.isdir(os.path.join(runDir, x)) and x != "00_prep") if os.path.isdir(runDir) else []
    for s in stepNames:
        d = os.path.join(runDir, s)
        rep["steps"][s] = {"xml": os.path.isfile(os.path.join(d, f"{s}.xml")),
                           "endpointPdb": os.path.isfile(os.path.join(d, f"{pdbName}.pdb")),
                           "checkpoint": os.path.isfile(os.path.join(d, "checkpoint.chk"))}
    if os.path.isdir(logDir):
        for fn in sorted(os.listdir(logDir)):
            if fn.endswith(".log"):
                for line in open(os.path.join(logDir, fn), errors="replace"):
                    if re.search(r"Error|Traceback|Exception|not found", line):
                        rep["logErrors"].append(f"{fn}: {line.strip()[:160]}")
    rep["ok"] = bool(prepDir) and rep["prep"].get("inpcrd", False) and bool(rep["steps"]) and all(v["xml"] for v in rep["steps"].values())
    print(json.dumps(rep, indent=1))
    return rep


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
