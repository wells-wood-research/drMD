"""config_check.py - helper functions for the drmd-config-authoring agent skill (drMD main @ 1bcde0c).

Validate drMD configs (drMD's own checkers + extra lint) and generate config templates.

Command line (from the drMD repo root):
    uv run python .claude/skills/drmd-config-authoring/scripts/config_check.py <function> key=value ...
    uv run python .claude/skills/drmd-config-authoring/scripts/config_check.py --help      # list functions and signatures
Python:
    import sys; sys.path.insert(0, ".claude/skills/drmd-config-authoring/scripts"); from config_check import *
"""
"""drmd-config-authoring helpers: static validation and templates for drMD batch configs (main @ 1bcde0c).
No OpenMM/AmberTools needed. run_drmd_triage imports drMD's own src/Triage/drConfigTriage.py."""
import os
import yaml

TOP_KEYS = ("pathInfo", "hardwareInfo", "miscInfo", "ligandInfo", "membraneInfo", "simulationInfo", "aftercareInfo")
MISC_KEYS = ("pH", "firstAidMaxRetries", "boxGeometry", "boxSize", "writeMyMethodsSection", "skipPdbTriage",
             "trajectorySelections", "nonCanonicalResidueNames")
AFTERCARE_KEYS = ("endPointInfo", "clusterInfo", "collateVitalsReports", "removeAllSimulationDirs", "removeStepDirs")
STEP_KEYS = ("stepName", "simulationType", "temperature", "temperatureRange", "maxIterations", "duration",
             "timestep", "logInterval", "heavyProtons", "restraintInfo", "metaDynamicsInfo")
STEP_KEY_TYPOS = {"type": "simulationType", "temp": "temperature", "heavyAtoms": "heavyProtons",
                  "tempRange": "temperatureRange", "maxIter": "maxIterations", "restraintsInfo": "restraintInfo",
                  "metadynamicsInfo": "metaDynamicsInfo"}
RUNTIME_UNIT_FS = {"fs": 1.0, "ps": 1000.0, "ns": 1000000.0}   # drSim.process_sim_data timescale (no "ms")


def parse_drmd_time(value, field="duration"):
    """Mimic drConfigTriage.check_time_input (triageOk) and drSim.process_sim_data (runtimeOk)."""
    res = {"value": value, "fs": None, "triageOk": False, "runtimeOk": False, "problem": None}
    if not isinstance(value, str) or len(value.split()) != 2:
        res["problem"] = f"{field} must be a string '<number> <unit>' with one space, e.g. '100 ps' (triage fatal)"
        return res
    num, unit = value.split()
    try:
        number = float(num)
    except ValueError:
        res["problem"] = f"{field} number '{num}' is not numeric (triage fatal)"
        return res
    if unit not in ("fs", "ps", "ns", "ms"):
        res["problem"] = f"{field} unit '{unit}' not in fs/ps/ns/ms (triage fatal)"
        return res
    res["triageOk"] = True
    if unit == "ms":
        res["problem"] = f"{field}: 'ms' passes triage but drSim.process_sim_data has no 'ms' -> KeyError at run time"
        return res
    if field == "duration" and not num.lstrip("-").isdigit():
        res["problem"] = f"duration '{value}' passes triage but drSim.process_sim_data does int('{num}') -> ValueError; use an integer, e.g. '{int(round(number * 1000))} {'ps' if unit == 'ns' else 'fs'}'"
        return res
    res["runtimeOk"] = True
    res["fs"] = number * RUNTIME_UNIT_FS[unit]
    return res


FIX_SIGNATURES = [
    ("Triage/drConfigTriage.py", "allStepsOk *= metaOptionsOk", "meta_star"),
    ("Triage/drConfigTriage.py", 'simulationWithDefaults["simulationType"] = simulationWithDefaults["simulationType"].upper()', "case"),
    ("Triage/drConfigTriage.py", "use a placeholder name for reporting disorders", "ligandName"),
    ("Triage/drConfigTriage.py", "outputDir is created automatically", "outputDir"),
    ("Surgery/drSim.py", '"ms":unit.milliseconds', "ms"),
    ("Surgery/drSim.py", "float(durationData[0])", "float_duration"),
    ("UtilitiesCloset/drSelector.py", 'in ["_", "all"]', "all_wildcard"),
]


def detect_drmd_fixes(drmdSrc):
    """Which known-bug fixes are present in this drMD checkout (by reading its source).
    Returns a set of ids; empty for drMD main @ 1bcde0c and older."""
    srcDir = os.path.abspath(drmdSrc)
    if os.path.isdir(os.path.join(srcDir, "src")):
        srcDir = os.path.join(srcDir, "src")
    found = set()
    for rel, signature, fixId in FIX_SIGNATURES:
        path = os.path.join(srcDir, rel)
        if os.path.isfile(path) and signature in open(path, encoding="utf-8", errors="replace").read():
            found.add(fixId)
    if os.path.isfile(os.path.join(srcDir, "Triage/drConfigTriage.py")) and "afterCareInfoOk" not in open(
            os.path.join(srcDir, "Triage/drConfigTriage.py"), encoding="utf-8", errors="replace").read():
        found.add("aftercare")
    return found


# lint message fragment -> fix id (optionally restricted to one location)
LINT_FIX_MAP = [
    ("'ms' passes triage", "ms", None),
    ("does int(", "float_duration", None),
    ("marks it FATAL", "outputDir", "pathInfo.outputDir"),
    ("is not upper case", "case", None),
    ("typo '*+'", "meta_star", None),
    ("raises KeyError instead of reporting", "ligandName", None),
    ("typo afterCareInfoOk", "aftercare", None),
    ("only treats '_' as a wildcard", "all_wildcard", None),
]


def apply_fix_awareness(lint, fixes):
    """Downgrade lint findings for bugs that are fixed in the checkout being validated to INFO."""
    out = []
    for lvl, where, msg in lint:
        hit = [fid for frag, fid, loc in LINT_FIX_MAP if frag in msg and fid in fixes and (loc is None or loc == where)]
        out.append(("INFO", where, "(fixed in this drMD checkout) " + msg) if hit else (lvl, where, msg))
    return out


def run_drmd_triage(config, drmdSrc, cpuCount=0):
    """Run drMD's own check_* functions in validate_config order on a copy of config.
    Each section is guarded so a crash inside drMD's checker is reported instead of aborting.
    Returns (effectiveConfig, {section: {ok, disorders, crash}})."""
    import sys, types, copy, importlib
    srcDir = os.path.abspath(drmdSrc)
    if os.path.isdir(os.path.join(srcDir, "src")):
        srcDir = os.path.join(srcDir, "src")
    if srcDir not in sys.path:
        sys.path.insert(0, srcDir)
    try:
        importlib.import_module("argpass")
    except ImportError:
        sys.modules["argpass"] = types.ModuleType("argpass")
    try:
        importlib.import_module("pdbUtils")
    except ImportError:
        stub = types.ModuleType("pdbUtils")
        stub.pdbUtils = types.ModuleType("pdbUtils.pdbUtils")
        sys.modules["pdbUtils"], sys.modules["pdbUtils.pdbUtils"] = stub, stub.pdbUtils
    dct = importlib.import_module("Triage.drConfigTriage")
    defaults = dct.init_config_defaults(os.getcwd())
    cfg = {**defaults, **copy.deepcopy(config)}          # same shallow merge as validate_config
    savedMp = dct.mp
    if cpuCount:
        dct.mp = types.SimpleNamespace(cpu_count=lambda: cpuCount)
    order = [("miscInfo", lambda c: dct.check_miscInfo(c, defaults)),
             ("pathInfo", lambda c: dct.check_pathInfo(c, defaults)),
             ("hardwareInfo", lambda c: dct.check_hardwareInfo(c, defaults)),
             ("membraneInfo", dct.check_membraneInfo), ("simulationInfo", dct.check_simulationInfo),
             ("aftercareInfo", dct.check_aftercareInfo), ("ligandInfo", dct.check_ligandInfo)]
    sections = {}
    try:
        for name, fn in order:
            try:
                out = fn(cfg)
                if len(out) == 3:
                    cfg, dis, ok = out
                else:
                    dis, ok = out
                sections[name] = {"ok": bool(ok), "disorders": dis, "crash": None}
            except Exception as exc:
                sections[name] = {"ok": False, "disorders": None, "crash": f"{type(exc).__name__}: {exc}"}
    finally:
        dct.mp = savedMp
    return cfg, sections


def lint_drmd_config(config):
    """Static checks for problems drConfigTriage misses or crashes on. Returns [(level, where, message)]."""
    out = []
    add = lambda lvl, where, msg: out.append((lvl, where, msg))
    for key in config:
        if key not in TOP_KEYS:
            add("INFO", key, "top-level key ignored by drMD (fine as a YAML anchor holder)")
    pi = config.get("pathInfo")
    if isinstance(pi, dict):
        for key in ("inputDir", "outputDir"):
            if pi.get(key) is None:
                add("ERROR", f"pathInfo.{key}", "missing inside a pathInfo block: check_pathInfo fills a default but marks it FATAL")
    misc = config.get("miscInfo") or {}
    for key in misc:
        if key not in MISC_KEYS:
            add("WARN", f"miscInfo.{key}", "unknown miscInfo key, never read by drMD")
    if "boxSize" in misc and not isinstance(misc["boxSize"], int):
        add("ERROR", "miscInfo.boxSize", "must be an int (Angstrom); floats are fatal in check_miscInfo")
    if "skipPdbTriage" in misc and not isinstance(misc["skipPdbTriage"], bool):
        add("ERROR", "miscInfo.skipPdbTriage", "must be a bool; check_miscInfo reports this under 'boxGeometry'")
    hw = config.get("hardwareInfo") or {}
    if isinstance(hw.get("parallelCPU", 1), int) and isinstance(hw.get("subprocessCpus", 1), int):
        add("INFO", "hardwareInfo", f"parallelCPU*subprocessCpus = {hw.get('parallelCPU', 1) * hw.get('subprocessCpus', 1)}; "
            "must be <= mp.cpu_count() of the machine that runs drMD (fatal otherwise)")
    if config.get("ligandInfo"):
        add("INFO", "ligandInfo", "validated but not used: drConfigWriter.make_ligandInfo re-detects ligands from the PDB")
        for i, lig in enumerate(config["ligandInfo"] if isinstance(config["ligandInfo"], list) else []):
            if isinstance(lig, dict) and "ligandName" not in lig:
                add("ERROR", f"ligandInfo[{i}]", "no ligandName: check_ligandInfo raises KeyError instead of reporting")
    if config.get("membraneInfo"):
        add("INFO", "membraneInfo", "boxGeometry/boxSize ignored (rectangular box); see the drmd-membrane skill")
    after = config.get("aftercareInfo") or {}
    for key in after:
        if key not in AFTERCARE_KEYS:
            add("WARN", f"aftercareInfo.{key}", "unknown aftercareInfo key")
    if after.get("removeAllSimulationDirs"):
        add("WARN", "aftercareInfo.removeAllSimulationDirs", "unvalidated; deletes every step directory (trajectories) after the run")
    if "collateVitalsReports" in after and not isinstance(after["collateVitalsReports"], bool):
        add("WARN", "aftercareInfo.collateVitalsReports", "non-bool is NOT fatal (typo afterCareInfoOk in check_aftercareInfo)")
    lint_custom_selections(config, "", add)
    steps = config.get("simulationInfo")
    if not isinstance(steps, list):
        if not config.get("membraneInfo"):
            add("ERROR", "simulationInfo", "missing or not a list")
        return out
    names = [s.get("stepName") for s in steps if isinstance(s, dict)]
    for name in sorted({n for n in names if names.count(n) > 1 and n is not None}):
        add("ERROR", name, "duplicate stepName: drOperator.skip_resume_or_simulate finds the first step's XML and skips the second")
    if steps and isinstance(steps[0], dict) and str(steps[0].get("simulationType", "NPT")).upper() != "EM":
        add("WARN", "simulationInfo[0]", "first step is not EM; README recommends minimising first")
    for i, s in enumerate(steps):
        if isinstance(s, dict):
            lint_step(s, i, add)
    return out


def lint_step(s, i, add):
    where = str(s.get("stepName", f"step_{i + 1}"))
    for key in s:
        if key not in STEP_KEYS:
            hint = f" (did you mean '{STEP_KEY_TYPOS[key]}'?)" if key in STEP_KEY_TYPOS else ""
            add("WARN", where, f"unknown step key '{key}' is silently ignored{hint}")
    if "/" in where or "\\" in where:
        add("WARN", where, "path separator in stepName (it becomes a directory name)")
    st = s.get("simulationType", "NPT")
    if not isinstance(st, str):
        add("ERROR", where, "simulationType not a string: check_shared_simulation_options crashes (.upper())")
        return
    stU = st.upper()
    if st != stU and stU in ("EM", "NVT", "NPT", "META"):
        add("WARN", where, f"simulationType '{st}' is not upper case: check_simulationInfo skips the {stU} checks and defaults")
    if stU in ("NVT", "NPT", "META"):
        exact = st in ("NVT", "NPT")                       # only these get check_nvt_npt_options defaults
        for fld in ("duration", "timestep", "logInterval"):
            if fld not in s and (not exact or fld == "duration"):
                add("ERROR", where, f"no {fld}: not defaulted for '{st}' -> KeyError in drSim.process_sim_data")
        for fld in ("duration", "timestep", "logInterval"):
            if fld in s:
                res = parse_drmd_time(s[fld], fld)
                if res["problem"]:
                    add("ERROR", where, res["problem"])
        hmr = s.get("heavyProtons", False) is True
        ts = parse_drmd_time(s.get("timestep", "4 fs" if hmr else "2 fs"), "timestep")["fs"]
        dur = parse_drmd_time(s.get("duration"), "duration")["fs"]
        logI = parse_drmd_time(s.get("logInterval", "10 ps"), "logInterval")["fs"]
        if ts and stU != "META":
            if hmr and ts <= 2:
                add("INFO", where, "heavyProtons with timestep <= 2 fs: drSim.initialise_simulation only warns; no speed gain")
            if not hmr and ts > 2:
                add("WARN", where, f"timestep {ts:g} fs without heavyProtons (HBonds constraints only) is likely unstable")
            if ts > 4:
                add("WARN", where, f"timestep {ts:g} fs > 4 fs")
        if ts and logI and logI < ts:
            add("ERROR", where, "logInterval < timestep: report interval rounds to 0 steps")
        if dur and logI and logI > dur:
            add("WARN", where, "logInterval > duration: no frames or vitals rows will be written")
        tr = s.get("temperatureRange")
        if isinstance(tr, list) and tr and dur and ts:
            add("INFO", where, f"temperatureRange: {len(tr)} plateaus of round({int(dur / ts)}/{len(tr)}) steps (~{dur / len(tr) / 1000:g} ps each)")
    if stU == "META":
        if "temperatureRange" in s:
            add("ERROR", where, "META uses sim['temperature'] only (drMeta.run_metadynamics) -> KeyError with temperatureRange")
        if s.get("heavyProtons") is True:
            add("WARN", where, "heavyProtons ignored in META (drMeta createSystem has no hydrogenMass); keep timestep <= 2 fs")
        meta = s.get("metaDynamicsInfo")
        if not isinstance(meta, dict) or any(k not in meta for k in ("height", "biasFactor", "biases")):
            add("ERROR", where, "metaDynamicsInfo needs height, biasFactor, biases; META errors are NOT fatal in triage (typo '*+'); see drmd-metadynamics")
    if stU == "EM":
        if s.get("heavyProtons") is True:
            add("ERROR", where, "heavyProtons on EM -> KeyError sim['timestep'] in drSim.initialise_simulation")
        if "temperatureRange" in s:
            add("ERROR", where, "temperatureRange on EM -> KeyError sim['temperature'] in drSim.run_energy_minimisation")
        if st != "EM" and "maxIterations" not in s:
            add("ERROR", where, f"'{st}' skips check_em_options, so maxIterations is not defaulted -> KeyError")
        if st != "EM":
            add("WARN", where, "drOperator.run_simulation compares == 'EM', so this EM step is wrapped in firstAid")
    temp = s.get("temperature")
    if temp == 0 or (temp is not None and not isinstance(temp, int)):
        add("ERROR" if temp != 0 else "WARN", where, f"temperature {temp!r}: must be a positive int (0 is treated as missing -> 300 K)")
    tr = s.get("temperatureRange")
    if tr is not None and not isinstance(tr, list):
        add("ERROR", where, "temperatureRange not a list: check_shared_simulation_options crashes (len())")
    elif isinstance(tr, list) and not all(isinstance(t, int) and not isinstance(t, bool) for t in tr):
        add("ERROR", where, "temperatureRange must be a list of ints (K)")
    lint_restraints(s.get("restraintInfo"), where, add)


def lint_restraints(ri, where, add):
    if ri is None:
        return
    if not isinstance(ri, list) or not ri:
        add("ERROR", where, "restraintInfo must be a non-empty list")
        return
    need = {"distance": "r0", "angle": "theta0", "torsion": "phi0", "position": None}
    for j, r in enumerate(ri):
        bad = None
        if not isinstance(r, dict) or r.get("restraintType") not in need:
            bad = "restraintType must be position/distance/angle/torsion"
        elif not isinstance(r.get("selection"), dict) or "keyword" not in r["selection"]:
            bad = "selection with a keyword is required"
        elif not isinstance(r.get("parameters"), dict) or not isinstance(r["parameters"].get("k"), (int, float)) or r["parameters"]["k"] <= 0:
            bad = "parameters.k must be a positive number"
        elif need[r["restraintType"]] and not isinstance(r["parameters"].get(need[r["restraintType"]]), (int, float)):
            bad = f"parameters.{need[r['restraintType']]} must be a number"
        if bad:
            add("ERROR", where, f"restraint {j}: {bad}; check_restraintInfo raises KeyError on this instead of reporting (see drmd-restraints-selections)")


def lint_custom_selections(node, path, add):
    if isinstance(node, dict):
        if isinstance(node.get("customSelection"), list):
            for sel in node["customSelection"]:
                if isinstance(sel, dict):
                    if sel.get("RES_NAME") == "all" or sel.get("ATOM_NAME") == "all":
                        add("WARN", path, "'all' in customSelection passes triage but drSelector only treats '_' as a wildcard")
                    if isinstance(sel.get("RES_ID"), list) or isinstance(sel.get("RES_NAME"), list):
                        add("ERROR", path, "list RES_ID/RES_NAME: drSelector supports it but check_selection rejects it")
        for k, v in node.items():
            lint_custom_selections(v, f"{path}.{k}" if path else str(k), add)
    elif isinstance(node, list):
        for i, v in enumerate(node):
            lint_custom_selections(v, f"{path}[{i}]", add)


def validate_drmd_config(config, drmdSrc="", cpuCount=0, checkPaths=True):
    """config: dict or YAML path. drmdSrc: drMD repo or src dir (empty -> lint only)."""
    if isinstance(config, str):
        with open(config, "r") as fh:
            config = yaml.safe_load(fh)
    res = {"sections": None, "lint": lint_drmd_config(config), "effectiveConfig": None}
    if drmdSrc:
        res["fixesPresent"] = sorted(detect_drmd_fixes(drmdSrc))
        res["lint"] = apply_fix_awareness(res["lint"], set(res["fixesPresent"]))
        res["effectiveConfig"], res["sections"] = run_drmd_triage(config, drmdSrc, cpuCount)
        pi = res["sections"]["pathInfo"]
        if not checkPaths and not pi["ok"] and pi["disorders"] and all(
                v is None or "does not exist" in str(v) for v in pi["disorders"].values()):
            pi["ok"], pi["skipped"] = True, "inputDir existence not checked (checkPaths=False)"
    res["triageOk"] = None if res["sections"] is None else all(v["ok"] for v in res["sections"].values())
    res["lintErrors"] = sum(1 for lvl, _, _ in res["lint"] if lvl == "ERROR")
    return res


def flatten_disorders(d, prefix=""):
    if isinstance(d, dict):
        return [x for k, v in d.items() for x in flatten_disorders(v, f"{prefix}.{k}" if prefix else str(k))]
    return [] if d is None else [(prefix, d)]


def print_drmd_config_report(res, showNotes=True):
    if res["sections"] is not None:
        print(f"drMD triage: {'PASS' if res['triageOk'] else 'FAIL'}")
        for name, sec in res["sections"].items():
            status = "CRASH" if sec["crash"] else ("ok" if sec["ok"] else "FATAL")
            print(f"  [{status}] {name}" + (f": {sec['crash']}" if sec["crash"] else "") + (f" ({sec['skipped']})" if sec.get("skipped") else ""))
            for where, msg in flatten_disorders(sec["disorders"]):
                kind = "default" if isinstance(msg, str) and "default" in msg.lower() else "problem"
                if kind == "problem" or showNotes:
                    print(f"      {kind}: {where}: {msg}")
    print(f"lint: {res['lintErrors']} ERROR(s)")
    for lvl, where, msg in res["lint"]:
        if lvl != "INFO" or showNotes:
            print(f"  {lvl:5s} {where}: {msg}")


def make_drmd_config(inputDir, outputDir, protocol="standard", platform="CUDA", productionDuration="50 ns",
                     temperature=300, pH=7.4, restrainKeywords=None, trajectoryKeywords=None):
    """protocol: standard (WE1/WE2) | heating (temperatureRange ramp) | quick_test (CPU smoke test) | em_only (WE3)."""
    restr = [{"restraintType": "position", "parameters": {"k": 1000}, "selection": {"keyword": kw}}
             for kw in (restrainKeywords or ["protein", "ligand"])]
    em = {"stepName": "01_energy_minimisation", "simulationType": "EM", "temperature": temperature, "maxIterations": -1}
    md = lambda name, typ, dur, ts, log, hmr, extra: {"stepName": name, "simulationType": typ, "duration": dur,
                                                     "timestep": ts, "heavyProtons": hmr, "temperature": temperature,
                                                     "logInterval": log, **extra}
    if protocol == "em_only":
        steps = [em]
    elif protocol in ("standard", "quick_test"):
        q = protocol == "quick_test"
        steps = [em,
                 md("02_NVT_pre-equilibration", "NVT", "10 ps" if q else "100 ps", "4 fs", "1 ps", True, {"restraintInfo": restr}),
                 md("03_NPT_pre-equilibration", "NPT", "10 ps" if q else "100 ps", "4 fs", "1 ps", True, {"restraintInfo": restr}),
                 md("04_NPT_slow_timestep", "NPT", "10 ps", "0.5 fs", "1 ps", False, {}),
                 md("05_equilibration", "NPT", "20 ps" if q else "5 ns", "4 fs", "2 ps" if q else "500 ps", True, {}),
                 md("06_production_MD", "NPT", "20 ps" if q else productionDuration, "4 fs", "2 ps" if q else "50 ps", True, {})]
    elif protocol == "heating":
        heat = md("02_NVT_heating", "NVT", "125 ps", "1 fs", "5 ps", False, {"restraintInfo": restr})
        heat.pop("temperature")
        heat["temperatureRange"] = [50, 100, 150, 200, 250, temperature]
        steps = [em, heat,
                 md("03_NPT_restrained", "NPT", "250 ps", "2 fs", "10 ps", False, {"restraintInfo": restr}),
                 md("04_NPT_slow_timestep", "NPT", "10 ps", "0.5 fs", "1 ps", False, {}),
                 md("05_equilibration", "NPT", "5 ns", "4 fs", "500 ps", True, {}),
                 md("06_production_MD", "NPT", productionDuration, "4 fs", "50 ps", True, {})]
    else:
        raise ValueError("protocol must be standard, heating, quick_test or em_only")
    return {"pathInfo": {"inputDir": inputDir, "outputDir": outputDir},
            "hardwareInfo": {"parallelCPU": 1, "platform": "CPU" if protocol == "quick_test" else platform, "subprocessCpus": 1},
            "miscInfo": {"pH": pH, "firstAidMaxRetries": 10, "boxGeometry": "cubic", "boxSize": 10,
                         "writeMyMethodsSection": True, "skipPdbTriage": False,
                         "trajectorySelections": [{"selection": {"keyword": kw}} for kw in (trajectoryKeywords or ["all"])]},
            "simulationInfo": steps}


def write_drmd_config(config, path, anchorName="equilibrationRestraints"):
    """Write YAML; identical restraintInfo lists are emitted once as a named anchor (README 'Advanced YAML-ing')."""
    shared = next((s["restraintInfo"] for s in config.get("simulationInfo", []) if s.get("restraintInfo")), None)
    body = {k: v for k, v in config.items() if k != "simulationInfo"}
    text = yaml.safe_dump(body, sort_keys=False, default_flow_style=False)
    if shared is not None:
        text += f"{anchorName}: &{anchorName}\n" + yaml.safe_dump(shared, sort_keys=False, default_flow_style=False)
    steps = [{**s, "restraintInfo": "@@ANCHOR@@"} if shared is not None and s.get("restraintInfo") == shared else s
             for s in config.get("simulationInfo", [])]
    text += yaml.safe_dump({"simulationInfo": steps}, sort_keys=False, default_flow_style=False)
    text = text.replace("'@@ANCHOR@@'", f"*{anchorName}").replace("@@ANCHOR@@", f"*{anchorName}")
    with open(path, "w") as fh:
        fh.write(text)
    return path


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
