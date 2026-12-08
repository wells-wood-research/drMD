"""run_status.py - helper functions for the drmd-run-monitor-recover agent skill (drMD main @ 1bcde0c).

Report per-run/per-step status of a drMD output tree, scan logs, plan CPU/GPU use.

Command line (from the drMD repo root):
    uv run python .claude/skills/drmd-run-monitor-recover/scripts/run_status.py <function> key=value ...
    uv run python .claude/skills/drmd-run-monitor-recover/scripts/run_status.py --help      # list functions and signatures
Python:
    import sys; sys.path.insert(0, ".claude/skills/drmd-run-monitor-recover/scripts"); from run_status import *
"""
import os
import re
import time
import yaml

NOT_RUN_DIRS = ["00_AutoMethods", "00_clustered_pdbs", "00_configs", "00_drMD_logs", "00_vitals_reports", "01_ligand_parameters", "00_collated_pdbs", "00_membrane_inputs"]
ANSI_RE = r"\x1b\[[0-9;]*[A-Za-z]"
LOG_PATTERNS = [
    ["firstAid_try", r"Attempting simulation firstAid, try (\d+) of (\d+)"],
    ["firstAid_success", r"Success after (\d+) tries"],
    ["firstAid_failed", r"Max retries reached"],
    ["sim_error", r"Error running simulation: ?(.*)"],
    ["unexpected_error", r"Unexpected Error for (\S+)"],
    ["checkup_error", r"Error running checkup: ?(.*)"],
    ["skipped", r"Skipping (\S+) for run"],
    ["resumed", r"Resuming (\S+) from checkpoint"],
    ["prep_skipped", r"Prep steps already complete"],
    ["prep_done", r"Prep steps complete for"],
    ["command_stderr", r"Command error output"],
    ["prep_failed", r"failed during system preparation"],
    ["botched_system", r"For System:\s*(\S+)"],
    ["botched_message", r"With Message:\s*(.*)"],
]
LEAP_ERROR_RE = r"FATAL|Error!|does not have a type|Unknown residue|Could not open|Could not find unit|Failed to"


def read_drmd_config(config):
    """config may be a dict, a path to a batch/per-run YAML, or None."""
    if config is None or isinstance(config, dict):
        return config
    with open(config) as fh:
        return yaml.safe_load(fh)


def scan_drmd_log(logFile):
    """Scan a drMD log or captured stdout (prep/simulations/aftercare/nohup) for firstAid, skip/resume and error events (ANSI stripped)."""
    out = {"exists": os.path.isfile(logFile), "events": {}, "errors": [], "last_progress": None}
    if not out["exists"]:
        return out
    with open(logFile, errors="replace") as fh:
        lines = [re.sub(ANSI_RE, "", ln).rstrip() for ln in fh]
    for ln in lines:
        for name, pat in LOG_PATTERNS:
            m = re.search(pat, ln)
            if m:
                out["events"].setdefault(name, []).append(m.groups())
                if name in ("sim_error", "unexpected_error", "checkup_error", "firstAid_failed", "command_stderr", "prep_failed", "botched_message"):
                    out["errors"].append(ln.strip()[:300])
        if "Progress:" in ln:
            out["last_progress"] = ln.replace("-->", "").strip()[:200]
    return out


def scan_leap_log(leapLog):
    """Last LEaP session in leap.log: error count and suspicious lines."""
    out = {"exists": os.path.isfile(leapLog), "errors": None, "problems": []}
    if not out["exists"]:
        return out
    txt = open(leapLog, errors="replace").read()
    sessions = re.split(r"\n(?=log started)", txt)
    last = sessions[-1]
    m = re.findall(r"Exiting LEaP: Errors = (\d+)", last)
    out["errors"] = int(m[-1]) if m else None
    out["problems"] = [ln.strip()[:200] for ln in last.splitlines() if re.search(LEAP_ERROR_RE, ln)][:20]
    return out


def read_progress(stepDir):
    """Last row of progress_report.csv (live in stepDir, or tidied into 00_reporters_and_plots)."""
    for sub in ["", "00_reporters_and_plots"]:
        csv = os.path.join(stepDir, sub, "progress_report.csv")
        if os.path.isfile(csv) and os.path.getsize(csv) > 0:
            with open(csv, errors="replace") as fh:
                rows = [r for r in fh.read().splitlines() if r.strip()]
            header = [h.strip().strip("#").strip('"') for h in rows[0].split(",")]
            last = rows[-1].split(",") if len(rows) > 1 else []
            rec = dict(zip(header, [v.strip().strip('"') for v in last]))
            return {"file": csv, "progress": rec.get("Progress (%)"), "time_remaining": rec.get("Time Remaining"),
                    "speed_ns_day": rec.get("Speed (ns/day)"), "age_s": round(time.time() - os.path.getmtime(csv))}
    return None


def step_status(runDir, stepName, simulationType="NPT"):
    """Status of one step dir, mirroring drOperator.skip_resume_or_simulate (+ firstAid/partial files)."""
    stepDir = os.path.join(runDir, stepName)
    st = {"step": stepName, "type": str(simulationType).upper()}
    if not os.path.isdir(stepDir):
        st["state"] = "not_started"
        return st
    files = os.listdir(stepDir)
    if stepName + ".xml" in files:
        st["state"] = "done"
        if st["type"] != "EM" and not os.path.isdir(os.path.join(stepDir, "00_reporters_and_plots")):
            st["state"] = "done_checkup_incomplete"
    elif "checkpoint.chk" in files:
        st["state"] = "resumable"
    else:
        st["state"] = "will_rerun"
    st["partials"] = sorted(f for f in files if "_partial_" in f)
    faDir = os.path.join(stepDir, "firstAid")
    if os.path.isdir(faDir):
        sub = os.listdir(faDir)
        st["firstAid_attempts"] = sorted(set(int(m.group(1)) for s in sub for m in [re.search(r"firstAid_step_\w+?_(\d+)$", s)] if m))
    st["progress"] = read_progress(stepDir)
    st["endpoint_pdb"] = (os.path.basename(runDir) + ".pdb") in files
    return st


def prep_status(runDir, hasLigand=False):
    """00_prep outputs, the dir drPrep.choose_to_skip_prep will check, leap.log and membrane failure files."""
    prepDir = os.path.join(runDir, "00_prep")
    out = {"exists": os.path.isdir(prepDir), "built_in": None, "skip_checks": "WHOLE" if hasLigand else "PROT"}
    for sub in ["WHOLE", "PROT"]:
        d = os.path.join(prepDir, sub)
        if not os.path.isdir(d):
            continue
        fl = os.listdir(d)
        have = [any(f.endswith(".prmtop") for f in fl), any(f.endswith(".inpcrd") for f in fl), any(f.endswith("_solvated.pdb") for f in fl)]
        if all(have) and out["built_in"] is None:
            out["built_in"] = sub
            out["leap"] = scan_leap_log(os.path.join(d, "leap.log"))
        out.setdefault("leap", scan_leap_log(os.path.join(d, "leap.log")) if "leap.log" in fl else None)
        mem = os.path.join(d, "MEMBRANE")
        if os.path.isdir(mem):
            out["membrane_failed_files"] = [f for f in os.listdir(mem) if f.endswith("_failed.txt")]
    out["prepped"] = out["built_in"] is not None
    out["will_skip_prep"] = out["built_in"] == out["skip_checks"]
    if out["prepped"] and not out["will_skip_prep"]:
        out["note"] = "prep files are in %s but choose_to_skip_prep checks %s: prep reruns on every invocation" % (out["built_in"], out["skip_checks"])
    return out


def run_status(outputDir, config=None):
    """Walk a drMD output tree -> {'runs': {name: {...}}, 'batch': {...}}. config: batch YAML path/dict (optional)."""
    cfg = read_drmd_config(config) or {}
    logDir = os.path.join(outputDir, "00_drMD_logs")
    names = set(d for d in os.listdir(outputDir) if os.path.isdir(os.path.join(outputDir, d)) and d not in NOT_RUN_DIRS) if os.path.isdir(outputDir) else set()
    inDir = (cfg.get("pathInfo") or {}).get("inputDir")
    if cfg.get("membraneInfo"):
        inDir = os.path.join(outputDir, "00_membrane_inputs")
    expected = set(os.path.splitext(f)[0] for f in os.listdir(inDir) if f.endswith(".pdb")) if inDir and os.path.isdir(inDir) else set()
    aftercare = cfg.get("aftercareInfo") or {}
    res = {"outputDir": outputDir, "runs": {},
           "batch": {"logs": sorted(os.listdir(logDir)) if os.path.isdir(logDir) else [], "missing_runs": sorted(expected - names),
                     "removeAllSimulationDirs": bool(aftercare.get("removeAllSimulationDirs")), "removeStepDirs": aftercare.get("removeStepDirs") or []}}
    for name in sorted(names | expected):
        runDir = os.path.join(outputDir, name)
        runCfgFile = os.path.join(outputDir, "00_configs", name + "_config.yaml")
        runCfg = read_drmd_config(runCfgFile) if os.path.isfile(runCfgFile) else cfg
        sims = runCfg.get("simulationInfo") or cfg.get("simulationInfo") or []
        if sims:
            steps = [[s["stepName"], s.get("simulationType", "NPT")] for s in sims]
        else:
            steps = [[d, "?"] for d in sorted(os.listdir(runDir)) if d != "00_prep"] if os.path.isdir(runDir) else []
        r = {"run_dir_exists": os.path.isdir(runDir), "prep": prep_status(runDir, "ligandInfo" in runCfg),
             "steps": [step_status(runDir, s, t) for s, t in steps],
             "sim_log": scan_drmd_log(os.path.join(logDir, name + "_simulations.log")),
             "prep_log": scan_drmd_log(os.path.join(logDir, name + "_prep.log")), "warnings": []}
        states = [s["state"] for s in r["steps"]]
        if not r["run_dir_exists"]:
            r["verdict"] = "removed_by_aftercare" if res["batch"]["removeAllSimulationDirs"] else "not_started"
        elif states and all(s.startswith("done") for s in states):
            r["verdict"] = "complete"
        elif not r["prep"]["prepped"]:
            r["verdict"] = "failed_in_prep" if r["prep"]["exists"] else "not_started"
        else:
            first = next(s for s in r["steps"] if not s["state"].startswith("done"))
            fresh = (first.get("progress") or {}).get("age_s")
            r["verdict"] = "running_or_stalled:" + first["step"] if fresh is not None and fresh < 600 else "stopped_at:" + first["step"]
        if any(s["type"] == "META" for s in r["steps"]) and (runCfg.get("miscInfo") or cfg.get("miscInfo") or {}).get("firstAidMaxRetries", 10) == 0:
            r["warnings"].append("META step with firstAidMaxRetries 0: drMeta's own firstAid wrapper raises TypeError without running the step")
        if r["steps"] and r["steps"][0]["type"] != "EM":
            r["warnings"].append("first step is not EM: MD loads saveFile=None -> TypeError in drSim.load_simulation_state")
        for i, s in enumerate(r["steps"]):
            if s["state"] == "resumable":
                r["warnings"].append("%s resumes from checkpoint: step count is reset, full nSteps rerun; merged vitals length may not match (drSplicer.fix_merged_vitals)" % s["step"])
                if i == 0:
                    r["warnings"].append("resuming the first step hits UnboundLocalError (stepName) in drOperator.run_simulation")
            if s["state"] == "done_checkup_incomplete":
                r["warnings"].append("%s has its XML but no 00_reporters_and_plots: drCheckup failed after the step finished; rerun will skip it" % s["step"])
            if s["step"] in res["batch"]["removeStepDirs"] and s["state"] == "not_started":
                s["state"] = "removed_by_aftercare?"
        if r["prep"].get("note"):
            r["warnings"].append(r["prep"]["note"])
        res["runs"][name] = r
    return res


def print_run_status(status):
    """Compact human-readable report of run_status() output."""
    b = status["batch"]
    print("outputDir:", status["outputDir"])
    print("  logs:", ", ".join(b["logs"]) or "-", "| missing runs:", ", ".join(b["missing_runs"]) or "-")
    for name, r in status["runs"].items():
        pr = r["prep"]
        leap = pr.get("leap") or {}
        print("\n[%s] verdict=%s  prep=%s (in %s; skip checks %s) leapErrors=%s" % (name, r["verdict"], pr["prepped"], pr["built_in"], pr["skip_checks"], leap.get("errors")))
        for s in r["steps"]:
            extra = []
            if s.get("firstAid_attempts"):
                extra.append("firstAid tries " + str(s["firstAid_attempts"]))
            if s.get("partials"):
                extra.append("%d partial files" % len(s["partials"]))
            if s.get("progress"):
                extra.append("progress %s%% (rem %s, %ss old)" % (s["progress"]["progress"], s["progress"]["time_remaining"], s["progress"]["age_s"]))
            print("   %-28s %-5s %-24s %s" % (s["step"], s["type"], s["state"], "; ".join(extra)))
        ev = r["sim_log"]["events"]
        if ev:
            print("   log events:", {k: len(v) for k, v in ev.items()})
        for e in (r["prep_log"]["errors"] + r["sim_log"]["errors"])[-5:]:
            print("   ERR:", e)
        for p_ in leap.get("problems", [])[:5]:
            print("   LEAP:", p_)
        for w in r["warnings"]:
            print("   WARN:", w)


def plan_hardware(config, nPdbs=None, nCpus=None):
    """Mirror drConfigTriage.check_hardwareInfo and drMD.run_parallel batching for a batch config."""
    import numpy as np
    cfg = read_drmd_config(config) or {}
    hw = dict({"parallelCPU": 1, "subprocessCpus": 1, "platform": "CPU"}, **(cfg.get("hardwareInfo") or {}))
    nCpus = nCpus or os.cpu_count()
    inDir = (cfg.get("pathInfo") or {}).get("inputDir")
    if nPdbs is None and inDir and os.path.isdir(inDir):
        nPdbs = len([f for f in os.listdir(inDir) if f.endswith(".pdb")])
    out = {"parallelCPU": hw["parallelCPU"], "subprocessCpus": hw["subprocessCpus"], "platform": hw["platform"], "nCpus": nCpus, "nPdbs": nPdbs, "problems": []}
    for k in ["parallelCPU", "subprocessCpus"]:
        if not isinstance(hw[k], int) or hw[k] < 1:
            out["problems"].append(k + " must be a positive int")
    if str(hw["platform"]).upper() not in ["CUDA", "OPENCL", "CPU"]:
        out["problems"].append("platform must be CUDA, OpenCL or CPU")
    if not out["problems"] and hw["parallelCPU"] * hw["subprocessCpus"] > nCpus:
        out["problems"].append("parallelCPU*subprocessCpus=%d > %d cores: config triage rejects this" % (hw["parallelCPU"] * hw["subprocessCpus"], nCpus))
    if nPdbs and not out["problems"]:
        out["pdbs_per_worker"] = [len(a) for a in np.array_split(np.arange(nPdbs), hw["parallelCPU"])]
        if hw["parallelCPU"] > nPdbs:
            out["problems"].append("more workers than PDBs: %d workers idle" % (hw["parallelCPU"] - nPdbs))
    if str(hw["platform"]).upper() in ["CUDA", "OPENCL"] and isinstance(hw["parallelCPU"], int) and hw["parallelCPU"] > 1:
        out["problems"].append("all %d workers share the default GPU (no device index is set); restrict with CUDA_VISIBLE_DEVICES" % hw["parallelCPU"])
    return out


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
