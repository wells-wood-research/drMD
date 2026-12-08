"""membrane_check.py - helper functions for the drmd-membrane agent skill (drMD main @ 1bcde0c).

Check membraneInfo, scan membrane input PDBs, summarise a packed membrane system.

Command line (from the drMD repo root):
    uv run python .claude/skills/drmd-membrane/scripts/membrane_check.py <function> key=value ...
    uv run python .claude/skills/drmd-membrane/scripts/membrane_check.py --help      # list functions and signatures
Python:
    import sys; sys.path.insert(0, ".claude/skills/drmd-membrane/scripts"); from membrane_check import *
"""
"""drmd-membrane helpers (drMD main @ 1bcde0c): membraneInfo mirror, config/PDB preflight, packed-system summary. stdlib + yaml."""
import os
import json
import glob
import copy
import yaml

MEMBRANE_DEFAULTS = {"lipids": "POPC", "lipidRatio": None, "orientation": "auto",
                     "saltConcentration": 0.15, "cation": "Na+", "anion": "Cl-",
                     "padding": 15.0, "waterThickness": 17.5, "boxSizeXY": None,
                     "proteinForceField": "ff14SB"}
ORIENTATIONS = ["auto", "memembed", "preoriented", "mempro"]
LIPID21_RESIDUES = ["AR", "CHL", "DHA", "LAL", "MY", "OL", "PA", "PC", "PE",
                    "PGR", "PGS", "PH-", "PS", "SA", "SPM", "ST"]
HEADGROUP_ATOMS = ["P31", "P"]
AMINO_ACIDS = ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET",
               "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "ASH", "GLH", "HIP", "HIE", "HID", "CYX",
               "CYM", "LYN", "ACE", "NME", "NHE"]
ION_NAMES = ["AG", "AL", "BA", "BR", "CA", "CD", "CE", "CL", "CO", "CR", "CS", "CU", "CU1", "Cl-", "F", "FE",
             "FE2", "HG", "IOD", "K", "K+", "LA", "LI", "MG", "MN", "NA", "NH4", "NI", "Na+", "PB", "PD", "RB",
             "SR", "ZN"]
SELECTION_KEYWORDS = ["all", "protein", "ligand", "water", "ions", "custom", "backbone", "lipid", "lipid_headgroups"]


def membrane_default_protocol():
    """Copy of drConfigTriage.get_membrane_default_simulation_info() (used when simulationInfo is absent)."""
    def posres(keyword, k):
        return {"restraintType": "position", "parameters": {"k": k}, "selection": {"keyword": keyword}}
    return [
        {"stepName": "01_energy_minimisation", "simulationType": "EM", "temperature": 300, "maxIterations": -1,
         "restraintInfo": [posres("backbone", 1000), posres("lipid_headgroups", 1000)]},
        {"stepName": "02_NVT_heating", "simulationType": "NVT", "duration": "125 ps", "timestep": "1 fs",
         "temperatureRange": [50, 100, 150, 200, 250, 300], "logInterval": "5 ps",
         "restraintInfo": [posres("backbone", 1000), posres("lipid_headgroups", 1000)]},
        {"stepName": "03_NPT_equilibration_restrained", "simulationType": "NPT", "duration": "250 ps",
         "timestep": "2 fs", "temperature": 300, "logInterval": "10 ps",
         "restraintInfo": [posres("backbone", 500), posres("lipid_headgroups", 250)]},
        {"stepName": "04_NPT_equilibration_relaxed", "simulationType": "NPT", "duration": "500 ps",
         "timestep": "2 fs", "temperature": 300, "logInterval": "10 ps",
         "restraintInfo": [posres("backbone", 100)]},
        {"stepName": "05_production_MD", "simulationType": "NPT", "duration": "10 ns", "timestep": "4 fs",
         "heavyProtons": True, "temperature": 300, "logInterval": "100 ps"},
    ]


def membrane_info_with_defaults(membraneInfo=True, hasSimulationInfo=False, boxGeometry="cubic"):
    """
    Mirror of drConfigTriage.check_membraneInfo. Returns
    {"ok", "membraneInfo" (filled), "disorders", "usesDefaultProtocol", "isMembrane"}.
    """
    if membraneInfo is None or membraneInfo is False:
        return {"ok": True, "membraneInfo": None, "disorders": {}, "usesDefaultProtocol": False, "isMembrane": False}
    info = {} if membraneInfo is True else copy.deepcopy(membraneInfo)
    if not isinstance(info, dict):
        return {"ok": False, "membraneInfo": None, "isMembrane": True, "usesDefaultProtocol": False,
                "disorders": {"membraneInfo": "membraneInfo must be True or a dictionary of options"}}
    disorders, ok = {}, True
    for key in info:
        if key not in MEMBRANE_DEFAULTS:
            disorders[key] = "Unknown membraneInfo option '%s'. Allowed: %s" % (key, ", ".join(MEMBRANE_DEFAULTS))
            ok = False
    for key, value in MEMBRANE_DEFAULTS.items():
        if info.get(key, None) is None:
            info[key] = value
            if value is not None:
                disorders[key] = "Automatic default used: %s" % value
    lipids = info["lipids"]
    if isinstance(lipids, list):
        lipids = ":".join(str(x) for x in lipids)
    if not isinstance(lipids, str) or lipids.strip() == "":
        disorders["lipids"] = "lipids must be a string, e.g. 'POPC' or 'POPC:CHL1'"
        ok = False
    else:
        lipids = lipids.replace(" ", "").upper()
        info["lipids"] = lipids
        leaflets = lipids.split("//")
        ratio = info["lipidRatio"]
        if ratio is None:
            ratio = "//".join(":".join(["1"] * len(leaf.split(":"))) for leaf in leaflets)
        ratio = str(ratio).replace(" ", "")
        info["lipidRatio"] = ratio
        ratioLeaflets = ratio.split("//")
        if len(ratioLeaflets) != len(leaflets) or any(
                len(r.split(":")) != len(leaf.split(":")) for r, leaf in zip(ratioLeaflets, leaflets)):
            disorders["lipidRatio"] = "lipidRatio '%s' does not match lipids '%s'" % (ratio, lipids)
            ok = False
        elif not all(x.replace(".", "", 1).isdigit() for r in ratioLeaflets for x in r.split(":")):
            disorders["lipidRatio"] = "lipidRatio must contain positive numbers, e.g. '3:1'"
            ok = False
    if info["orientation"] not in ORIENTATIONS:
        disorders["orientation"] = "orientation must be one of: auto, mempro, memembed, preoriented"
        ok = False
    for key, minValue in [("saltConcentration", 0), ("padding", 0.1), ("waterThickness", 0.1)]:
        value = info[key]
        if not isinstance(value, (int, float)) or isinstance(value, bool) or value < minValue:
            disorders[key] = "%s must be a number >= %s" % (key, minValue)
            ok = False
    if info["boxSizeXY"] is not None and (not isinstance(info["boxSizeXY"], (int, float)) or info["boxSizeXY"] <= 0):
        disorders["boxSizeXY"] = "boxSizeXY must be a positive number (Angstrom)"
        ok = False
    if info["cation"] not in ["Na+", "K+"]:
        disorders["cation"] = "cation must be 'Na+' or 'K+'"
        ok = False
    if info["anion"] not in ["Cl-"]:
        disorders["anion"] = "anion must be 'Cl-'"
        ok = False
    if info["proteinForceField"] not in ["ff14SB", "ff19SB"]:
        disorders["proteinForceField"] = "proteinForceField must be 'ff14SB' or 'ff19SB'"
        ok = False
    if boxGeometry == "octahedral":
        disorders["boxGeometry"] = "ignored for membranes (rectangular box)"
    if not hasSimulationInfo:
        disorders["simulationInfo"] = "No simulationInfo supplied: default membrane protocol will be used"
    return {"ok": ok, "membraneInfo": info, "disorders": disorders,
            "usesDefaultProtocol": not hasSimulationInfo, "isMembrane": True}


def check_membrane_config(configYaml, verbose=True):
    """
    Pre-flight a drMD batch config for membrane runs: the check_membraneInfo mirror plus the
    pitfalls drMD does not catch (YAML base-60 ratios, type-I + memembed, untested combinations,
    unknown selection keywords, unrestrained cholesterol). Returns {"ok", "errors", "warnings", "membraneInfo"}.
    """
    with open(configYaml) as fh:
        config = yaml.safe_load(fh)
    raw = config.get("membraneInfo", None)
    res = membrane_info_with_defaults(raw, config.get("simulationInfo") is not None,
                                      (config.get("miscInfo") or {}).get("boxGeometry", "cubic"))
    errors = ["%s: %s" % (k, v) for k, v in res["disorders"].items()
              if not res["ok"] and not str(v).startswith(("Automatic", "No simulationInfo", "ignored"))]
    warnings = []
    if not res["isMembrane"]:
        warnings.append("membraneInfo absent/False: this is NOT a membrane run")
    if isinstance(raw, dict) and isinstance(raw.get("lipidRatio"), int) and not isinstance(raw.get("lipidRatio"), bool):
        warnings.append("lipidRatio was read by YAML as the integer %d (unquoted a:b is base-60 in YAML 1.1): quote it, e.g. lipidRatio: \"9:1\"" % raw["lipidRatio"])
    info = res["membraneInfo"] or {}
    if info:
        if "//" in info["lipids"] and info["orientation"] in ["auto", "memembed"]:
            warnings.append("asymmetric leaflets (lower//upper) with orientation '%s': MEMEMBED assumes a cytoplasmic N-terminus (flips type-I proteins) and auto falls back to it; prefer mempro or preoriented" % info["orientation"])
        if info["orientation"] == "memembed":
            warnings.append("memembed: check sidedness for single-pass type-I proteins")
        if "CHL1" in info["lipids"] or "CHL" in info["lipids"].split(":"):
            warnings.append("cholesterol has no P31/P atom, so 'lipid_headgroups' restraints do not hold it during equilibration")
        if info["proteinForceField"] == "ff19SB":
            warnings.append("ff19SB is still run with TIP3P water in drMD membrane builds")
        if config.get("ligandInfo"):
            warnings.append("UNTESTED: ligands next to lipids (packmol-memgen --keepligs)")
        if (config.get("miscInfo") or {}).get("nonCanonicalResidueNames"):
            warnings.append("UNTESTED: non-canonical amino acids in a membrane build")
        if int((config.get("hardwareInfo") or {}).get("parallelCPU", 1)) > 1:
            warnings.append("UNTESTED: parallelCPU > 1 with membraneInfo")
        if str((config.get("hardwareInfo") or {}).get("platform", "CPU")).upper() == "CUDA":
            warnings.append("UNTESTED: CUDA platform with membraneInfo")
        steps = config.get("simulationInfo") or membrane_default_protocol()
        for step in steps:
            if str(step.get("simulationType", "")).upper() == "META":
                warnings.append("UNTESTED: META step '%s' with the membrane barostat" % step.get("stepName"))
            for restraint in step.get("restraintInfo") or []:
                keyword = (restraint.get("selection") or {}).get("keyword")
                if keyword not in SELECTION_KEYWORDS:
                    errors.append("step %s: unknown selection keyword '%s'" % (step.get("stepName"), keyword))
        if config.get("simulationInfo") and not any(
                (r.get("selection") or {}).get("keyword") in ["lipid", "lipid_headgroups"]
                for s in steps for r in (s.get("restraintInfo") or [])):
            warnings.append("custom simulationInfo has no lipid / lipid_headgroups restraints during equilibration")
    report = {"ok": res["ok"] and not errors, "errors": errors, "warnings": warnings, "membraneInfo": info,
              "usesDefaultProtocol": res["usesDefaultProtocol"]}
    if verbose:
        print("%s -> ok=%s  defaultProtocol=%s" % (os.path.basename(configYaml), report["ok"], report["usesDefaultProtocol"]))
        print("  membraneInfo:", json.dumps(info))
        for e in errors:
            print("  ERROR:", e)
        for w in warnings:
            print("  WARN :", w)
    return report


def scan_membrane_input_pdb(pdbFile, verbose=True):
    """
    Predicts what drMembrane.prepare_membrane_inputs keeps / drops from one input PDB and flags
    hetero residues that drMD would treat as ligands (detergents, crystal lipids must be removed by hand).
    """
    waters, dums, blankOcc, blankElem, badElem = 0, 0, 0, 0, []
    hetero, ions, chains, zs, dumZ = {}, {}, set(), [], []
    with open(pdbFile) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            resName = line[17:20].strip()
            if resName == "DUM":
                dums += 1
                dumZ.append(float(line[46:54]))
                continue
            if resName in ["HOH", "WAT"]:
                waters += 1
                continue
            padded = line.rstrip("\n").ljust(80)
            if padded[54:60].strip() == "":
                blankOcc += 1
            if padded[76:78].strip() == "":
                blankElem += 1
                atomName = padded[12:16].strip()
                if resName in ION_NAMES and len(atomName) > 1 and atomName[0].isalpha():
                    badElem.append("%s/%s" % (resName, atomName))
            zs.append(float(line[46:54]))
            chains.add(line[21])
            if resName in ION_NAMES:
                ions[resName] = ions.get(resName, 0) + 1
            elif resName not in AMINO_ACIDS:
                hetero[resName] = hetero.get(resName, 0) + 1
    summary = {"pdb": os.path.basename(pdbFile), "DUM_atoms_dropped": dums, "water_atoms_dropped": waters,
               "blank_occupancy_filled": blankOcc, "blank_element_inferred": blankElem,
               "ion_elements_misinferred": sorted(set(badElem)), "non_protein_atoms_kept": hetero, "ion_atoms_kept": ions,
               "chains": sorted(chains),
               "z_range": [round(min(zs), 1), round(max(zs), 1)] if zs else None,
               "DUM_z_planes": [round(min(dumZ), 1), round(max(dumZ), 1)] if dumZ else None}
    if verbose:
        print(json.dumps(summary))
        if hetero:
            print("  NOTE: non-protein residues %s are kept: drMD treats them as ligands (or ncAAs). Delete detergents / crystal lipids" % sorted(hetero))
        if dums and summary["DUM_z_planes"]:
            print("  OPM-style file (DUM planes at z=%s): orientation 'preoriented' is appropriate" % summary["DUM_z_planes"])
        if badElem:
            print("  WARN: blank element column; prepare_membrane_inputs would infer element from 1st letter for", sorted(set(badElem)))
    return summary


def summarise_membrane_build(runOrPrepDir, verbose=True):
    """
    Summarises a packed membrane system from drMD prep outputs:
    <out>/<pdb>/00_prep/{PROT|WHOLE}/MEMBRANE/{MEMBRANE_box.json, MEMBRANE_packed.pdb, packmol.inp, packmol-memgen.log}
    plus TLEAP.in / *.prmtop / *_solvated.pdb in the parent dir. Lipids per leaflet use head-group P / cholesterol O1 z
    relative to the mean head-group z.
    """
    hits = glob.glob(os.path.join(runOrPrepDir, "**", "MEMBRANE", "MEMBRANE_box.json"), recursive=True)
    if not hits:
        print("No MEMBRANE/MEMBRANE_box.json under", runOrPrepDir, "- packing not finished (see MEMBRANE/packmol-memgen.log, *_failed.txt)")
        return None
    boxJson = sorted(hits)[0]
    memDir = os.path.dirname(boxJson)
    prepSubDir = os.path.dirname(memDir)
    with open(boxJson) as fh:
        box = json.load(fh)
    out = {"memDir": memDir, "boxDims": box.get("boxDims"), "nWaters": box.get("nWaters"),
           "nSaltPairs": box.get("nSaltPairs"), "orientationUsed": box.get("orientationUsed"),
           "lipidFragments": box.get("nLipidResidues"),
           "lipids": (box.get("membraneInfo") or {}).get("lipids"),
           "lipidRatio": (box.get("membraneInfo") or {}).get("lipidRatio")}
    conc = (box.get("membraneInfo") or {}).get("saltConcentration")
    if conc is not None and box.get("nWaters"):
        out["expectedSaltPairs"] = int(round(conc * box["nWaters"] / 55.5))
    packed = os.path.join(memDir, "MEMBRANE_packed.pdb")
    heads, ions, caZ = [], {}, []
    if os.path.isfile(packed):
        with open(packed) as fh:
            for line in fh:
                if not line.startswith(("ATOM", "HETATM")):
                    continue
                resName, atomName = line[17:21].strip(), line[12:16].strip()
                if resName in LIPID21_RESIDUES and (atomName in HEADGROUP_ATOMS or (resName == "CHL" and atomName == "O1")):
                    heads.append((resName, float(line[46:54])))
                if resName in AMINO_ACIDS and atomName == "CA":
                    caZ.append(float(line[46:54]))
                if resName in ["Na+", "K+", "Cl-", "NA", "CL", "K"]:
                    ions[resName] = ions.get(resName, 0) + 1
    if heads:
        midZ = sum(z for r, z in heads if r != "CHL") / max(1, len([1 for r, z in heads if r != "CHL"]))
        lower, upper = {}, {}
        for resName, z in heads:
            target = upper if z > midZ else lower
            target[resName] = target.get(resName, 0) + 1
        out["leaflets"] = {"lower(-z)": lower, "upper(+z)": upper, "midplaneZ": round(midZ, 2)}
    out["packedIons(neutralising)"] = ions
    if caZ:
        out["firstCA_z/lastCA_z"] = [round(caZ[0], 1), round(caZ[-1], 1)]
    inp = os.path.join(memDir, "packmol.inp")
    out["packmolInpPresent"] = os.path.isfile(inp)
    tleapIn = os.path.join(prepSubDir, "TLEAP.in")
    if os.path.isfile(tleapIn):
        with open(tleapIn) as fh:
            tl = fh.read().splitlines()
        out["tleap"] = [x for x in tl if x.startswith(("source leaprc.protein", "source leaprc.lipid", "set mol box", "addIonsRand"))]
    out["prmtop"] = sorted(os.path.basename(f) for f in glob.glob(os.path.join(prepSubDir, "*.prmtop")))
    out["solvatedPdb"] = sorted(os.path.basename(f) for f in glob.glob(os.path.join(prepSubDir, "*_solvated.pdb")))
    if verbose:
        print(json.dumps(out, indent=1))
        if conc and out.get("nSaltPairs") == 0:
            print("  WARN: saltConcentration > 0 but nSaltPairs == 0 (no waters counted?) - bulk salt was NOT added")
        if not out["prmtop"]:
            print("  NOTE: no prmtop next to MEMBRANE/ - tleap has not run or failed (TLEAP.out / leap.log)")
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
