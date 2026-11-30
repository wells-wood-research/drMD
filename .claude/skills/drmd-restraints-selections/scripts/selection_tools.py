"""selection_tools.py - helper functions for the drmd-restraints-selections agent skill (drMD main @ 1bcde0c).

Preview drMD selections on a PDB, check and build restraint blocks.

Command line (from the drMD repo root):
    uv run python .claude/skills/drmd-restraints-selections/scripts/selection_tools.py <function> key=value ...
    uv run python .claude/skills/drmd-restraints-selections/scripts/selection_tools.py --help      # list functions and signatures
Python:
    import sys; sys.path.insert(0, ".claude/skills/drmd-restraints-selections/scripts"); from selection_tools import *
"""
"""Helpers for drMD selections and restraints (mirrors drMD main @ 1bcde0c, src/ only).

preview_selection  - reproduce drSelector.get_atom_indexes on a PDB and summarise the match
check_restraints   - reproduce drConfigTriage restraint/selection validation + per-PDB atom counts
                     and current geometry (distance/angle/dihedral) for each restraint
build_restraint    - make one restraintInfo entry; atom_spec makes one customSelection entry
restraints_to_yaml - dump a restraint list as YAML (optionally as a reusable &anchor)
find_reference_pdb - locate the solvated PDB drMD evaluates selections against
predict_ligand_atom_names - the atom names drPrep gives a ligand with non-unique names
"""
import os
import glob
import math
import numpy as np
import pandas as pd
import yaml

# drListInitiator (main @ 1bcde0c) - copied verbatim
DRMD_AMINO_ACIDS = ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS",
                    "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
                    "ASH", "GLH", "HIP", "HIE", "HID", "CYX", "CYM", "LYN", "ACE", "NME", "NHE"]
DRMD_BACKBONE_ATOMS = ["N", "CA", "C", "O"]
DRMD_SOLVENT = ["HOH", "WAT"]
DRMD_IONS = ["AG", "AL", "Ag", "BA", "BR", "Be", "CA", "CD", "CE", "CL", "CO", "CR", "CS", "CU", "CU1", "Ce",
             "Cl-", "Cr", "Dy", "EU", "EU3", "Er", "F", "FE", "FE2", "GD3", "H3O+", "HE+", "HG", "HZ+", "Hf",
             "IN", "IOD", "K", "K+", "LA", "LI", "LU", "MG", "MN", "NA", "NH4", "NI", "Na+", "Nd", "PB", "PD",
             "PR", "PT", "Pu", "RB", "Ra", "SM", "SR", "Sm", "Sn", "TB", "TL", "Th", "Tl", "Tm", "U4+", "V2+",
             "Y", "YB2", "ZN", "Zr"]
DRMD_LIPIDS = ["AR", "CHL", "DHA", "LAL", "MY", "OL", "PA", "PC", "PE", "PGR", "PGS", "PH-", "PS", "SA", "SPM", "ST"]
DRMD_LIPID_HEADGROUP_ATOMS = ["P31", "P"]
DRMD_KEYWORDS = ["all", "protein", "ligand", "water", "ions", "custom", "backbone", "lipid", "lipid_headgroups"]
DRMD_RESTRAINT_TYPES = ["position", "distance", "angle", "torsion"]
DRMD_N_ATOMS = {"distance": 2, "angle": 3, "torsion": 4}
DRMD_TARGET_KEY = {"distance": "r0", "angle": "theta0", "torsion": "phi0"}

def read_pdb_atoms(pdbFile):
    """Parse ATOM/HETATM lines exactly as pdbUtils.pdb2df (2024.0.2) does: blank chain -> 'A',
    RES_ID int when parseable, residue name = columns 18-20 (so 4-char names are truncated)."""
    rows = []
    with open(pdbFile) as fh:
        for line in fh:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                chain = line[21:22].strip() or "A"
                try:
                    resId = int(line[22:26].strip())
                except ValueError:
                    resId = line[22:26].strip()
                rows.append([line[12:16].strip(), line[17:20].strip(), chain, resId,
                             float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return pd.DataFrame(rows, columns=["ATOM_NAME", "RES_NAME", "CHAIN_ID", "RES_ID", "X", "Y", "Z"])

def select_atom_indexes(selection, pdbFile):
    """Reproduce drSelector.get_atom_indexes. Returns (indexes, problems). Where drMD would raise,
    'problems' says so and indexes is what drMD would have used (or [])."""
    df = read_pdb_atoms(pdbFile)
    problems = []
    kw = selection.get("keyword")
    rn, an = df["RES_NAME"], df["ATOM_NAME"]
    masks = {"all": rn == rn,
             "backbone": an.isin(DRMD_BACKBONE_ATOMS) & rn.isin(DRMD_AMINO_ACIDS),
             "protein": rn.isin(DRMD_AMINO_ACIDS),
             "water": rn.isin(DRMD_SOLVENT),
             "ions": rn.isin(DRMD_IONS),
             "ligand": ~rn.isin(DRMD_AMINO_ACIDS + DRMD_SOLVENT + DRMD_IONS + DRMD_LIPIDS),
             "lipid": rn.isin(DRMD_LIPIDS),
             "lipid_headgroups": rn.isin(DRMD_LIPIDS) & an.isin(DRMD_LIPID_HEADGROUP_ATOMS)}
    if kw in masks:
        return df[masks[kw]].index.tolist(), problems
    if kw != "custom":
        return [], ["keyword %r is not a drSelector keyword: drMD selects nothing" % (kw,)]
    indexes = []
    for n, entry in enumerate(selection.get("customSelection") or []):
        conds = []
        for key in ["CHAIN_ID", "RES_NAME", "RES_ID", "ATOM_NAME"]:
            val = entry.get(key)
            if val == "_":
                continue
            if isinstance(val, list):
                conds.append(df[key].isin(val))
            elif isinstance(val, (str, int)):
                conds.append(df[key] == val)
        if not conds:
            problems.append("customSelection[%d]: every field is '_' -> drSelector crashes (KeyError: True); use keyword: all" % n)
            continue
        hit = df[np.logical_and.reduce(conds)].index.tolist()
        if not hit:
            problems.append("customSelection[%d] %s matched 0 atoms" % (n, entry))
        indexes += hit
    return indexes, problems

def preview_selection(selection, pdbFile, show=True, maxRows=15):
    """Summarise what a drMD selection matches in pdbFile (use the *_solvated.pdb from 00_prep when it exists).
    Returns a dict: n_atoms, n_residues, residues (DataFrame), indexes, warnings."""
    if "selection" in selection and "keyword" not in selection:
        selection = selection["selection"]
    df = read_pdb_atoms(pdbFile)
    idx, warns = select_atom_indexes(selection, pdbFile)
    warns = list(warns) + validate_selection(selection)
    if len(idx) != len(set(idx)):
        warns.append("%d duplicate atom indexes (overlapping customSelection entries): drMD does not de-duplicate"
                     % (len(idx) - len(set(idx))))
    sub = df.loc[sorted(set(idx))]
    res = (sub.groupby(["CHAIN_ID", "RES_ID", "RES_NAME"], sort=False).size().reset_index(name="n_atoms")
           if len(sub) else pd.DataFrame(columns=["CHAIN_ID", "RES_ID", "RES_NAME", "n_atoms"]))
    kw = selection.get("keyword")
    if kw == "ligand" and len(sub):
        warns.append("'ligand' = every residue not protein/water/ion/lipid; here: %s" % sorted(sub["RES_NAME"].unique()))
    if kw in ("protein", "backbone"):
        unknown = sorted(set(df["RES_NAME"]) - set(DRMD_AMINO_ACIDS) - set(DRMD_SOLVENT) - set(DRMD_IONS) - set(DRMD_LIPIDS))
        if unknown:
            warns.append("residues %s are NOT in '%s' (non-canonical names are excluded)" % (unknown, kw))
    if "_solvated" not in os.path.basename(pdbFile):
        warns.append("not a *_solvated.pdb: drMD selects on 00_prep/<PROT|WHOLE>/<name>_solvated.pdb (names/atoms may differ)")
    out = {"n_atoms": len(idx), "n_unique_atoms": len(set(idx)), "n_residues": len(res), "residues": res,
           "indexes": idx, "warnings": warns}
    if show:
        print("selection %s -> %d atoms (%d unique) in %d residues of %s" % (
            selection if kw == "custom" else kw, len(idx), len(set(idx)), len(res), os.path.basename(pdbFile)))
        if len(res):
            print(res.head(maxRows).to_string(index=False))
            if len(res) > maxRows:
                print("... %d more residues" % (len(res) - maxRows))
        for w in warns:
            print("WARNING:", w)
    return out

def validate_selection(selection):
    """drConfigTriage.check_selection rules (selection = the inner dict with 'keyword')."""
    kw = selection.get("keyword")
    if kw is None:
        return ["No keyword specified in selection"]
    if not isinstance(kw, str) or kw not in DRMD_KEYWORDS:
        return ["keyword %r rejected (allowed: %s; case-sensitive)" % (kw, DRMD_KEYWORDS)]
    probs = []
    if kw == "custom":
        cs = selection.get("customSelection")
        if not isinstance(cs, list):
            return ["customSelection must be a list of dicts"]
        for n, e in enumerate(cs):
            if not isinstance(e, dict):
                probs.append("customSelection[%d] is not a dict -> validator crashes (AttributeError)" % n)
                continue
            for key in ["CHAIN_ID", "RES_NAME", "RES_ID", "ATOM_NAME"]:
                if e.get(key) is None:
                    probs.append("customSelection[%d]: no %s" % (n, key))
            r, i, a = e.get("RES_NAME"), e.get("RES_ID"), e.get("ATOM_NAME")
            if r == "all" or i == "all" or a == "all" or e.get("CHAIN_ID") == "all":
                probs.append("customSelection[%d]: 'all' is not a wildcard in drSelector (use '_')" % n)
            if r is not None and r != "all" and (not isinstance(r, str) or len(r) > 3):
                probs.append("customSelection[%d]: RES_NAME must be one string of <=3 chars (lists rejected by validator)" % n)
            if i is not None and i != "_" and (not isinstance(i, int) or isinstance(i, bool)):
                probs.append("customSelection[%d]: RES_ID must be an int or '_' (lists/strings rejected)" % n)
            if a is not None and (not isinstance(a, str) or len(a) > 4):
                probs.append("customSelection[%d]: ATOM_NAME must be one string of <=4 chars (lists rejected)" % n)
    return probs

def check_restraints(restraintInfo, pdbFile=None, show=True):
    """Validate a restraintInfo list like drConfigTriage.check_restraintInfo/check_restraint_parameters,
    flag the inputs that crash the validator, and (with pdbFile) count atoms and measure the current value."""
    report = []
    if not isinstance(restraintInfo, list) or not restraintInfo:
        report.append({"index": None, "errors": ["restraintInfo must be a non-empty list"], "notes": []})
    for n, r in enumerate(restraintInfo if isinstance(restraintInfo, list) else []):
        errs, notes = [], []
        if not isinstance(r, dict):
            report.append({"index": n, "errors": ["entry is not a dict"], "notes": []})
            continue
        rt = r.get("restraintType")
        par = r.get("parameters") or {}
        sel = r.get("selection")
        if rt not in DRMD_RESTRAINT_TYPES:
            errs.append("restraintType %r not in %s ('dihedral' is NOT accepted; use 'torsion')" % (rt, DRMD_RESTRAINT_TYPES))
        if not isinstance(sel, dict):
            errs.append("selection must be a dict with 'keyword'")
        else:
            errs += validate_selection(sel)
        if "parameters" not in r:
            errs.append("no parameters dict")
        k = par.get("k")
        if not k or not isinstance(k, (int, float)) or k <= 0:
            errs.append("k must be a positive number (got %r)" % (k,))
        tkey = DRMD_TARGET_KEY.get(rt)
        if tkey:
            t = par.get(tkey)
            if t is None:
                errs.append("%s required for %s" % (tkey, rt))
            elif not isinstance(t, (int, float)):
                errs.append("%s must be a number -> validator crashes with TypeError on strings" % tkey)
            elif rt == "torsion" and not -180 <= t <= 180:
                errs.append("phi0 must be in [-180, 180]")
            elif rt == "angle" and not 0 <= t <= 360:
                errs.append("theta0 must be in [0, 360]")
            elif rt == "angle" and t > 180:
                notes.append("theta0 > 180 passes the validator but a bond angle is 0-180 deg: unreachable target")
            elif rt == "distance" and t <= 0:
                errs.append("r0 must be > 0 Angstrom" if t < 0 else "r0 = 0 passes the validator but is unphysical")
        nConfigErrs = len(errs)
        extra = set(par) - {"k", tkey}
        if extra:
            notes.append("parameters %s are ignored by drRestraints" % sorted(extra))
        if pdbFile and isinstance(sel, dict):
            idx, sprobs = select_atom_indexes(sel, pdbFile)
            notes += sprobs
            need = DRMD_N_ATOMS.get(rt)
            if need and len(idx) != need:
                errs.append("selection matches %d atoms; drRestraints raises ValueError unless exactly %d" % (len(idx), need))
            elif rt == "position" and not idx:
                errs.append("position selection matches 0 atoms: drMD adds an empty force silently (no restraint)")
            if need and len(idx) == need:
                xyz = read_pdb_atoms(pdbFile).loc[idx, ["X", "Y", "Z"]].to_numpy(float)
                cur = measure_geometry(xyz)
                notes.append("current %s in this PDB = %.2f %s (target %s)" % (
                    rt, cur, "A" if rt == "distance" else "deg", par.get(tkey)))
            if rt == "position":
                notes.append("%d atoms restrained to their 00_prep inpcrd coordinates" % len(idx))
        if n == 0 and nConfigErrs:
            notes.append("invalid FIRST entry: drMD's check_restraintInfo crashes (KeyError: 'restraintInfo')")
        if n > 0 and rt is None:
            notes.append("missing restraintType: drMD's check_restraint_parameters crashes (AttributeError on None.upper)")
        report.append({"index": n, "restraintType": rt, "errors": errs, "notes": notes})
    if show:
        for e in report:
            print("restraint_%s [%s]: %s" % (e["index"], e.get("restraintType"), "OK" if not e["errors"] else "ERROR"))
            for x in e["errors"]:
                print("   ERROR:", x)
            for x in e["notes"]:
                print("   note:", x)
    return report

def measure_geometry(xyz):
    """Distance (A), angle (deg) or dihedral (deg, IUPAC sign, matches OpenMM's torsion) for 2/3/4 points."""
    xyz = np.asarray(xyz, float)
    if len(xyz) == 2:
        return float(np.linalg.norm(xyz[1] - xyz[0]))
    if len(xyz) == 3:
        a, b = xyz[0] - xyz[1], xyz[2] - xyz[1]
        return float(math.degrees(math.acos(np.clip(np.dot(a, b) / np.linalg.norm(a) / np.linalg.norm(b), -1, 1))))
    b0, b1, b2 = xyz[0] - xyz[1], xyz[2] - xyz[1], xyz[3] - xyz[2]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return float(math.degrees(math.atan2(np.dot(np.cross(b1n, v), w), np.dot(v, w))))

def atom_spec(chain="_", resName="_", resId="_", atomName="_"):
    """One customSelection entry. Use '_' as wildcard; one value per field passes the validator."""
    return {"CHAIN_ID": chain, "RES_NAME": resName, "RES_ID": resId, "ATOM_NAME": atomName}

def build_restraint(restraintType, k, keyword=None, atoms=None, target=None):
    """One restraintInfo entry. keyword='protein'/'backbone'/... OR atoms=[atom_spec(...), ...] (order matters
    for distance/angle/torsion). target = r0 (Angstrom) / theta0 (deg) / phi0 (deg)."""
    if restraintType not in DRMD_RESTRAINT_TYPES:
        raise ValueError("restraintType must be one of %s" % DRMD_RESTRAINT_TYPES)
    sel = {"keyword": keyword} if keyword else {"keyword": "custom", "customSelection": list(atoms or [])}
    par = {"k": k}
    if restraintType in DRMD_TARGET_KEY:
        if target is None:
            raise ValueError("%s restraint needs target=%s" % (restraintType, DRMD_TARGET_KEY[restraintType]))
        par[DRMD_TARGET_KEY[restraintType]] = target
    return {"restraintType": restraintType, "parameters": par, "selection": sel}

def restraints_to_yaml(restraints, anchor=None):
    """YAML text for a restraint list; with anchor='eqRestraints' it is a top-level key you can reuse
    as `restraintInfo: *eqRestraints` in several simulationInfo steps."""
    body = yaml.safe_dump(restraints, sort_keys=False, default_flow_style=None)
    if anchor:
        return "%s: &%s\n" % (anchor, anchor) + "".join("  " + ln + "\n" for ln in body.splitlines())
    return "restraintInfo:\n" + "".join("  " + ln + "\n" for ln in body.splitlines())

def predict_ligand_atom_names(pdbFile, ligandName):
    """drPrep.ensure_ligand_atoms_are_unique: if a ligand's atom names are not unique, rename_heteroatoms renames
    EVERY atom to ELEMENT + suffix (1A..9A, 1B..9B, ...) in file order. Returns old->new names for the input
    heavy atoms. With protons: False, obabel adds H first; assumed appended after heavy atoms (unverified)."""
    rows = []
    with open(pdbFile) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")) and line[17:20].strip() == ligandName:
                rows.append((line[12:16].strip(), line[76:78].strip(), line[21:22].strip() or "A", line[22:26].strip()))
    df = pd.DataFrame(rows, columns=["ATOM_NAME", "ELEMENT", "CHAIN_ID", "RES_ID"])
    if df["ATOM_NAME"].is_unique:
        df["DRMD_NAME"] = df["ATOM_NAME"]
        return df
    suffixes = [str(num) + chr(65 + let) for let in range(26) for num in range(1, 10)]
    df["DRMD_NAME"] = [(e if e else a[0]) + suffixes[n] for n, (a, e) in enumerate(zip(df["ATOM_NAME"], df["ELEMENT"]))]
    return df

def find_reference_pdb(runDir):
    """The PDB drMD passes to drSelector (refPdb) for one run dir <outputDir>/<pdbName>:
    00_prep/WHOLE/*_solvated.pdb (ligands or ions present) else 00_prep/PROT/*_solvated.pdb."""
    hits = []
    for sub in ["WHOLE", "PROT"]:
        hits += sorted(glob.glob(os.path.join(runDir, "00_prep", sub, "*_solvated.pdb")))
    return hits[0] if hits else None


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
