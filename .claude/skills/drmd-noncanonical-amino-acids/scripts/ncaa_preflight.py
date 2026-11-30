"""ncaa_preflight.py - preflight checks for drMD runs containing non-canonical amino acids.

Usage:  uv run python .claude/skills/drmd-noncanonical-amino-acids/scripts/ncaa_preflight.py --config my_config.yaml
Import: from ncaa_preflight import check_ncaa_inputs, print_ncaa_report, write_tleap_protonation_input, scan_tleap_output
Written against drMD main @ 1bcde0c. Standard library + PyYAML only.
"""
import os
import re

CANONICAL_RESNAMES = ["ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL","ASH","GLH","HIP","HIE","HID","CYX","CYM","LYN","ACE","NME","NHE"]
CAP_RESNAMES = ["ACE","NME","NHE"]
WATER_ION_RESNAMES = ["HOH","WAT","TIP3","NA","Na+","CL","Cl-","K","K+","MG","CA","ZN","Zn2+","Mg2+"]


def read_amber_lib(libPath):
    """Parse an AMBER OFF (.lib) file -> dict(unit names, atom names, charge, head/tail connect indices)."""
    txt = open(libPath).read()
    out = {"units": [], "atoms": {}, "charge": {}, "connect": {}}
    m = re.search(r"!!index array str\s*\n((?:\s*\"[^\"]+\"\s*\n)+)", txt)
    if m:
        out["units"] = re.findall(r"\"([^\"]+)\"", m.group(1))
    for unit in out["units"]:
        block = re.search(r"!entry\." + re.escape(unit) + r"\.unit\.atoms table[^\n]*\n(.*?)(?=\n!)", txt, re.S)
        names, chg = [], 0.0
        if block:
            for line in block.group(1).splitlines():
                f = line.split()
                if len(f) >= 8:
                    names.append(f[0].strip("\""))
                    chg += float(f[-1])
        out["atoms"][unit] = names
        out["charge"][unit] = round(chg, 4)
        con = re.search(r"!entry\." + re.escape(unit) + r"\.unit\.connect array int\s*\n\s*(-?\d+)\s*\n\s*(-?\d+)", txt)
        out["connect"][unit] = (int(con.group(1)), int(con.group(2))) if con else (0, 0)
    return out


def read_pdb_residues(pdbPath):
    """Ordered residues from ATOM/HETATM records: list of dicts(chain, resid, resname, atoms)."""
    residues, key2idx = [], {}
    for line in open(pdbPath):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        resname = line[17:21].strip()
        chain = line[21].strip()
        resid = line[22:27].strip()
        key = (chain, resid, resname)
        if key not in key2idx:
            key2idx[key] = len(residues)
            residues.append({"chain": chain, "resid": resid, "resname": resname, "atoms": []})
        residues[key2idx[key]]["atoms"].append(line[12:16].strip())
    return residues


def is_hydrogen_name(atomName):
    n = atomName.lstrip("0123456789")
    return n.upper().startswith("H")


def drmd_ncaa_fixes(drmdSrc=None):
    """Which ncAA-path bug fixes are present in the drMD checkout (default: the repo this script lives in)."""
    if drmdSrc is None:
        drmdSrc = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", "src"))
    def has(rel, text):
        path = os.path.join(drmdSrc, rel)
        return os.path.isfile(path) and text in open(path, encoding="utf-8", errors="replace").read()
    return {"triage": has("Triage/drPdbTriage.py", "return p.exists(frcmod) and p.exists(mol2) and p.exists(lib)"),
            "fixer": has("UtilitiesCloset/drFixer.py", "if len(ncaaRefDfs) == 0:"),
            "found_src": os.path.isdir(drmdSrc)}


def check_ncaa_inputs(inputDir, ncaaNames, config=None, drmdSrc=None):
    """Preflight for drMD ncAA runs. Returns {'errors': [...], 'warnings': [...], 'info': [...]}.
    inputDir: drMD pathInfo.inputDir; ncaaNames: miscInfo.nonCanonicalResidueNames; config: optional batch config dict."""
    errors, warnings, info = [], [], []
    fixes = drmd_ncaa_fixes(drmdSrc)
    libs = {}
    for name in ncaaNames:
        if name in CANONICAL_RESNAMES:
            errors.append(f"{name}: is a canonical/AMBER residue name - choose a unique 3-letter code")
        missing = [ext for ext in ("mol2", "frcmod", "lib") if not os.path.isfile(os.path.join(inputDir, f"{name}.{ext}"))]
        if missing:
            errors.append(f"{name}: missing {', '.join(name + '.' + e for e in missing)} in inputDir "
                          "(drPrep silently skips an ncAA unless all three exist -> tleap then fails on an unknown residue)")
            continue
        lib = read_amber_lib(os.path.join(inputDir, f"{name}.lib"))
        if name not in lib["units"]:
            errors.append(f"{name}: {name}.lib defines unit(s) {lib['units']}, not '{name}' - tleap will not match the PDB residue")
            continue
        libs[name] = lib
        head, tail = lib["connect"][name]
        if head == 0 or tail == 0:
            warnings.append(f"{name}: lib head/tail connect = ({head}, {tail}); a 0 means tleap will NOT bond this residue to its "
                            "neighbour on that side (chain break). Fine for a capped/terminal unit, wrong for an in-chain residue - "
                            "set head/tail in tleap and saveoff a new lib")
        q = lib["charge"][name]
        if abs(q - round(q)) > 0.01:
            warnings.append(f"{name}: lib partial charges sum to {q:+.4f} (not an integer). Check this is intended by the "
                            "parameterisation scheme; tleap will report a non-integral system charge and addions cannot neutralise it")
        info.append(f"{name}: {len(lib['atoms'][name])} atoms in lib, net charge {lib['charge'][name]:+.3f}, connect={lib['connect'][name]}")

    pdbs = [f for f in sorted(os.listdir(inputDir)) if f.endswith(".pdb")]
    if not pdbs:
        errors.append("no .pdb files in inputDir")
    allHaveCA = {}
    for pdb in pdbs:
        res = read_pdb_residues(os.path.join(inputDir, pdb))
        canon = [r for r in res if r["resname"] in CANONICAL_RESNAMES]
        if canon and not any(is_hydrogen_name(a) for r in canon for a in r["atoms"]):
            warnings.append(f"{pdb}: canonical residues have no hydrogens -> drMD will run pdb2pqr on the whole chain, "
                            "which does not know the ncAA. Supply a fully protonated PDB (e.g. tleap + ncAA lib, savepdb)")
        found = set()
        chains = {}
        for r in res:
            chains.setdefault(r["chain"], []).append(r)
        for chain, rs in chains.items():
            polymer = [r for r in rs if r["resname"] in CANONICAL_RESNAMES or r["resname"] in ncaaNames]
            for i, r in enumerate(polymer):
                if r["resname"] not in ncaaNames:
                    continue
                found.add(r["resname"])
                tag = f"{pdb} {chain}:{r['resname']}{r['resid']}"
                allHaveCA.setdefault(r["resname"], True)
                if "CA" not in r["atoms"]:
                    allHaveCA[r["resname"]] = False
                if i == 0 or i == len(polymer) - 1:
                    warnings.append(f"{tag}: ncAA is a chain terminus with no ACE/NME cap - the lib describes an in-chain residue; "
                                    "cap the chain or provide terminal parameters")
                lib = libs.get(r["resname"])
                if lib:
                    libAtoms = set(lib["atoms"][r["resname"]])
                    extra = sorted(set(r["atoms"]) - libAtoms)
                    absent = sorted(libAtoms - set(r["atoms"]))
                    if extra:
                        errors.append(f"{tag}: atoms not in lib {extra} -> tleap 'does not have a type' error; rename to lib atom names")
                    if absent:
                        warnings.append(f"{tag}: {len(absent)} lib atoms absent (tleap will build them from the lib template): {absent[:8]}")
            unknown = [r for r in rs if r["resname"] not in CANONICAL_RESNAMES and r["resname"] not in ncaaNames
                       and r["resname"] not in WATER_ION_RESNAMES and {"N", "C", "O"} <= set(r["atoms"])]
            for r in unknown:
                warnings.append(f"{pdb} {chain}:{r['resname']}{r['resid']}: looks like an amino acid but is not in "
                                "nonCanonicalResidueNames -> drMD will treat it as a LIGAND (antechamber on a polymer residue)")
        for name in ncaaNames:
            if name not in found:
                info.append(f"{pdb}: listed ncAA {name} not present (harmless)")
    present = [n for n in allHaveCA]
    if present and all(allHaveCA[n] for n in present) and fixes["fixer"]:
        info.append(f"every ncAA present ({present}) has a CA atom: fine (the drFixer empty-concat bug is fixed in this checkout)")
    elif present and all(allHaveCA[n] for n in present):
        errors.append(f"every ncAA present ({present}) has a CA atom -> drFixer._account_for_no_CA_ncaas calls pd.concat([]) "
                      "and prep crashes with 'No objects to concatenate' (bug on main @1bcde0c; WE7/AIB). "
                      "Patch drFixer (return an empty DataFrame when the list is empty) before running")

    if config is not None:
        misc = config.get("miscInfo", {}) or {}
        if sorted(misc.get("nonCanonicalResidueNames", []) or []) != sorted(ncaaNames):
            errors.append("config miscInfo.nonCanonicalResidueNames does not match the ncAA list checked")
        if not misc.get("skipPdbTriage", False) and not fixes["triage"]:
            warnings.append("skipPdbTriage is False: drPdbTriage.look_for_ncaa_params never returns True (bug), so any ncAA with "
                            "N/CA/C/O is reported as missing parameters and drMD stops. Set skipPdbTriage: True and rely on this check")
        kws = []
        for step in config.get("simulationInfo", []) or []:
            for rst in step.get("restraintInfo", []) or []:
                kws.append(rst.get("selection", {}).get("keyword"))
        if "protein" in kws and "ligand" not in kws and "all" not in kws:
            warnings.append("restraints use keyword 'protein' only: drSelector 'protein'/'backbone' match canonical names, "
                            "so ncAAs are NOT restrained. Add a 'ligand' or custom RES_NAME selection for the ncAAs")
    return {"errors": errors, "warnings": warnings, "info": info}


def print_ncaa_report(result):
    for level, label in (("errors", "ERROR"), ("warnings", "WARNING"), ("info", "INFO")):
        for msg in result[level]:
            print(f"[{label}] {msg}")
    print(f"-> {len(result['errors'])} error(s), {len(result['warnings'])} warning(s)")


def write_tleap_protonation_input(inputPdb, ncaaNames, paramDir, outPdb, tleapIn="tleap_protonate.in", proteinForceField="ff19SB"):
    """Write a tleap script that adds missing atoms/hydrogens to an ncAA-containing PDB using the ncAA libs
    (generalises ExampleInputs/Worked_Example_7.../Input_prep/prep_ncaa_peptides.py). Run it in the drMD-tools env:
    tleap -f tleap_protonate.in > tleap_protonate.out. Canonical residues get tleap default protonation (HIE, charged
    ASP/GLU/LYS/ARG), not pH-dependent pdb2pqr states."""
    lines = [f"source leaprc.protein.{proteinForceField}", "source leaprc.gaff2", "source leaprc.water.tip3p",
             "loadamberparams frcmod.ions1lm_126_tip3p", "loadamberparams frcmod.ions234lm_126_tip3p"]
    for name in ncaaNames:
        base = os.path.abspath(os.path.join(paramDir, name))
        lines += [f"ncaa = loadmol2 {base}.mol2", f"loadamberparams {base}.frcmod", f"loadoff {base}.lib"]
    lines += [f"mol = loadpdb {os.path.abspath(inputPdb)}", "check mol", f"savepdb mol {os.path.abspath(outPdb)}", "quit"]
    with open(tleapIn, "w") as f:
        f.write("\n".join(lines) + "\n")
    return tleapIn


def scan_tleap_output(tleapOut):
    """Pull the lines that matter for ncAA runs out of a TLEAP.out / leap.log (drMD: <outputDir>/<pdbName>/00_prep/*/TLEAP.out)."""
    pats = ["Added missing heavy atom", "does not have a type", "Could not find", "FATAL", "Error", "charge",
            "gap", "Unknown residue", "Creating new UNIT", "Exiting LEaP"]
    hits = [l.rstrip() for l in open(tleapOut, errors="replace") if any(p.lower() in l.lower() for p in pats)]
    for l in hits:
        print(l)
    return hits


def main(argv=None):
    import argparse
    import yaml
    ap = argparse.ArgumentParser(description="Preflight check for drMD runs with non-canonical amino acids")
    ap.add_argument("--config", required=True, help="drMD batch config YAML")
    ap.add_argument("--input-dir", default=None, help="override pathInfo.inputDir")
    args = ap.parse_args(argv)
    cfg = yaml.safe_load(open(args.config))
    inputDir = args.input_dir or cfg["pathInfo"]["inputDir"]
    names = (cfg.get("miscInfo") or {}).get("nonCanonicalResidueNames") or []
    if not names:
        print("miscInfo.nonCanonicalResidueNames is empty - nothing to check")
        return 0
    result = check_ncaa_inputs(inputDir, names, cfg)
    print_ncaa_report(result)
    return 1 if result["errors"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
