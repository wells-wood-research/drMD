"""pdb_check.py - helper functions for the drmd-input-preparation agent skill (drMD main @ 1bcde0c).

Triage input PDBs the way drPdbTriage does, with fix suggestions; clean PDBs; predict ligandInfo.

Command line (from the drMD repo root):
    uv run python .claude/skills/drmd-input-preparation/scripts/pdb_check.py <function> key=value ...
    uv run python .claude/skills/drmd-input-preparation/scripts/pdb_check.py --help      # list functions and signatures
Python:
    import sys; sys.path.insert(0, ".claude/skills/drmd-input-preparation/scripts"); from pdb_check import *
"""
"""drMD input-preparation helpers (drMD main @ 1bcde0c).

Standalone re-implementation of drPdbTriage's nine checks plus extra input checks drMD does not do.
Parsing mimics pdbUtils 2024.0.2 pdb2df (blank chain -> "A", resname = cols 18-20, altloc and
insertion code ignored) so results match what drMD sees. No pdbUtils/OpenMM/AmberTools needed.
"""
import os
import pandas as pd
import numpy as np

AMINO_ACIDS = ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS",
               "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "ASH", "GLH", "HIP", "HIE",
               "HID", "CYX", "CYM", "LYN", "ACE", "NME", "NHE"]
SIDECHAIN_HEAVY = {"ALA": 1, "ARG": 7, "ASN": 4, "ASP": 4, "ASH": 4, "CYS": 2, "CYX": 2, "CYM": 2,
                   "GLN": 5, "GLU": 5, "GLH": 5, "GLY": 0, "HIS": 6, "HIP": 6, "HIE": 6, "HID": 6,
                   "ILE": 4, "LEU": 4, "LYS": 5, "LYN": 5, "MET": 4, "PHE": 7, "PRO": 3, "SER": 2,
                   "THR": 3, "TRP": 10, "TYR": 8, "VAL": 3, "ACE": 3, "NME": 2, "NHE": 1}
ION_NAMES = ["AG", "AL", "Ag", "BA", "BR", "Be", "CA", "CD", "CE", "CL", "CO", "CR", "CS", "CU", "CU1",
             "Ce", "Cl-", "Cr", "Dy", "EU", "EU3", "Er", "F", "FE", "FE2", "GD3", "H3O+", "HE+", "HG",
             "HZ+", "Hf", "IN", "IOD", "K", "K+", "LA", "LI", "LU", "MG", "MN", "NA", "NH4", "NI", "Na+",
             "Nd", "PB", "PD", "PR", "PT", "Pu", "RB", "Ra", "SM", "SR", "Sm", "Sn", "TB", "TL", "Th",
             "Tl", "Tm", "U4+", "V2+", "Y", "YB2", "ZN", "Zr"]
ORGANIC = ["C", "N", "H", "O", "S", "P", "F", "CL", "BR", "I", "SE", "B", "SI"]
FIXES = {
    "01_broken_protein_chains": "Model the missing residues (PDBFixer, MODELLER, AlphaFold) or split the chain at the gap into two chain IDs (cap with ACE/NME if the new termini should be neutral).",
    "02_residues_missing_atoms": "Rebuild missing side-chain atoms (PDBFixer findMissingAtoms/addMissingAtoms, or a predicted model). Rename H atoms that start with a digit (1HB -> HB1).",
    "03_residues_with_duplicate_atoms": "Keep one conformer: clean_pdb_for_drmd(in, out, altloc='A'), or PyMOL: remove not alt ''+A; alter all, alt=''.",
    "04_atoms_with_no_chain_id": "Give every atom a chain ID (pdbUtils maps blank chains to 'A', so drMD never fires this check).",
    "05_protein_chains_unique_chain_ids": "An OXT mid-chain means two chains share an ID: give each covalent chain its own chain ID.",
    "06_ligands_and_protein_sharing_chain_ids": "Move every non-amino-acid residue (ligands, ions, waters) to its own chain ID.",
    "07_organometallic_ligands": "Not supported: remove the residue or split metal (as an ion) from the organic part. Also fires when the ELEMENT column (77-78) is blank - fill it.",
    "08_non-canonical_amino_acids": "See skill drmd-noncanonical-amino-acids (needs NAME.mol2/.frcmod/.lib; triage bug -> skipPdbTriage: True).",
    "09_ions_with_incorrect_names": "Rename single-atom residues to an AMBER ion name (NA, CL, K, MG, ZN, CA...); remove crystallographic waters (HOH) first.",
}


def read_pdb_atoms(pdbFile):
    """Parse ATOM/HETATM records like pdbUtils.pdb2df, keeping raw altloc/icode/chain columns."""
    rows = []
    with open(pdbFile) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            line = line.rstrip("\n").ljust(80)
            resTxt = line[22:26].strip()
            try:
                resId = int(resTxt)
            except ValueError:
                resId = resTxt
            occ = line[54:60].strip()
            rows.append({"RECORD": line[0:6].strip(), "ATOM_NAME": line[12:16].strip(), "ALTLOC": line[16].strip(),
                         "RES_NAME": line[17:20].strip(), "COL21": line[20].strip(), "RAW_CHAIN": line[21].strip(),
                         "CHAIN_ID": line[21].strip() or "A", "RES_ID": resId, "ICODE": line[26].strip(),
                         "X": float(line[30:38]), "Y": float(line[38:46]), "Z": float(line[46:54]),
                         "OCCUPANCY": float(occ) if occ else np.nan, "ELEMENT": line[76:78].strip()})
    return pd.DataFrame(rows)


def element_from_atom_name(atomName):
    """drConfigWriter.detect_protons rule: 2 letters if any lowercase, else first character."""
    return atomName[:2] if any(c.islower() for c in atomName) else atomName[0]


def has_protons(df):
    return bool((df["ATOM_NAME"].apply(element_from_atom_name) == "H").any()) if len(df) else False


def consecutive_gaps(resIds):
    ids = sorted(r for r in resIds if isinstance(r, int))
    return [f"{a}->{b}" for a, b in zip(ids, ids[1:]) if b - a != 1]


def run_drmd_checks(df, inputDir, ncaaNames=None):
    """The nine drPdbTriage.check_* tests, with per-residue detail. Returns {disorder: [details]}."""
    ncaaNames = ncaaNames or []
    df = df[df["RES_NAME"] != "DUM"]
    out = {k: [] for k in FIXES}
    prot = df[df["RES_NAME"].isin(AMINO_ACIDS)]
    for ch, cdf in prot.groupby("CHAIN_ID", sort=False):
        gaps = consecutive_gaps(cdf["RES_ID"].unique().tolist())
        if gaps:
            out["01_broken_protein_chains"].append(f"chain {ch}: numbering gaps {gaps[:6]}")
        last = cdf["RES_ID"].tolist()[-1]
        mids = cdf[(cdf["ATOM_NAME"] == "OXT") & (cdf["RES_ID"] != last)]["RES_ID"].unique().tolist()
        if mids:
            out["05_protein_chains_unique_chain_ids"].append(f"chain {ch}: OXT on non-terminal residues {mids}")
        for rid, rdf in cdf.groupby("RES_ID", sort=False):
            rn = rdf["RES_NAME"].iloc[0]
            sc = set(a for a in rdf["ATOM_NAME"] if not a.startswith("H") and a not in ("N", "C", "O", "CA", "OXT"))
            if rn in SIDECHAIN_HEAVY and len(sc) != SIDECHAIN_HEAVY[rn]:
                out["02_residues_missing_atoms"].append(f"{ch}:{rn}{rid} has {len(sc)} side-chain heavy atoms, expects {SIDECHAIN_HEAVY[rn]} {sorted(sc)}")
    for ch, cdf in df.groupby("CHAIN_ID", sort=False):
        isAA = cdf["RES_NAME"].isin(AMINO_ACIDS)
        if isAA.any() and (~isAA).any():
            out["06_ligands_and_protein_sharing_chain_ids"].append(f"chain {ch}: protein + {sorted(cdf[~isAA]['RES_NAME'].unique())}")
        firstSingleChecked = False
        for rid, rdf in cdf.groupby("RES_ID"):
            rn = rdf["RES_NAME"].iloc[0]
            dup = rdf["ATOM_NAME"][rdf["ATOM_NAME"].duplicated()].unique().tolist()
            if rn in AMINO_ACIDS and dup:
                out["03_residues_with_duplicate_atoms"].append(f"{ch}:{rn}{rid} duplicated {dup}")
            if len(rdf) == 1:
                if not firstSingleChecked and rn not in ION_NAMES:   # drMD only tests the first single-atom residue per chain
                    out["09_ions_with_incorrect_names"].append(f"{ch}:{rn}{rid}")
                firstSingleChecked = True
                continue
            if rn not in AMINO_ACIDS:
                bad = sorted(set(e for e in rdf["ELEMENT"] if e.upper() not in ORGANIC))
                if bad:
                    out["07_organometallic_ligands"].append(f"{ch}:{rn}{rid} elements {bad}")
                if rn != "HOH" and {"N", "CA", "C", "O"}.issubset(set(rdf["ATOM_NAME"])):
                    have = all(os.path.exists(os.path.join(inputDir, f"{rn}.{x}")) for x in ("mol2", "frcmod", "lib"))
                    out["08_non-canonical_amino_acids"].append(f"{ch}:{rn}{rid} params {'present (still flagged: look_for_ncaa_params bug)' if have else 'MISSING'}")
    return out


def predict_ligand_info(df, inputDir, ncaaNames=None):
    """Mimic drConfigWriter.make_ligandInfo (charge from mol2 only; propka is not run here)."""
    ncaaNames = ncaaNames or []
    lig = df[~df["RES_NAME"].isin(AMINO_ACIDS) & ~df["ATOM_NAME"].isin(ION_NAMES)
             & ~df["RES_NAME"].isin(ncaaNames) & (df["RES_NAME"] != "DUM")]
    info = []
    for name in lig["RES_NAME"].unique().tolist():
        ldf = lig[lig["RES_NAME"] == name]
        mol2 = os.path.join(inputDir, f"{name}.mol2")
        entry = {"ligandName": name, "protons": has_protons(ldf), "mol2": os.path.isfile(mol2),
                 "frcmod": os.path.isfile(os.path.join(inputDir, f"{name}.frcmod")),
                 "copies": int(ldf[["CHAIN_ID", "RES_ID"]].drop_duplicates().shape[0]),
                 "charge": "propka3 @ pH 7.4 at run time"}
        if entry["mol2"]:
            entry["charge"] = mol2_net_charge(mol2)
        info.append(entry)
    return info


def mol2_net_charge(mol2File):
    """Net charge as drConfigWriter.extract_charge_from_mol2 computes it; flags its IndexError case."""
    charges, reading = [], False
    for line in open(mol2File):
        if line.startswith("@<TRIPOS>ATOM"):
            reading = True
            continue
        if reading and line.startswith("@<TRIPOS>"):
            break
        f = line.split()
        if reading and len(f) >= 7:
            if len(f) < 9:
                return "ERROR: atom line has <9 columns -> drMD IndexError in extract_charge_from_mol2"
            charges.append(float(f[8]))
    return int(round(sum(charges)))


def extra_checks(df, pdbFile, ncaaNames=None):
    """Problems drPdbTriage does not test but that break or silently change drMD prep."""
    ncaaNames = ncaaNames or []
    w = []
    alts = sorted(set(df["ALTLOC"]) - {""})
    if alts:
        w.append(f"altloc column used {alts} on {int((df['ALTLOC'] != '').sum())} atoms (ignored by pdbUtils; >1 altloc -> duplicate atoms)")
    if (df["ICODE"] != "").any():
        w.append(f"insertion codes on {df[df['ICODE'] != ''][['CHAIN_ID','RES_ID']].drop_duplicates().shape[0]} residues: pdbUtils merges them into one RES_ID -> renumber")
    if (df["COL21"] != "").any():
        w.append("4-character residue names: pdbUtils reads columns 18-20 only")
    if (df["RAW_CHAIN"] == "").any():
        w.append("blank chain IDs: pdbUtils reads them as chain 'A'")
    if (df["ELEMENT"] == "").any():
        w.append(f"{int((df['ELEMENT'] == '').sum())} atoms lack an ELEMENT column: ligand residues will be flagged organometallic (check 07)")
    if df["OCCUPANCY"].isna().any():
        w.append("blank occupancy column: pdbUtils.pdb2df raises ValueError")
    nW = df[df["RES_NAME"].isin(["HOH", "WAT"])][["CHAIN_ID", "RES_ID"]].drop_duplicates().shape[0]
    if nW:
        w.append(f"{nW} waters: make_ligandInfo treats HOH as a ligand (obabel/antechamber) -> remove them")
    if " " in os.path.abspath(pdbFile):
        w.append("path contains spaces: drPrep.run_with_log splits commands on whitespace (obabel/antechamber/tleap break)")
    prot = df[df["RES_NAME"].isin(AMINO_ACIDS)]
    poly = df[df["RES_NAME"].isin(AMINO_ACIDS + ncaaNames)]
    perRes = prot.groupby(["CHAIN_ID", "RES_ID"])["ATOM_NAME"].apply(lambda s: has_protons(pd.DataFrame({"ATOM_NAME": s})))
    if perRes.any() and not perRes.all():
        w.append(f"only {int(perRes.sum())}/{len(perRes)} protein residues have H: drMD skips pdb2pqr for the whole protein (tleap fills missing H)")
    if prot["ATOM_NAME"].isin(["OT1", "OT2"]).any():
        w.append("CHARMM terminal oxygens OT1/OT2: check 02 counts them as side-chain atoms -> rename to O/OXT")
    if prot["ATOM_NAME"].str.match(r"^\d").any():
        w.append("H names starting with a digit (1HB): counted as heavy atoms by check 02 and missed by detect_protons")
    bb = poly.set_index(["CHAIN_ID", "RES_ID", "ATOM_NAME"])[["X", "Y", "Z"]]
    bb = bb[~bb.index.duplicated()]
    for ch, cdf in poly.groupby("CHAIN_ID", sort=False):
        rids = cdf["RES_ID"].drop_duplicates().tolist()
        for a, b in zip(rids, rids[1:]):
            if isinstance(a, int) and b == a + 1 and (ch, a, "C") in bb.index and (ch, b, "N") in bb.index:
                d = float(np.linalg.norm(bb.loc[(ch, a, "C")].values - bb.loc[(ch, b, "N")].values))
                if d > 2.0:
                    w.append(f"chain {ch}: C({a})-N({b}) = {d:.1f} A despite consecutive numbering (hidden break; tleap bonds them)")
    sg = df[df["RES_NAME"].isin(["CYS", "CYX"]) & (df["ATOM_NAME"] == "SG")]
    xyz = sg[["X", "Y", "Z"]].values
    pairs = [(i, j) for i in range(len(sg)) for j in range(i + 1, len(sg)) if np.linalg.norm(xyz[i] - xyz[j]) < 3.0]
    lab = (sg["CHAIN_ID"] + ":" + sg["RES_ID"].astype(str)).tolist()
    if pairs:
        w.append("disulphides drMD will bond (SG-SG < 3.0 A, renamed CYX): " + ", ".join(f"{lab[i]}-{lab[j]}" for i, j in pairs))
    his = prot[prot["RES_NAME"].isin(["HIS", "HID", "HIE", "HIP"])]
    if len(his) and has_protons(prot):
        names = his.groupby(["CHAIN_ID", "RES_ID"])["ATOM_NAME"].apply(set)
        noRingH = [f"{c}:{r}" for (c, r), s in names.items() if not ({"HD1", "HE2"} & s)]
        if noRingH:
            w.append(f"pre-protonated HIS without HD1/HE2 keep their input name (sort_out_histidine_names): {noRingH[:8]}")
    return w


def triage_pdb(pdbFile, ncaaNames=None):
    """Full preflight for one PDB: drMD checks, extra checks, predicted proteinInfo/ligandInfo."""
    df = read_pdb_atoms(pdbFile)
    inputDir = os.path.dirname(os.path.abspath(pdbFile))
    prot = df[df["RES_NAME"].isin(AMINO_ACIDS) | df["ATOM_NAME"].str.upper().isin(ION_NAMES)]
    return {"pdb": pdbFile, "runName": os.path.splitext(os.path.basename(pdbFile))[0], "nAtoms": len(df),
            "drmd_checks": run_drmd_checks(df, inputDir, ncaaNames), "extra": extra_checks(df, pdbFile, ncaaNames),
            "proteinProtons": has_protons(prot), "ligandInfo": predict_ligand_info(df, inputDir, ncaaNames)}


def print_triage_report(res, showFixes=True):
    failed = {k: v for k, v in res["drmd_checks"].items() if v}
    print(f"== {res['runName']}  ({res['nAtoms']} atoms)  drMD triage: {'FAIL ' + str(sorted(failed)) if failed else 'pass'}")
    for k, v in failed.items():
        print(f"  [{k}] {len(v)} hit(s): " + "; ".join(v[:4]) + (" ..." if len(v) > 4 else ""))
        if showFixes:
            print(f"      fix: {FIXES[k]}")
    for w in res["extra"]:
        print(f"  WARN {w}")
    route = "pre-protonated -> pdb2pqr skipped, miscInfo.pH ignored" if res["proteinProtons"] else "no H -> pdb2pqr/propka at miscInfo.pH"
    print(f"  protonation: {route}")
    for L in res["ligandInfo"]:
        print(f"  ligand {L}" + ("  <-- >1 copy: drFixer.reset_chain_residues_ligands raises ValueError" if L["copies"] > 1 else ""))


def triage_input_dir(inputDir, ncaaNames=None, quiet=False):
    """Triage every *.pdb drMD would run (os.listdir + endswith('.pdb'), case-sensitive)."""
    files = sorted(os.listdir(inputDir))
    ignored = [f for f in files if f.lower().endswith((".pdb", ".ent")) and not f.endswith(".pdb")]
    results = [triage_pdb(os.path.join(inputDir, f), ncaaNames) for f in files if f.endswith(".pdb")]
    if not quiet:
        print(f"{len(results)} runs in {inputDir}: {[r['runName'] for r in results]}")
        if ignored:
            print(f"  ignored by drMD (extension case): {ignored}")
        for r in results:
            print_triage_report(r)
    return results


def clean_pdb_for_drmd(inPdb, outPdb, altloc="A", dropWater=True, dropHydrogens=False):
    """Write a drMD-friendly copy: one altloc, no waters/ANISOU, OT1/OT2 -> O/OXT, element and occupancy filled."""
    kept = []
    for line in open(inPdb):
        if line.startswith(("ATOM", "HETATM")):
            line = line.rstrip("\n").ljust(80)
            if line[16] not in (" ", altloc) or (dropWater and line[17:20].strip() in ("HOH", "WAT")):
                continue
            name = line[12:16].strip()
            if name in ("OT1", "OT2"):   # CHARMM termini -> AMBER O/OXT (drPrep only does this after triage)
                line = line[:12] + (" O  " if name == "OT1" else " OXT") + line[16:]
            ele = line[76:78].strip() or element_from_atom_name(name.lstrip("0123456789")).upper()
            if dropHydrogens and ele.upper() in ("H", "D"):
                continue
            occ = line[54:60] if line[54:60].strip() else "  1.00"
            kept.append(line[:16] + " " + line[17:54] + occ + line[60:76] + ele.rjust(2) + line[78:80])
        elif line.startswith(("TER", "END")):
            kept.append(line.rstrip("\n"))
    with open(outPdb, "w") as fh:
        fh.write("\n".join(kept) + "\n")
    return outPdb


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
