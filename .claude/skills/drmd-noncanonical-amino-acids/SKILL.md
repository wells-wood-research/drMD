---
name: drmd-noncanonical-amino-acids
description: "Set up and run drMD (OpenMM/AMBER MD from github.com/wells-wood-research/drMD) on proteins or peptides containing non-canonical amino acids (ncAAs) - e.g. AIB, GFP chromophore CRO, photocaged tyrosine, any residue needing its own mol2/frcmod/lib. Covers what parameter files drMD needs, preparing/protonating the PDB, the miscInfo.nonCanonicalResidueNames config key, restraints that actually cover ncAAs, a preflight checker, verifying the tleap build, and known drMD bugs on the ncAA path. Use whenever a drMD run involves a modified, unnatural, non-standard or drFrankenstein-parameterised residue, or a drMD prep fails on an unknown residue, 'does not have a type', 'No objects to concatenate', or pdbTriage reports non-canonical amino acids."
---

# drMD with non-canonical amino acids

drMD treats an ncAA as a polymer residue whose AMBER parameters you supply. There is one config key,
three files per residue, and a few places in the code where an ncAA is handled differently
from a canonical residue. Most failures come from a mismatch between the PDB, the parameter files and
the config, and they surface late (inside tleap or drFixer), so check them before starting a run.

Helpers in [`scripts/ncaa_preflight.py`](scripts/ncaa_preflight.py): `check_ncaa_inputs`, `print_ncaa_report`,
`write_tleap_protonation_input`, `scan_tleap_output`, `read_amber_lib`, `read_pdb_residues`.
Run them from the drMD repo root, either as a command (`uv run python .claude/skills/drmd-noncanonical-amino-acids/scripts/ncaa_preflight.py --config my_config.yaml`, exit code 1 on errors) or by import (`sys.path.insert(0, ".claude/skills/drmd-noncanonical-amino-acids/scripts")`, then `from ncaa_preflight import ...`).

## How drMD handles ncAAs (main @ 1bcde0c)

| Stage | Code | What happens to an ncAA |
|---|---|---|
| Config | `miscInfo.nonCanonicalResidueNames: [AIB, ...]` | Passed through unvalidated (no type or name check). |
| PDB triage | `drPdbTriage.check_for_non_canonical_amino_acids` | Any non-canonical residue with N, CA, C and O is flagged. With the parameter files present it passes; on main @ 1bcde0c a bug (below) flags it anyway and drMD exits. |
| Per-run config | `drConfigWriter.make_ligandInfo` | Listed ncAAs are excluded from ligand detection. **An unlisted ncAA becomes a "ligand"** and goes through antechamber, which fails. |
| Protonation | `drPrep.prepare_protein_structure` | If the canonical residues already have H atoms (`proteinInfo.protons`), pdb2pqr is skipped. Otherwise pdb2pqr runs on the whole chain and does not know the ncAA. |
| Parameters | `drPrep.get_non_cannonical_amino_acid_data` | Looks for `<inputDir>/<NAME>.mol2`, `<NAME>.frcmod` and `<NAME>.lib`. **All three must exist**; otherwise the residue is silently skipped and tleap fails on an unknown residue. |
| tleap | `drPrep.make_amber_params` | Loads ff19SB (ff14SB/ff19SB for membranes) + gaff2 + TIP3P + ions, then `loadmol2`, `loadamberparams` and `loadoff` for each ncAA, then `loadpdb`. The **lib unit** is the template that is matched to the PDB residue name. |
| Renumbering | `drFixer.reset_chain_residues_protein` | Uses CA atoms; for ncAAs without CA it uses the residue's first atom. On main @ 1bcde0c this **crashes if every ncAA present has a CA** (bug below). |
| Selections | `drSelector` | `protein` and `backbone` match canonical names only, so they exclude ncAAs. `ligand` includes ncAAs. |
| Membrane | `drMembrane.prepare_membrane_inputs` | Copies `.mol2/.frcmod/.lib/.prepi` into the cleaned input dir. ncAA + membrane is untested. |

## Workflow

### 1. Get parameters (three files per residue)

Use drFrankenstein (github.com/wells-wood-research/drFrankenstein; the ncAA parameterisation pipeline
that drMD's ROADMAP points to). Whatever tool you use, the files must satisfy these requirements:

- File names `<NAME>.mol2`, `<NAME>.frcmod` and `<NAME>.lib` in `pathInfo.inputDir` (case-sensitive on Linux). NAME is the residue name used in the PDB, it must not be a canonical/AMBER name, and it should be 3 characters.
- The lib defines a unit called exactly NAME (`!!index array str` lists it).
- **Head/tail**: an in-chain residue needs `unit.connect` = (backbone N index, backbone C index), e.g. AIB `(1, 3)`. `(0, 0)` means tleap will not bond the residue to its neighbours. (WE8's `CRO.lib` ships with `(0, 0)`; confirm the chromophore is bonded before using that example as a template, see step 5.) Fix by `set NAME head NAME.1.N`, `set NAME tail NAME.1.C`, `saveoff NAME NAME.lib` in tleap.
- Atom names in the lib must equal the atom names in the PDB residue. Extra PDB atoms cause tleap errors; missing ones are built from the lib template coordinates.
- Atom types: residue-internal GAFF2 types are fine (drMD always sources gaff2). The frcmod must also contain the cross-terms to the neighbouring protein atom types (`C -ns`, `N -c`, `CX-N`, ...), derived for the protein force field drMD will load (ff19SB normally; `membraneInfo.proteinForceField` for membranes, ff14SB by default).
- Partial charges: the checker warns if a unit's charges do not sum to an integer. The shipped AIB/CRO/PCY libs sum to −0.049/−0.093/−0.051. Confirm with the parameterisation scheme whether this is intended before relying on electrostatics.

### 2. Prepare the PDB

1. Rename the target residues to NAME and rename their atoms to the lib atom names. Delete side-chain atoms you cannot place sensibly; tleap rebuilds them from the lib (WE7 deletes the AIB side chain, WE8 gives PCY37 only its tyrosine atoms and tleap builds the 24-atom cage).
2. Do not leave an ncAA as an uncapped chain terminus: the lib describes an in-chain residue. Cap with ACE/NME (WE7 ends `...AIB9-NME`).
3. Protonate the **whole** model before drMD sees it, so that drMD skips pdb2pqr:
   ```python
   write_tleap_protonation_input("model_renamed.pdb", ["AIB"], paramDir="inputs", outPdb="inputs/model.pdb")
   # then, in the drMD-tools env:  tleap -f tleap_protonate.in > tleap_protonate.out
   scan_tleap_output("tleap_protonate.out")   # expect 'Added missing heavy atom' lines and Errors = 0
   ```
   Trade-off: canonical residues get tleap default protonation states (HIE, charged ASP/GLU/LYS/ARG), not pH-dependent ones. If specific states matter, rename those residues (HID/HIP/ASH/GLH/LYN) before running tleap. `miscInfo.pH` has no effect once the input has hydrogens.
4. Keep only the final PDB (plus the parameter files) in `inputDir`. drMD runs every `.pdb` file in that directory.

### 3. Config

```yaml
miscInfo:
  pH: 7.4
  skipPdbTriage: False           # set True only on main @ 1bcde0c (triage bug, see Known bugs)
  nonCanonicalResidueNames: [AIB]
  firstAidMaxRetries: 10         # WE7/WE8 use 0; keep firstAid on for new ncAA systems
restraintsForEquil: &eqRestraints
  - restraintType: position
    parameters: {k: 1000}
    selection: {keyword: protein}  # canonical residues only
  - restraintType: position
    parameters: {k: 1000}
    selection: {keyword: ligand}   # catches the ncAAs (and any real ligand)
  # or target ncAAs explicitly:
  # selection: {keyword: custom, customSelection: [{CHAIN_ID: _, RES_NAME: AIB, RES_ID: _, ATOM_NAME: _}]}
```
Always start `simulationInfo` with an EM step. It is essential when tleap has built atoms from the template, because those coordinates can clash. Then use the normal restrained NVT → NPT → slow-timestep (0.5 fs) → production protocol (WE7 config). For a first test, cut durations to tens of ps on CPU.

`trajectorySelections` and any RMSD or clustering selection with `backbone`/`protein` also skip ncAAs. Add a custom RES_NAME selection if those residues must be included in the outputs.

### 4. Preflight (run this before every new system)

```python
import yaml
cfg = yaml.safe_load(open("my_config.yaml"))
res = check_ncaa_inputs(cfg["pathInfo"]["inputDir"], cfg["miscInfo"]["nonCanonicalResidueNames"], cfg)
print_ncaa_report(res)
```
It checks file presence, lib unit name, head/tail, integer charge, PDB-vs-lib atom names, hydrogens on canonical residues, uncapped terminal ncAAs, amino-acid-like residues missing from the list (these would become ligands), the drFixer crash condition and `skipPdbTriage` (both only on checkouts without the fixes; it reads the drMD source to tell), and restraint coverage. Fix every ERROR. Read every WARNING and either fix it or state why it is acceptable.

### 5. Run and verify

Run with `uv run python src/drMD.py --config my_config.yaml` from the drMD repo. drMD can exit 0 even when a run failed, so judge success from the files it wrote:

- `<outputDir>/<pdbName>/00_prep/PROT/` (or `WHOLE/` when ions are present) must contain `<pdbName>.prmtop`, `.inpcrd` and `TLEAP.out`. Run `scan_tleap_output(".../TLEAP.out")`: `Exiting LEaP: Errors = 0`, no "does not have a type", and no "Unknown residue".
- Check bonding of each ncAA to its neighbours. In the prmtop (ParmEd: `parmed.load_file(prmtop)`), the ncAA's N must be bonded to the previous residue's C, and its C to the next residue's N. A missing bond means head/tail is wrong (step 1).
- Each step dir has `<stepName>.xml` when complete. Logs are in `<outputDir>/00_drMD_logs/`.

## Known bugs on the ncAA path (main @ 1bcde0c)

Items marked **Fixed** are fixed on the `agent_skills` branch (and in drMD versions that include it); they still apply to main @ 1bcde0c and older checkouts.

Patching the user's drMD checkout changes their code, so propose these fixes and apply them only when asked.

1. **Fixed.** `drPdbTriage.look_for_ncaa_params` has the bare statements `True` / `False` instead of returning them, so it always returns None. As a result, every ncAA with N/CA/C/O is reported as lacking parameters and drMD calls `exit(1)`. Workaround: `skipPdbTriage: True`. Fix: `return p.exists(frcmod) and p.exists(mol2) and p.exists(lib)`.
2. **Fixed.** `drFixer._account_for_no_CA_ncaas` returns `pd.concat(ncaaRefDfs)` without guarding the empty case. When every ncAA present has a CA atom (AIB, most side-chain-modified residues), the list is empty and prep raises `ValueError: No objects to concatenate` after tleap has succeeded. Worked Example 7 fails this way. Fix: `return pd.concat(ncaaRefDfs) if ncaaRefDfs else pdbDf.iloc[0:0]`.
3. `make_amber_params` assigns every ncAA mol2 to the same tleap variable (`ncaa = loadmol2 ...`). This is harmless because residue matching uses the lib unit names, but it means the lib, not the mol2, decides atom types and charges.

## Reference: the worked examples

- **WE7** (`ExampleInputs/Worked_Example_7_Non_Canonical_Amino_Acids`): a nonapeptide with AIB at positions 3, 6 and 9, capped with NME. `Input_prep/prep_ncaa_peptides.py` shows the rename → strip side chain → tleap-protonate route. Hits bug 2.
- **WE8** (`ExampleInputs/Worked_Example_8_More_Non_Canonical_Amino_Acids`): GFP (CRO63 chromophore, chain A, no CA atom) + nanobody with photocaged Tyr (PCY37, chain B). EM only. The CRO lib has head/tail (0, 0), so verify bonding before extending to MD.
