---
name: drmd-input-preparation
description: "Prepare input PDB files for drMD (OpenMM/AMBER MD from github.com/wells-wood-research/drMD): proteins, protein-ligand complexes, ions, and batches of structures or replicates. Covers what drPdbTriage checks and how to fix each failure (broken chains, missing side chains, altlocs/duplicate atoms, chain IDs, organometallics, ion names), protonation (pdb2pqr/propka at miscInfo.pH vs a pre-protonated input, histidine names, CYX disulphides), ligands (auto-generated ligandInfo, mol2/frcmod files, obabel/antechamber/parmchk2, naming rules), and how file names become run names. Includes a standalone triage/preflight checker and a PDB cleaner. Use whenever someone is getting a PDB ready for drMD, drMD prints 'drMD has found problems with your PDB files', prep fails in obabel/antechamber/tleap/drFixer, or a ligand, water, ion or chain ID is involved."
---

# Preparing input structures for drMD

drMD runs one simulation per `.pdb` file in `pathInfo.inputDir`, and it decides almost everything about a
run (protonation route, which residues are ligands, ligand charges) by inspecting that file. There is no
per-file config. Most prep failures are input problems that only show up deep inside obabel, antechamber,
tleap or drFixer, so triage every PDB before launching. Verified statically against drMD main @ 1bcde0c;
drMD/AmberTools were not run for this skill.

Helpers in [`scripts/pdb_check.py`](scripts/pdb_check.py): `triage_input_dir`, `triage_pdb`, `print_triage_report`,
`clean_pdb_for_drmd`, `predict_ligand_info`, `mol2_net_charge`, `read_pdb_atoms`. They need only
pandas/numpy and parse PDBs the way pdbUtils 2024.0.2 (`pdb2df`, pinned in uv.lock) does.
Run them from the drMD repo root, either as a command (`uv run python .claude/skills/drmd-input-preparation/scripts/pdb_check.py <function> key=value ...`; `--help` lists the functions) or by import (`sys.path.insert(0, ".claude/skills/drmd-input-preparation/scripts")`, then `from pdb_check import ...`).

## How drMD reads an input PDB (main @ 1bcde0c)

| Stage | Code | What happens |
|---|---|---|
| Run list | `drMD.run_serial` / `run_parallel` | Every file in `inputDir` ending exactly `.pdb` (case-sensitive) is a run. The run name and output dir `<outputDir>/<stem>/` come from the file stem. |
| Parsing | `pdbUtils.pdb2df` | Residue name = columns 18-20, **blank chain becomes `A`**, altloc (col 17) and insertion code (col 27) are dropped. A blank occupancy column raises `ValueError`. |
| Triage | `drPdbTriage.pdb_triage` | 9 `check_*` functions over all PDBs; any hit makes `drSplash.print_pdb_error` print the rules and `exit(1)`. Skipped with `miscInfo.skipPdbTriage: True`. |
| Per-run config | `drConfigWriter.make_per_protein_config` | Writes `<outputDir>/00_configs/<stem>_config.yaml` with `proteinInfo.protons` (`detect_protons`) and an auto-built `ligandInfo` (`make_ligandInfo`). |
| Split | `drPrep.split_input_pdb` | Each ligand residue name goes to `00_prep/<LIG>/<LIG>.pdb`; residues whose RES_NAME is an ion name go to `00_prep/IONS/IONS.pdb`; the rest goes to `00_prep/PROT/PROT.pdb`. |
| Protonation | `drPrep.prepare_protein_structure` | `protons: True` → keep H, rename OT1/OT2 → O/OXT, set HIS names from H atoms. Otherwise `pdb2pqr --ffout AMBER --titration-state-method propka --keep-chain --with-ph <miscInfo.pH>`. |
| Ligand params | `drPrep.prepare_ligand_parameters` | `obabel -h` if the ligand has no H → unique atom names → mol2 (user file, cached, or `antechamber -c bcc -nc <charge>`) → frcmod (user file, cached, or `parmchk2`). |
| Disulphides | `drPrep.detect_disulphides` | CYS/CYX SG–SG < 3.0 Å → residues renumbered, renamed CYX, HG removed, `bond mol.i.SG mol.j.SG` in TLEAP.in. |
| tleap | `drPrep.make_amber_params` | ff19SB + gaff2 + TIP3P + Li/Merz 12-6 ion frcmods; `solvatebox`/`solvateoct` with `boxSize`; neutralise with Na+/Cl-. |
| Renumbering | `drFixer.reset_chains_residues` | Restores input chain IDs and residue numbers on the solvated PDB. |

## Workflow

### 1. Lay out the input directory

- One structure per file. Replicates of the same structure are separate files (`prot_1.pdb`, `prot_2.pdb`, ...): each becomes its own run dir. drMD has no replicate key.
- Put only the PDBs you want simulated in `inputDir`. Intermediate files (e.g. `*_protonated.pdb`) also become runs. `.PDB` and `.ent` files are ignored silently.
- Ligand / ncAA parameter files (`<RESNAME>.mol2`, `.frcmod`, `.lib`) go in the same directory (`make_ligandInfo` uses the PDB's own directory).
- Avoid spaces in `inputDir`/`outputDir` paths: `drPrep.run_with_log` splits string commands on whitespace, so obabel, antechamber, parmchk2, propka3 and tleap get broken arguments (pdb2pqr is passed as a list and is safe). Synced cloud folders (e.g. OneDrive) and Windows profile paths often contain spaces.

### 2. Triage

```python
res = triage_input_dir("inputs", ncaaNames=None)   # same file list as drMD; prints a report per PDB
r = triage_pdb("inputs/prot.pdb"); print_triage_report(r)
```
The report reproduces the nine drPdbTriage checks with residue-level detail (drMD only prints file names),
then WARN lines for problems drMD does not check, the protonation route drMD will take, and the
`ligandInfo` it will auto-generate. Fix every drMD FAIL (or deliberately set `skipPdbTriage: True`, see
false positives) and read every WARN.

| # | drPdbTriage check | Fires when | Fix |
|---|---|---|---|
| 01 | `check_for_broken_chains` | A gap in residue numbering within a chain (amino-acid residues only). | Model the missing loop (PDBFixer, MODELLER, AlphaFold), or split the chain at the gap into two chain IDs and decide whether the new termini should be charged or capped (ACE/NME). Without TER/chain change, tleap would bond across the gap. |
| 02 | `check_for_missing_sidechains` | Number of unique non-H, non-backbone atom names ≠ table in `drListInitiator.get_residue_heavy_atom_counts`. | Rebuild missing atoms (PDBFixer `addMissingAtoms`). Extra atoms also fail: rename OT1/OT2 → O/OXT and H names that start with a digit (`1HB` → `HB1`). |
| 03 | `check_for_duplicate_atoms` | Repeated atom name in an amino-acid residue: alternate conformers or merged insertion-code residues. | `clean_pdb_for_drmd(in, out, altloc="A")`; renumber insertion-code residues. |
| 04 | `check_for_missing_chain_ids` | Never in practice: pdb2df already turned blank chains into `A`. | Give everything an explicit chain anyway. Blank-chain waters/ions/ligands otherwise join chain A and trip check 06. |
| 05 | `check_for_termini_in_chain_middles` | OXT on a residue that is not the chain's last row. | Two covalent chains share an ID: give each its own. |
| 06 | `check_for_shared_chains` | A chain contains amino acids **and** any other residue (ligand, ion, water, ncAA). | Put each ligand / ion group on its own chain ID. |
| 07 | `check_for_organometallic_ligand` | A multi-atom non-amino-acid residue has an element outside C N H O S P F Cl Br I Se B Si. **Also fires for a blank ELEMENT column.** | Organometallics are unsupported (antechamber/GAFF2 cannot type metals). Remove the residue, or keep the metal as a separate single-atom ion and the organic part as a ligand. Fill blank element columns (`clean_pdb_for_drmd` does). |
| 08 | `check_for_non_canonical_amino_acids` | A non-canonical residue with N, CA, C, O. Always fires (bug 1). | See **drmd-noncanonical-amino-acids**. |
| 09 | `check_for_ions_with_incorrect_names` | The first single-atom residue (lowest RES_ID) in a chain is not in `get_ion_residue_names`. | Use AMBER ion names (NA, CL, K, MG, ZN, CA, ...; residue and atom name). Remove crystallographic waters: a water O is a single-atom residue. |

**False positives that need `skipPdbTriage: True`** (after you have checked the structure some other way):
capped peptides (ACE has one non-backbone heavy atom, CH3, but the table expects 3; NME has 0 vs 2; WE5 sets
`skipPdbTriage: True` for this reason), any ncAA (checks 01 and 06; on main @ 1bcde0c also check 08), and missing ELEMENT columns on ncAAs
(check 07).

### 3. Clean the structure

`clean_pdb_for_drmd(inPdb, outPdb, altloc="A", dropWater=True, dropHydrogens=False)` keeps one conformer
and blanks the altloc column, drops HOH/WAT and ANISOU records, renames OT1/OT2, fills ELEMENT
(from the atom name) and blank occupancies. It does **not** model gaps or missing atoms, rename ions,
or reassign chains. Do those yourself and re-run triage.

- **Waters**: remove all crystallographic waters. drMD never strips them (only the membrane path does): `make_ligandInfo` turns `HOH` into a "ligand" (propka/obabel/antechamber on water). With more than one water, `drFixer.reset_chain_residues_ligands` raises `Cannot map ligand HOH unambiguously`. tleap re-solvates anyway.
- **Missing residues/atoms**: the 6eqe worked examples are complete crystal chains. For your own structures prefer a complete model over truncated termini. Missing hydrogens are fine.
- **Membrane proteins** (OPM/PPM files, DUM atoms, orientation): see **drmd-membrane**.

### 4. Protonation: choose one route per file

`make_proteinInfo` sets `protons: True` if **any** atom of an amino-acid or ion residue looks like
hydrogen (`detect_protons`: first character `H`, or first two characters if the name has lowercase).

- **No H in the protein** (crystal structures): pdb2pqr + propka at `miscInfo.pH` (default 7). Ligands, ions and ncAAs are split out first. Check `00_prep/PROT/PROT_protonated.pdb` for the HIS/ASP/GLU/LYS states assigned.
- **Pre-protonated** (from H++, PDB2PQR, PROPKA, Reduce, MOE, tleap, ...): pdb2pqr is skipped and `miscInfo.pH` has no effect. `sort_out_histidine_names` renames a HIS family residue to HIP (HD1+HE2), HID (HD1) or HIE (HE2). A HIS with neither ring H keeps its input name. Use AMBER names for other states (ASH, GLH, LYN, CYM). drMD switches to this route for the **whole protein** even if only one residue has H. WE8 has a single H on GLY2, so pdb2pqr never runs (the triage WARN "only 1/337 protein residues have H" flags this). Strip stray H (`dropHydrogens=True`) if you want pH-dependent states.
- **Disulphides** are found geometrically in both routes (SG–SG < 3.0 Å, CYS or CYX only). Naming them CYX in the input is optional. A pair farther apart than 3.0 Å is not bonded. The triage WARN lists the pairs drMD will bond. CYM residues are excluded from detection.

### 5. Ligands

`ligandInfo` is **always auto-generated per PDB** by `drConfigWriter.make_ligandInfo`. A `ligandInfo` block in the
batch config is validated by `check_ligandInfo` (each entry needs `ligandName`, bool `protons`/`mol2`/`frcmod` and int `charge`)
but is then ignored (the code that would use it is commented out). WE2's config lists `PEF`, which is not in the PDB, and that is harmless.
What drMD derives per ligand residue name:

| Key | Derived from |
|---|---|
| ligand residues | RES_NAME not an amino acid/cap, ATOM_NAME not an ion name, not in `nonCanonicalResidueNames`, not DUM |
| `protons` | any H-like atom name in that residue (`detect_protons`). False → `obabel -h` adds H (valence-based, no pH model) |
| `mol2` / `frcmod` | `<inputDir>/<RESNAME>.mol2` / `.frcmod` exist |
| `charge` | net of mol2 partial charges (`extract_charge_from_mol2`), else `find_ligand_charge`: propka3 on heavy atoms at **pH 7.4 fixed** (not `miscInfo.pH`), counting only O/N groups |

Check with `predict_ligand_info(read_pdb_atoms(pdb), inputDir)` (the propka step is not run there) and,
after drMD starts, in `00_configs/<stem>_config.yaml`.

Recommended routes, most robust first:
1. **Supply `<RES>.mol2` (with charges) and `<RES>.frcmod`.** antechamber and parmchk2 are skipped. The mol2 atom names must match the ligand atom names drMD writes. drMD keeps PDB names only if they are unique; otherwise `rename_heteroatoms` renames every atom to element + `1A`, `2A`, ... (WE2's `PET.mol2` uses `C1A`, `C2A`, ...). Give the PDB ligand unique names and explicit H (so obabel is skipped) matching the mol2. A `<RES>.lib` next to the mol2 is also loaded.
2. **Let drMD parameterise** a neutral, organic, drug-like ligand: AM1-BCC charges (`antechamber -c bcc -s 2 -nc`) and parmchk2. For charged ligands, supply explicit H atoms, because obabel adds valence H regardless of the propka charge. An H count that disagrees with `-nc` makes antechamber/sqm fail.
3. Reuse: generated files are cached in `<outputDir>/01_ligand_parameters/<RES>.mol2/.frcmod` and reused for **every PDB in the batch with that residue name**. Do not reuse a generic name (`LIG`, `UNL`, `UNK`) for different molecules in one batch. Delete the cache after changing a ligand.

Naming and structure rules:
- Residue names: ≤ 3 characters (pdbUtils reads columns 18-20), not a canonical/AMBER residue name, and not an ion **atom** name for any of its atoms (an atom called `CL`, `F`, `K`, `NA`, `CA`... is dropped from ligand detection by the ATOM_NAME filter).
- **One copy per residue name.** All copies are written to one ligand PDB, and `drFixer.reset_chain_residues_ligands` raises `Cannot map ligand X unambiguously: multiple copies are present`. Give copies distinct residue names (e.g. `PT1`, `PT2`, each with its own files) or delete extras.
- Organometallic / metal-containing ligands: not supported (check 07). Cofactors such as heme need hand-made parameters, which drMD has no hook for beyond route 1 (unverified whether that works for metal sites).
- Ions: single-atom residues named as in `get_ion_residue_names` go to `IONS/IONS.pdb` and are parameterised by the 12-6 ion frcmods tleap loads. Splitting is by RES_NAME (case-sensitive), ligand exclusion by ATOM_NAME. Keep residue and atom name identical (e.g. `ZN`/`ZN`, `NA`/`NA`).

### 6. Config keys that touch inputs

```yaml
pathInfo:
  inputDir: /abs/path/no_spaces/inputs   # every *.pdb here is a run
  outputDir: /abs/path/no_spaces/outputs
miscInfo:
  pH: 7.4                 # used only by pdb2pqr (unprotonated proteins)
  skipPdbTriage: False    # True only for known false positives (caps, ncAAs)
  boxGeometry: cubic      # or octahedral
  boxSize: 10             # Å padding passed to solvatebox/solvateoct
  # nonCanonicalResidueNames: [AIB]   -> drmd-noncanonical-amino-acids
```
Other keys: **drmd-config-authoring**. Restraint/selection keywords (`protein`, `ligand`, `ions`, ...): **drmd-restraints-selections**.

### 7. Verify prep from the files (drMD can exit 0 after a failed run)

- `00_drMD_logs/01_pdbTriage.log`, `<stem>_prep.log`, `02_ligand_pka_predictions.log`.
- `00_configs/<stem>_config.yaml`: `proteinInfo.protons` and `ligandInfo` are what drMD actually decided.
- `<stem>/00_prep/PROT/` (no ligand) or `WHOLE/` (ligand or ions): `<stem>.prmtop`, `<stem>.inpcrd`, `<stem>_solvated.pdb`, `TLEAP.in`, `leap.log`. If disulphides were found, `PROT_renumbered.pdb` and `bond mol.i.SG mol.j.SG` lines appear in TLEAP.in.
- `00_prep/<LIG>/`: `<LIG>.pdb`, `<LIG>_H.pdb` (if obabel ran), `<LIG>.mol2`, `<LIG>.frcmod`.
- Prep is skipped when prmtop + inpcrd + `_solvated.pdb` exist (`choose_to_skip_prep`). After changing an input PDB, delete `<stem>/00_prep` (and `01_ligand_parameters` for ligand changes). Restart rules: **drmd-run-monitor-recover**.

## Known bugs / pitfalls (main @ 1bcde0c)

Items marked **Fixed** are fixed on the `agent_skills` branch (and in drMD versions that include it); they still apply to main @ 1bcde0c and older checkouts.

Propose these fixes; do not patch the user's checkout unless asked.

1. **Fixed.** `drPdbTriage.look_for_ncaa_params` never returns (`True`/`False` are bare statements). Fix: `return p.exists(frcmod) and p.exists(mol2) and p.exists(lib)`. Details in drmd-noncanonical-amino-acids.
2. `drMD.main` skips triage if `00_drMD_logs/pdb_triage.log` exists, but `pdb_triage` writes `01_pdbTriage.log`, so triage reruns every time. Harmless because triage is idempotent. Fix: use one filename.
3. `check_for_ions_with_incorrect_names` `break`s after the first single-atom residue of each chain, so later mis-named ions pass. Fix: replace the trailing `break` with `continue`.
4. `check_for_missing_sidechains` flags correct ACE/NME caps: the table expects ACE 3 / NME 2, but after the backbone filter ACE keeps only `CH3` (1) and NME keeps 0 (`N`, `C`) or 1 (`CH3`). Fix: skip `ACE`/`NME`/`NHE` in this check.
5. `check_for_organometallic_ligand` flags any multi-atom ligand with a blank ELEMENT column (`"" not in organicElements`). Fix: fall back to the atom-name element when ELEMENT is blank.
6. `check_for_missing_chain_ids` cannot fire because `pdbUtils.pdb2df` maps blank chains to `A`. Fix: read the raw column, or remove the check.
7. `make_ligandInfo` does not exclude waters, so HOH becomes a ligand. Fix: add `~pdbDf["RES_NAME"].isin(drListInitiator.get_solvent_residue_names())`, or strip waters in `split_input_pdb`.
8. Batch `ligandInfo` is validated and then ignored (commented-out block in `make_ligandInfo`). Ligand charge uses `pH=7.4` hard-coded instead of `miscInfo.pH`. Fix: honour user entries per matching residue name, and pass `batchConfig["miscInfo"]["pH"]`.
9. **Partly fixed (the index check; config writing still runs outside the per-run try).** `drConfigWriter.extract_charge_from_mol2` tests `len(data) >= 7` and then reads `data[8]`, so a mol2 without a charge column raises IndexError. `make_per_protein_config` runs outside the per-run `try` in `run_serial`/`per_core_worker`, so this (or a propka failure in `find_ligand_charge`) aborts the **whole batch**. Fix: `len(data) >= 9`, and move config writing inside the `try`.
10. `drPrep.run_with_log` uses `command.split()` with no shell: paths containing spaces break, and in `make_amber_params` the `> TLEAP.out` redirection is passed to tleap as literal arguments (unverified whether TLEAP.out is then written; `leap.log` is). Fix: pass argument lists and `stdout=open(tleapOutput, "w")`.
11. `drFixer.reset_chain_residues_ligands` refuses more than one copy of a ligand residue name (see 5. Ligands).
12. The `skipPdbTriage` validation in `drConfigTriage.check_miscInfo` stores the non-bool error under the key `boxGeometry`. Fix the key.
13. **Fixed.** `check_ligandInfo` does `ligandInfoDisorders[f"ligand_{i}"]["ligandName"] = ...` on a missing key, so an entry without `ligandName` raises KeyError instead of a config report. Fix: initialise the dict first.

## Reference: worked-example inputs (triage helper output)

- WE1/WE4 `6eqe_1.pdb` (PETase, chain A, no H): passes. Altloc `A` only on 128 atoms (harmless). Disulphides A203–A239 and A273–A289 → pdb2pqr route.
- WE2 `6eqe_PET-tetramer_1.pdb`: protein chain A + one PET on chain B with `PET.mol2`/`PET.frcmod` → passes. Auto ligandInfo `{PET, protons: False, mol2: True, frcmod: True, charge: 0}`.
- WE3 (29 designed peptides, Mass EM): all pass. 10 have disulphides.
- WE5 alanine dipeptide: blank chain, no ELEMENT column, ACE/NME → check 02 false positive, `skipPdbTriage: True`.
- WE6 Chignolin: pre-protonated, passes.
- WE7/WE8 ncAAs: fail 01/06/08 (and 07 for WE7, blank elements) as expected. WE8 also has OT1/OT2 on the C-terminal residues (check 02) and the single-H protonation switch described above.
