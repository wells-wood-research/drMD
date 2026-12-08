---
name: drmd-membrane
description: "Set up and run membrane-protein simulations with drMD (OpenMM/AMBER MD from github.com/wells-wood-research/drMD) using the membraneInfo config block: embedding a protein in a POPC or mixed/asymmetric lipid bilayer with PACKMOL-Memgen, Lipid21 + ff14SB/ff19SB + TIP3P, MemPrO/MEMEMBED/pre-oriented (OPM) orientation, salt, the default staged equilibration with lipid head-group restraints, and the membrane barostat. Covers every membraneInfo key, defaults and validation, lipid/ratio strings (POPC:CHL1, lower//upper leaflets), preparing OPM/PDB inputs (DUM atoms, detergents, waters), the type-I orientation pitfall, the output files (00_membrane_inputs, MEMBRANE_box.json, packmol files), untested combinations and Worked Example 9. Use whenever a user wants to simulate a membrane protein, transmembrane helix, channel, transporter or GPCR in drMD, writes membraneInfo or lipid_headgroups, or a drMD prep fails in packmol-memgen, MemPrO, MEMEMBED or 'Membrane orientation'."
---

# drMD membrane-protein simulations

Adding `membraneInfo` to a drMD config switches drMD to membrane mode. drMD cleans the inputs,
protonates the protein as usual, orients it (MemPrO or MEMEMBED, or uses your OPM frame), packs
lipids, water and counter-ions around it with PACKMOL-Memgen, parameterises the system with tleap
(Lipid21) in a rectangular box, and runs NpT steps with a semi-isotropic membrane barostat. Most
problems come from the input PDB (detergents, wrong frame), from the orientation step, or from
reusing a stale build after membraneInfo was changed. Check all three before running.

Helpers in [`scripts/membrane_check.py`](scripts/membrane_check.py): `check_membrane_config`, `membrane_info_with_defaults`,
`membrane_default_protocol`, `scan_membrane_input_pdb`, `summarise_membrane_build`.
Run them from the drMD repo root, either as a command (`uv run python .claude/skills/drmd-membrane/scripts/membrane_check.py <function> key=value ...`; `--help` lists the functions) or by import (`sys.path.insert(0, ".claude/skills/drmd-membrane/scripts")`, then `from membrane_check import ...`).
Installing the `membrane` extra is covered in drmd-install; general YAML layout in drmd-config-authoring;
selection and restraint syntax in drmd-restraints-selections; restarts in drmd-run-monitor-recover.

## How drMD does it (main @ 1bcde0c)

| Stage | Code | What happens |
|---|---|---|
| Config | `drConfigTriage.check_membraneInfo` | `True`/`{}` → all defaults from `get_membrane_defaults`; missing keys are filled; **unknown keys are errors**; lipids are upper-cased and spaces removed. With no `simulationInfo`, `get_membrane_default_simulation_info` is used. |
| Dependencies | `drDependencies.FEATURES["membrane"]`, `_check_membrane_orientation` | Requires `packmol-memgen` on PATH. Also requires `mempro` (for `orientation: mempro`), MEMEMBED (`find_memembed`: PATH, then `packmol_memgen/lib/memembed/bin/memembed` in the tools env) for `memembed`, or either one for `auto`. If one is missing, drMD exits 1 with install hints. |
| Input cleaning | `drMD.main` → `drMembrane.prepare_membrane_inputs` | Writes copies to `<outputDir>/00_membrane_inputs/` and points `inputDir` there (`originalInputDir` is kept). Drops `DUM`, `HOH` and `WAT` residues and non-ATOM/HETATM/TER records. Fills blank occupancy (1.00) and B-factor (0.00) columns. A blank element is set to the first letter of the atom name. Copies `.mol2/.frcmod/.lib/.prepi`. **Other HETATM residues are kept.** |
| Triage / ligands | `drPdbTriage.pdb_triage`, `drConfigWriter` ligand detection | `DUM` is ignored. Every other non-amino-acid, non-ion residue (detergent, crystal lipid) **becomes a ligand** and is sent to antechamber. |
| Protonation | `drPrep.prepare_protein_structure` | Normal pdb2pqr/propka. pKa values are not membrane-aware. |
| Orientation | `drMembrane.orient_protein` | `auto`: MemPrO if `mempro` is on PATH, then MEMEMBED; if one fails it tries the next. `mempro`/`memembed`: that method only. Each result is Kabsch-superposed onto the full protonated protein (`_superpose_onto`), which **fails if RMSD > 0.5 Å**. `preoriented`: no orientation step, the input frame is used. |
| Packing | `drMembrane.build_membrane_system` | Runs `packmol-memgen --lipids --ratio --dist <padding> --dist_wat <waterThickness> --salt_c --salt_a --notprotonate --nottrim --preoriented [--distxy_fix boxSizeXY] [--keepligs if ligands]`. PACKMOL-Memgen adds only neutralising counter-ions. |
| Box / salt | `get_box_dimensions`, `count_waters` | Box = extent of the packmol `inside box` restraints + 2 Å (falls back to coordinate extents). `nSaltPairs = round(saltConcentration × nWaters / 55.5)`; this and the box are stored in `MEMBRANE_box.json`. |
| tleap | `drPrep.make_amber_params` (membrane branch) | Sources `leaprc.protein.<proteinForceField>`, gaff2, tip3p and `leaprc.lipid21`. Runs `set mol box {x y z}`, neutralises with `addIonsRand mol <cation> 0` / `<anion> 0`, then `addIonsRand ... nSaltPairs`. `miscInfo.boxGeometry`/`boxSize` are not used. |
| Chains | `drFixer.reset_water_ions` | In `*_solvated.pdb`, ions, water and lipids each get their own chain after the last protein/ligand chain (if the last chain is X/Y/Z, all get a blank chain). |
| Simulation | `drSim.make_barostat`, `drMeta` | NPT and META steps use `MonteCarloMembraneBarostat(1 bar, 0 bar·nm tension, T, XYIsotropic, ZFree, every 100 steps)`. Non-membrane runs use `MonteCarloBarostat(1 bar)`. |
| Selections | `drSelector.get_atom_indexes` | `lipid` = any Lipid21 residue (`drListInitiator.get_lipid_residue_names`: PA, PC, OL, PE, CHL, ...). `lipid_headgroups` = lipid atoms named `P31` or `P`. `ligand` excludes lipids. |

## membraneInfo keys (all optional)

| Key | Default | Accepted (`check_membraneInfo`) | Drives |
|---|---|---|---|
| `lipids` | `POPC` | string (or YAML list, joined with `:`); names from `packmol-memgen --available_lipids` (not validated by drMD) | `--lipids` |
| `lipidRatio` | equal parts | same layout as `lipids`, numbers only; **quote it** | `--ratio` |
| `orientation` | `auto` | `auto`, `mempro`, `memembed`, `preoriented` | `orient_protein` |
| `saltConcentration` | `0.15` (M) | number ≥ 0 (0 = counter-ions only) | `nSaltPairs` in tleap |
| `cation` / `anion` | `Na+` / `Cl-` | `Na+` or `K+` / `Cl-` only | `--salt_c/--salt_a`, tleap ions |
| `padding` | `15.0` Å | number ≥ 0.1; protein to box edge in xy | `--dist` |
| `waterThickness` | `17.5` Å | number ≥ 0.1; water above and below the bilayer | `--dist_wat` |
| `boxSizeXY` | none | positive number (Å); fixes x = y instead of padding | `--distxy_fix` |
| `proteinForceField` | `ff14SB` | `ff14SB` or `ff19SB` (water is always TIP3P) | `leaprc.protein.*` |

Lipid strings: `:` separates a mixture and `//` separates leaflets, written **lower//upper**. Examples:
`POPC:CHL1` with ratio `"9:1"`, or `POPC:POPE//POPC` with ratio `"3:1//1"`. The number of ratio
fields must match the lipids in each leaflet, otherwise check_membraneInfo reports an error.

## Workflow

### 1. Prepare the input PDB
1. Choose the source. An **OPM** entry is already in the membrane frame (normal along z, centre at
   z = 0, `DUM` atoms marking the slab): use `orientation: preoriented`. A PDB/AlphaFold model needs
   `mempro` or `auto`.
2. Remove detergents, crystallographic lipids and other additives by hand. drMD keeps them and treats
   them as ligands. Waters and `DUM` are removed automatically. Keep real cofactors (they need ligand
   handling, see the untested combinations below).
3. Make sure every `.pdb` in `inputDir` is meant to be simulated. drMD runs all of them.
4. Scan each file:
   ```python
   scan_membrane_input_pdb("inputs/my_protein.pdb")
   # reports DUM/water atoms dropped, blank occupancy/element, non-protein residues kept, DUM z planes
   ```

### 2. Choose the orientation
- `preoriented`: for OPM files or your own oriented model. Required when you need a guaranteed sidedness.
- `mempro`: MemPrO (`uv sync --extra membrane`; drMD sets `JAX_PLATFORMS=cpu` and runs `-ng 16 -ni 150`).
  It assigns sidedness by the positive-inside rule. On failure the prep stops (there is no fallback).
- `memembed`: bundled with PACKMOL-Memgen. It runs with `-n in` (N-terminus on the cytoplasmic, lower −z side),
  so **single-pass type-I proteins (N-terminus outside) come out upside down**. This does not matter in a
  symmetric bilayer but does matter for asymmetric leaflets.
- `auto`: MemPrO, then MEMEMBED. If MemPrO is absent or fails you silently get MEMEMBED. Check
  `orientationUsed` in `MEMBRANE_box.json`.

### 3. Write and check the config
Minimal (Worked Example 9): `membraneInfo: True` plus `pathInfo` and `hardwareInfo`. This gives POPC,
0.15 M NaCl, auto orientation and the default protocol. In the full example every key is written out:
```yaml
membraneInfo:
  lipids: POPC:CHL1
  lipidRatio: "9:1"        # unquoted 9:1 is read by YAML as the integer 541 -> 'does not match lipids'
  orientation: auto        # use mempro / preoriented for asymmetric leaflets
  saltConcentration: 0.15
  cation: Na+
  anion: Cl-
  padding: 15
  waterThickness: 17.5
  proteinForceField: ff14SB
```
```python
check_membrane_config("my_config.yaml")   # check_membraneInfo mirror + pitfalls drMD does not catch
```
Fix every ERROR. For each WARN, either fix it or state why it is acceptable.

### 4. Default protocol and how to customise it
With `simulationInfo` omitted, drMD uses this protocol (`get_membrane_default_simulation_info`; k values in drMD's restraint units):

| Step | Type | Length / dt | Restraints (backbone / lipid_headgroups) |
|---|---|---|---|
| 01_energy_minimisation | EM | maxIterations −1 | 1000 / 1000 |
| 02_NVT_heating | NVT | 125 ps, 1 fs, 50→300 K in 6 stages | 1000 / 1000 |
| 03_NPT_equilibration_restrained | NPT | 250 ps, 2 fs | 500 / 250 |
| 04_NPT_equilibration_relaxed | NPT | 500 ps, 2 fs | 100 / none |
| 05_production_MD | NPT | 10 ns, 4 fs, `heavyProtons: True` | none |

To change it, start from `membrane_default_protocol()`, edit the copy (for example extend
`05_production_MD`'s `duration`, or add release steps), and write it as `simulationInfo`. Writing any
`simulationInfo` turns the default off completely. Keep the EM step and the restrained heating.
Release head-group restraints gradually, because a freshly packed bilayer has gaps and needs time to
anneal. **Cholesterol has no P31/P atom, so `lipid_headgroups` does not restrain it.** If you need it
held, add a `custom` selection on `RES_NAME: CHL` (see drmd-restraints-selections).
`lipid` / `lipid_headgroups` also work in `trajectorySelections` (Worked Example 9 writes `protein` + `lipid`).

### 5. Run and verify the build
Run `uv run python src/drMD.py --config my_config.yaml` from the drMD repo. drMD can exit 0 when a
run failed, so check the files. `<sub>` is `PROT`, or `WHOLE` when ligands or crystal ions are present:
```
<outputDir>/00_membrane_inputs/<pdb>.pdb          cleaned inputs (your files are untouched)
<outputDir>/<pdb>/00_prep/<sub>/MEMBRANE/
    MEMBRANE_input.pdb, MEMBRANE_input_oriented.pdb   protonated protein, before / after orientation
    MemPrO/Rank_1/oriented_rank_1.pdb, mempro.log    (mempro)  | MEMEMBED_*_heavy.pdb, memembed.log (memembed)
    packmol.inp, packmol-memgen.log, bilayer_*.pdb    PACKMOL-Memgen files; membrane_failed.txt on failure
    MEMBRANE_packed.pdb, MEMBRANE_box.json            boxDims, nWaters, nSaltPairs, orientationUsed, nLipidResidues
<outputDir>/<pdb>/00_prep/<sub>/TLEAP.in, TLEAP.out, <name>.prmtop, .inpcrd, <name>_solvated.pdb
```
```python
summarise_membrane_build("<outputDir>/<pdb>")
# box, waters, salt pairs (stored vs expected), lipid fragments, head groups per leaflet,
# first/last CA z, the tleap box/ion lines, prmtop present?
```
Check these points:
- Lipid21 splits each phospholipid into residues (POPC = PA + PC + OL). One lipid therefore equals one
  head-group residue (PC/PE/PS/PGR/...), and `nLipidResidues` counts fragments.
- The per-leaflet counts match your ratio (`//` leaflets: lower = −z).
- `nSaltPairs` > 0 when saltConcentration > 0.
- For type-I or asymmetric systems, the termini lie on the intended side (first CA z vs the midplane).
- Visualise `MEMBRANE_packed.pdb` once to confirm the protein spans the bilayer.

Equilibration and production checks are the same as for any drMD run: each step dir contains `<stepName>.xml` when done.

### 6. Changing membraneInfo after a build
Prep is skipped if `00_prep/<sub>` already has a prmtop, inpcrd and `*_solvated.pdb`
(`drPrep.choose_to_skip_prep`). Packing is skipped if `MEMBRANE_packed.pdb` and `MEMBRANE_box.json` exist.
**Neither checks whether membraneInfo changed.** After changing lipids, ratio, orientation, salt or box,
delete `<outputDir>/<pdb>/00_prep` (and any step dirs) or use a new `outputDir`.

## Untested combinations
These were not exercised in earlier test runs, so treat them as experimental and check the outputs closely:
ligands next to lipids (`--keepligs`), ncAAs (see drmd-noncanonical-amino-acids), META steps with the
membrane barostat (see drmd-metadynamics), the CUDA platform, and `parallelCPU > 1`. `check_membrane_config` warns about each.

## Known bugs and pitfalls (main @ 1bcde0c)
Propose these fixes to the user; do not patch their checkout unless asked.

1. **Base-60 ratios.** PyYAML reads unquoted `9:1` as 541 and `1:2:1` as 3721, so `check_membraneInfo`
   reports a confusing "does not match lipids" error. Fix: in `check_membraneInfo`, if `isinstance(ratio, int)`,
   add a disorder saying `quote lipidRatio, e.g. "9:1"`.
2. **Zero ratios pass.** `check_membraneInfo` uses `x.replace(".", "", 1).isdigit()`, so `"0"` and `"1:0"`
   pass although the message says positive. Fix: also require `float(x) > 0`.
3. **Cholesterol is unrestrained.** `drListInitiator.get_lipid_headgroup_atom_names` returns `{"P31", "P"}`;
   its docstring mentions the cholesterol O1 but O1 is not in the set. Fix: in `drSelector`'s `lipid_headgroups`
   branch, also select `(RES_NAME == "CHL") & (ATOM_NAME == "O1")`. The atom name is unverified; check it in Lipid21's CHL.
4. **Wrong elements for two-letter ions.** When the element column is blank, `prepare_membrane_inputs` writes
   `atomName[0]`, so NA becomes N, CL becomes C and ZN becomes Z. Fix: if the residue name is in
   `get_ion_residue_names()`, use the residue name (title-cased) as the element.
5. **Stale builds are reused** (step 6 above). Fix: in `build_membrane_system`, compare
   `MEMBRANE_box.json["membraneInfo"]` with the current one before skipping, and rebuild or warn.
6. **Stale-file pick and dead filter.** `build_membrane_system` takes `glob("bilayer_*.pdb")[0]` (unsorted).
   Its `not f.endswith("_FORCED")` filter never matches a `*.pdb` name, so it is dead code. A leftover
   `bilayer_*.pdb` from an earlier attempt with another orientation can be picked. Fix: remove old
   `bilayer_*.pdb` before running packmol-memgen.
7. **Crystal ions without ligands.** `keepHeteroAtoms = bool(ligandFileDict)`, so crystal ions (merged into
   `WHOLE/`) are packed without `--keepligs` when there is no ligand. Whether packmol-memgen then drops
   them is unverified. Check the ion count in `MEMBRANE_packed.pdb`.
8. **pdbTriage reruns on every launch.** `drMD.main` tests for `00_drMD_logs/pdb_triage.log` but
   `drPdbTriage.pdb_triage` writes `01_pdbTriage.log`. Fix: use one name.
9. **Methods text.** `drMethodsWriter.write_solvation_charge_balance_methods` always says "Sodium and
   Chloride ions" (wrong with `K+`). It also takes `orientationUsed` from the first `MEMBRANE_box.json`
   only, which is wrong when `auto` resolved differently across PDBs.
