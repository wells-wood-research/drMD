---
name: drmd-restraints-selections
description: "Write and check drMD atom selections and restraints (OpenMM/AMBER MD from github.com/wells-wood-research/drMD). Covers the selection dict (keyword all/protein/backbone/water/ions/ligand/lipid/lipid_headgroups/custom with CHAIN_ID/RES_NAME/RES_ID/ATOM_NAME and the '_' wildcard), exactly which residue names each keyword matches, restraintInfo (position/distance/angle/torsion; k, r0, theta0, phi0; units and energy forms), per-step restraints and how they are cleared between steps, the config validator rules, recipes (equilibration restraints, keep a ligand in a pocket, hold a dihedral, restrain chosen atoms) and a selection previewer. Use whenever a drMD config needs restraintInfo, customSelection, trajectorySelections or a metadynamics bias selection, when a selection matches the wrong or no atoms, or when drMD fails with KeyError: 'restraintInfo', 'Expected exactly two/three/four atom indices', or 'selection keywords incorrect'."
---

# drMD selections and restraints

Every drMD atom selection, whether for restraints, `trajectorySelections`, metadynamics biases or aftercare,
goes through one function: `drSelector.get_atom_indexes(selection, pdbFile)`. It matches PDB columns with
pandas, so whether a selection works depends on the residue and atom names in the PDB that drMD actually
uses, not on the PDB you supplied. Restraints are rebuilt from `restraintInfo` at the start of every
simulation step. Most failures are silent: an empty position selection restrains nothing, and a
mistyped custom entry can match zero atoms without an error. Preview every selection before a long run.

Helpers in [`scripts/selection_tools.py`](scripts/selection_tools.py): `preview_selection`, `check_restraints`, `build_restraint`, `atom_spec`,
`restraints_to_yaml`, `find_reference_pdb`, `predict_ligand_atom_names`, `read_pdb_atoms`, `measure_geometry`.
They are pure Python/pandas reproductions of the drMD code (no OpenMM needed).
Run them from the drMD repo root, either as a command (`uv run python .claude/skills/drmd-restraints-selections/scripts/selection_tools.py <function> key=value ...`; `--help` lists the functions) or by import (`sys.path.insert(0, ".claude/skills/drmd-restraints-selections/scripts")`, then `from selection_tools import ...`).

## How drMD does it (main @ 1bcde0c)

| Stage | Code | Behaviour |
|---|---|---|
| Validate | `drConfigTriage.check_simulationInfo` → `check_restraintInfo` → `check_selection`, `check_restraint_parameters` | Runs only if a step's `restraintInfo` is non-empty. `restraintType` must be exactly `position`/`distance`/`angle`/`torsion` (case-sensitive; `dihedral` is rejected even though README lists it). |
| Reference PDB | `drOperator.run_simulation(pdbFile=solvatedPdb)` → `refPdb` | Selections are evaluated on `<outputDir>/<pdb>/00_prep/WHOLE/<pdb>_solvated.pdb` (ligands or ions present) or `.../PROT/...`: tleap's `savepdb` output after `drFixer.reset_chains_residues`. Row index = OpenMM particle index. |
| Names in that PDB | `drPrep.sort_out_histidine_names`, tleap, `drPrep.ensure_ligand_atoms_are_unique`, `drFixer.reset_water_ions` | HIS → HID/HIE/HIP; water `WAT`; counter-ions `Na+`/`Cl-`; protein and ligand chain/residue numbers are copied back from your input; counter-ions, water and lipids get new chains (last chain +1, +2, +3). **A ligand with non-unique atom names has all its atoms renamed** to element + `1A, 2A, …, 9A, 1B, …` (e.g. WE2's PET `O8E`, `C3A`). |
| Apply | `drSim.initialise_simulation` / `drMeta.run_metadynamics` → `drRestraints.restraints_handler` | Fresh `System` from the prmtop each step; one force per restraint entry. EM steps get restraints too. |
| Clear | `drRestraints.clear_all_restraints` | When a step starts from the previous step's `<step>.xml`, every global parameter whose name starts with `k` is deleted from that XML **in place**. Restraints never carry over: a step without `restraintInfo` is unrestrained. |
| Log | `drRestraints.inspect_restraints` | Writes every force class name, plus each distance/angle/torsion term (atoms, target, k), to `00_drMD_logs/<pdb>_simulations.log`. Position restraints are listed by class name only. |

## Selection keywords (drListInitiator, drSelector.get_atom_indexes)

| keyword | Matches (RES_NAME / ATOM_NAME sets) |
|---|---|
| `all` | every atom, including water and ions |
| `protein` | RES_NAME in the 20 canonical residues + ASH GLH HIP HIE HID CYX CYM LYN + caps ACE NME NHE. **ncAAs and any other name are excluded.** Hydrogens are included. |
| `backbone` | `protein` residues with ATOM_NAME N, CA, C or O. Cap atoms count: in WE5 alanine dipeptide, ACE C/O and NME N/C (the methyl C) give 8 atoms. |
| `water` | HOH, WAT |
| `ions` | the 67-name ion set (`DRMD_IONS` in scripts/selection_tools.py): includes Na+, Cl-, K+, NA, CL, K, CA, MG, ZN, FE … |
| `lipid` | Lipid21 fragment names AR CHL DHA LAL MY OL PA PC PE PGR PGS PH- PS SA SPM ST |
| `lipid_headgroups` | lipid residues with ATOM_NAME P31 or P. Cholesterol (CHL) has neither, so it is **not** included. |
| `ligand` | everything not protein, water, ion or lipid: real ligands **and ncAAs** (WE7 AIB, WE8 CRO/PCY), cofactors, buffer molecules, unknown names |
| `custom` | union of `customSelection` entries, concatenated in list order (no de-duplication) |

Custom entry: `{CHAIN_ID: A, RES_NAME: SER, RES_ID: 160, ATOM_NAME: OG}`. All four keys are required.
`_` is the wildcard, and `all` works the same once the selector fix is in. On main @ 1bcde0c `check_selection` accepts
`RES_NAME: all`, but drSelector looks for a residue literally named "all" and matches nothing, so use `_` there. The README allows lists for every
field, and drSelector supports them, but `check_selection` only accepts a list for CHAIN_ID. For RES_NAME
(≤3 chars), RES_ID (int) and ATOM_NAME (≤4 chars), give one value and write one entry per value.
Do not set all four fields to `_` (bug 4). Use `keyword: all` instead.

## Restraint types (drRestraints)

| restraintType | OpenMM force and energy | parameters (units as given in YAML) | atoms |
|---|---|---|---|
| `position` | `CustomExternalForce`: `k*periodicdistance(x,y,z,x0,y0,z0)^2` (**no ½**) | `k` kJ mol⁻¹ nm⁻² (global parameter `k<n>`) | any number |
| `distance` | `CustomBondForce`: `0.5*k*(r-r0)^2` | `k` kJ mol⁻¹ nm⁻², `r0` **Å** (converted to nm) | exactly 2 |
| `angle` | `CustomAngleForce`: `0.5*k*(theta-theta0)^2` | `k` kJ mol⁻¹ rad⁻², `theta0` degrees | exactly 3 |
| `torsion` | `CustomTorsionForce`: `0.5*k*(1-cos(theta-theta0))` | `k` kJ mol⁻¹ (barrier height = k), `phi0` degrees | exactly 4 |

- Position restraints pull atoms towards their coordinates in the **00_prep `.inpcrd`** (pre-minimisation) in every step, not towards the end of the previous step (`create_position_restraint` uses `inpcrd.getPositions()`, and `drOperator` loads the inpcrd once). Because the force has no ½ factor, `k: 1000` equals 2000 kJ mol⁻¹ nm⁻² in the ½k convention.
- Distance, angle and torsion restraints are harmonic about the target (no flat bottom), so a distance restraint holds the atoms *at* r0, not *within* r0.
- The torsion form is cosine-shaped: near φ0 it behaves like a harmonic restraint with constant k/2 (kJ mol⁻¹ rad⁻²), and it can never exceed k. A small k only biases the dihedral, it does not hold it.
- With 2, 3 or 4 atoms, the order of the customSelection entries defines the geometry. If the count is wrong, `ValueError: Expected exactly …` is raised at run time, after prep.
- The README states k in kJ/mol/Å²; the code uses nm⁻². Base k choices on the code.

## Workflow

### 1. Get the reference PDB
After drMD has prepared a system once (00_prep is reused on reruns), use
`ref = find_reference_pdb("<outputDir>/<pdbName>")`. Before the first run, preview on the input PDB and
treat names that drMD changes (HIS, ligand atom names, water/ion chains) as provisional. Use
`predict_ligand_atom_names(inputPdb, "PET")` for the renamed ligand atoms. drMD runs every PDB in
`inputDir` with the same config, so a RES_ID/CHAIN_ID-based selection must be valid for **every** file.

### 2. Preview each selection
```python
preview_selection({"keyword": "ligand"}, ref)            # residue table + warnings
preview_selection({"keyword": "custom", "customSelection": [atom_spec("A", "SER", 160, "OG")]}, ref)
```
Warnings flag zero-match entries, duplicates, `all`-as-wildcard, field values the validator rejects, and
residues excluded from `protein`/`backbone`.

### 3. Build restraints and check them
```python
eq = [build_restraint("position", 1000, keyword="backbone"),
      build_restraint("position", 1000, keyword="ligand")]
print(restraints_to_yaml(eq, anchor="eqRestraints"))    # reuse as  restraintInfo: *eqRestraints
check_restraints(eq, ref)                               # validator rules + atom counts + current geometry
```
`check_restraints` reports the current distance, angle or dihedral in the PDB, so you can see whether
r0/theta0/phi0 is close to the starting structure. A target far from the start produces large forces in the
first steps.

### 4. Recipes
- **Equilibration**: restrain `backbone` (or `protein`) and `ligand` in the NVT and NPT equilibration
  steps, then release. drMD's membrane default (`get_membrane_default_simulation_info`) releases in stages:
  backbone 1000 → 1000 → 500 → 100 kJ mol⁻¹ nm⁻² (lipid_headgroups 1000 → 1000 → 250 → off), followed by
  unrestrained production. WE2 restrains protein + ligand at 1000 for NVT and NPT, then adds a 0.5 fs
  unrestrained step to absorb the release. Restraining `protein` includes hydrogens. A heavy-atom-only set
  needs one custom entry per atom name.
- **Keep a ligand in its pocket** without pinning it in space: add 1–3 `distance` restraints between ligand
  atoms and pocket atoms, for example WE2's commented `catalyticPoseRestraints` (TYR87 N ↔ PET O8E, r0 3.3 Å,
  k 1000). Use the drMD-renamed ligand atom names. `keyword: ligand` position restraints instead fix the
  ligand to its prep coordinates.
- **Hold a dihedral**: `build_restraint("torsion", 500, atoms=[atom_spec("A","ACE",1,"C"), atom_spec("A","ALA",2,"N"), atom_spec("A","ALA",2,"CA"), atom_spec("A","ALA",2,"C")], target=-60)` (WE5 φ; measured −57.0° in the input).
- **Specific atoms**: one entry per atom. For "all CA atoms", `{CHAIN_ID: _, RES_NAME: _, RES_ID: _, ATOM_NAME: CA}` also matches calcium ions (residue CA, atom CA). Use `keyword: backbone`, or restrict CHAIN_ID / RES_NAME.
- **ncAAs**: `protein`/`backbone` skip them. Add `keyword: ligand` or a custom RES_NAME entry (see drmd-noncanonical-amino-acids).
- **Membranes**: `lipid_headgroups` for bilayer restraints. Cholesterol needs a custom entry (see drmd-membrane).

Metadynamics bias selections use the same syntax (see drmd-metadynamics). For the rest of the config
(steps, anchors, defaults) see drmd-config-authoring.

### 5. Verify after the run
drMD can exit 0 after a failed run. In `<outputDir>/00_drMD_logs/<pdb>_simulations.log`, each restrained
step should list one `Custom*Force` per restraint entry, and each distance/angle/torsion line should show the
intended atom indexes and target (distance is logged in Å). A step that raised `Expected exactly …` has no
`<step>.xml`; fix the selection and rerun (see drmd-run-monitor-recover). Do not change the `restraintInfo` of
a step that will resume from `checkpoint.chk`. Delete that step directory instead, because the checkpointed
system would no longer match (unverified).

## Known bugs and pitfalls (main @ 1bcde0c)

Items marked **Fixed** are fixed on the `agent_skills` branch (and in drMD versions that include it); they still apply to main @ 1bcde0c and older checkouts.

Propose these fixes and apply them only when asked: patching changes the user's drMD checkout.

1. **Fixed.** `drConfigTriage.check_restraintInfo` writes `disorders["restraintInfo"][f"restraint_{i}"]` before that dict exists; only a *passing* entry creates it (and resets it, which erases earlier messages). An invalid first entry therefore crashes with `KeyError: 'restraintInfo'` instead of printing the config-error screen. Fix: `disorders.setdefault("restraintInfo", {})` at the top, and delete the reset at line 647.
2. `check_restraint_parameters` compares r0/theta0/phi0 numerically even after the `isinstance` test fails, so a quoted number (`r0: "3"`) raises `TypeError`. A missing `restraintType` on a non-first entry reaches `None.upper()` (`AttributeError`). Fix: use `elif` after the type test, and skip the parameter check when the type is invalid.
3. **Partly fixed (`all` now works as a wildcard; lists and non-dict entries are not).** `check_selection` rejects lists for RES_NAME, RES_ID and ATOM_NAME (README and drSelector support them), accepts `RES_NAME: all` (drSelector treats it literally), and crashes (`AttributeError`) if a customSelection item is not a dict. Fix: allow `list` of the scalar type, and treat `all` like `_` or reject it.
4. `drSelector.get_atom_indexes`: a custom entry with all four fields `_` gives `np.logical_and.reduce([])` = `True`, and `pdbDf[True]` raises `KeyError`. Fix: `if not selectionConditions: atomIndexes += pdbDf.index.tolist(); continue`.
5. `get_atom_indexes` does not de-duplicate, so overlapping entries add the same particle twice to a position restraint (doubling its k), and the same atom listed twice passes the "exactly two" check of a distance restraint. Fix: `return list(dict.fromkeys(atomIndexes))`.
6. `create_position_restraint` silently adds a force with zero particles when the selection is empty. Fix: raise when `restraintAtomIndexes` is empty.
7. `lipid_headgroups`: the docstring of `get_lipid_headgroup_atom_names` mentions the cholesterol O1, but the set is `{P31, P}`, so CHL is unrestrained in the membrane default equilibration.
8. Lipid21 names in `get_lipid_residue_names` include 2-letter codes (PA, PC, PE, PS, SA, ST, MY, AR, OL). A ligand with one of these names is treated as lipid (excluded from `ligand`, and its chain is moved by `reset_water_ions`).
9. `drFixer.reset_water_ions`: if the last solute chain is X, Y or Z (or has more than one character), water, ions and lipids get chain `" "`, which `pdbUtils.pdb2df` reads back as `"A"`. A custom `CHAIN_ID: A` entry with wildcards then also matches solvent.
10. Docs and methods text: README gives k in kJ/mol/Å², accepts `dihedral`, and its example key is `restraints:`. The code uses nm⁻², `torsion` and `restraintInfo`. `drMethodsWriter.get_force_constant_units` says rad⁻² for torsions, but k is an energy. `selection_to_text` still treats `all` as the wildcard. The `ions` branch excludes `isin([aminoAcidResNames])` (a list holding a set), which has no effect; this is harmless.
11. The validator allows `theta0` up to 360, but a bond angle lies in 0–180°, so targets above 180 can never be reached.

Verified statically from src/ (OpenMM, AmberTools and tleap are not installed on the authoring host). The
helpers were checked against the real `drSelector` and the extracted validator functions on the worked-example PDBs.
