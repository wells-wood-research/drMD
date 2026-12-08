---
name: drmd-metadynamics
description: "Set up, run, restart and read the output of well-tempered metadynamics in drMD (OpenMM/AMBER MD from github.com/wells-wood-research/drMD): simulationType META steps, metaDynamicsInfo (height, biasFactor, frequency, biases with biasVar rmsd/torsion/distance/angle, minValue/maxValue/biasWidth, custom atom selections), what drMeta actually builds in OpenMM, validator gaps, bias files and restarts, and loading freeEnergy.csv with real CV axes. Use whenever a drMD config contains META or metaDynamicsInfo, a user asks to bias a dihedral/distance/RMSD/angle in drMD, a META step crashes (IndexError, KeyError 'temperature', 'mixed periodic/non-periodic', 'biasFactor must be > 1', 'Expected 1D or 2D array'), or a freeEnergy.csv / freeEnergy.png has bin-index axes (0.5 ... 72.5) instead of CV values."
---

# Metadynamics in drMD

A `simulationType: META` step runs OpenMM's `openmm.app.metadynamics.Metadynamics` (well-tempered)
on 1-2 collective variables (CVs) defined in `metaDynamicsInfo`. The config looks simple, but the
validator checks little, several keys are ignored, and the only free-energy output is a grid with no
axis values. Read the table before writing a config and use `load_free_energy_grid` to read results.
Trajectory analysis and interpretation of free-energy surfaces are out of scope for this skill.

Helpers in [`scripts/free_energy.py`](scripts/free_energy.py): `load_free_energy_grid`, `plot_free_energy_grid`, plus small utilities
`find_meta_step`, `expected_grid_width`, `describe_bias_selection`.
Run them from the drMD repo root, either as a command (`uv run python .claude/skills/drmd-metadynamics/scripts/free_energy.py <function> key=value ...`; `--help` lists the functions) or by import (`sys.path.insert(0, ".claude/skills/drmd-metadynamics/scripts")`, then `from free_energy import ...`).

## How drMD does it (main @ 1bcde0c; OpenMM semantics checked on 8.6.1)

| Stage | Code | What happens |
|---|---|---|
| Validation | `drConfigTriage.check_metadynamics_options` | Requires `height` (>0), `biasFactor` (>0) and a non-empty `biases` list; each bias needs `biasVar` in rmsd/torsion/distance/angle, numeric `minValue`/`maxValue`/`biasWidth` and a valid `selection`. **Its result is discarded** (bug 1). It does not check `frequency`, ranges, atom counts, periodicity mixing or the number of CVs. |
| Step options | `check_simulationInfo` | Only `simulationType == "META"` (exact case) is validated. META steps skip `check_nvt_npt_options`, so **`duration`, `timestep` and `logInterval` get no defaults or checks**: set all three. |
| Dispatch | `drOperator.choose_simulation_function` | `"META"` (any case) → `drMeta.run_metadynamics`. |
| Units | `drSim.process_sim_data` | `duration` parsed with `int()`: use whole numbers ("5 ns", not "2.5 ns"). `temperature` stays a bare int (K). |
| System | `run_metadynamics` | PME, 1 nm cutoff, HBonds constraints, **no hydrogen mass repartitioning (`heavyProtons` ignored)**. `restraintInfo` is applied via `drRestraints.restraints_handler`. |
| Barostat | `drSim.make_barostat` | MonteCarloBarostat at 1 bar, or MonteCarloMembraneBarostat when `membraneInfo` is set (see drmd-membrane). |
| Integrator | `run_metadynamics` | LangevinMiddleIntegrator(`temperature`, 1/ps, `timestep`) on the `hardwareInfo` platform. |
| CVs | `gen_*_bias_variable` | See the next table. Atoms come from `drSelector.get_atom_indexes(bias["selection"], refPdb)`. |
| Bias | `metadynamics.Metadynamics(...)` | `temperature`, `biasFactor`, `height` (bare number = kJ/mol) from config. `frequency` and `saveFrequency` come from `metaDynamicsInfo.frequency` (default 50; hard-coded to 50 on main @ 1bcde0c, bug 3). `biasDir` = the step directory. |
| Run | `meta.step(simulation, sim["nSteps"])` | Reporters from `drSim.init_reporters` (vitals/progress CSV, DCD, checkpoint.chk every `logInterval`). |
| Free energy | end of `run_metadynamics` | `np.savetxt(freeEnergy.csv, meta.getFreeEnergy(), delimiter=",", header="Bias Variable Free Energy")`, written *after* `<stepName>.xml`. |
| Tidy | `drCheckup.check_up_handler` → `tidy_up` | Moves every `.csv`/`.png` into `<step>/00_reporters_and_plots/`, including freeEnergy.csv. |
| Retries | `drOperator.run_simulation` wraps the step in `drFirstAid.firstAid_handler()` when `firstAidMaxRetries > 0` (on main @ 1bcde0c drMeta also carried its own decorator, bug 2) | Any `ValueError`/`OpenMMException` (including config mistakes OpenMM reports as ValueError) triggers first aid (EM + NPT in `<step>/firstAid/`) and a rerun. See bugs 2 and 5. |

### CV types (`drMeta.gen_*_bias_variable`)

| biasVar | OpenMM force | Atoms used | Config units | periodic | Notes |
|---|---|---|---|---|---|
| `distance` | `CustomBondForce("r")` | first 2 | Å | False | `CustomBondForce` does not apply PBC by default |
| `angle` | `CustomAngleForce("theta")` | first 3 | degrees | False | range within 0-180 |
| `torsion` | `CustomTorsionForce("theta")` | first 4 | degrees | **True** | use -180 to 180 (both ends are the same physical point) |
| `rmsd` | `RMSDForce(refCoords, idx)` | all selected | Å | False | reference = `inpcrd` positions, i.e. the **prepared start structure from 00_prep**, not the equilibrated one (`get_atom_coords_for_metadynamics`) |

Further rules that follow from the code:
- **Atom order = order of `customSelection` entries** (`get_atom_indexes` appends each entry's matches in list order). For a torsion, list the four atoms in dihedral order. Extra matched atoms are silently ignored; too few give `IndexError`.
- Each entry should match exactly one atom of the **prepared** PDB (`refPdb` = the solvated PDB from `drPrep.prep_protocol`), not just your input PDB. RES_ID/CHAIN_ID come from drFixer's renumbering. `"_"` is the wildcard (`"all"` also works once the selector fix is in; not on main @ 1bcde0c).
- OpenMM refuses **mixed periodic and non-periodic** CVs (`ValueError`). So torsion cannot be combined with distance/angle/rmsd.
- OpenMM allows up to 3 CVs, but drMD can write only 1-2 (3 → `np.savetxt` `ValueError` after the XML is written, bug 4). **Use 1 or 2 biases.**
- `biasFactor` must be > 1 (OpenMM `ValueError`). The validator lets 0 < biasFactor ≤ 1 through.
- Grid points per CV = `ceil(5*(maxValue-minValue)/biasWidth)` (`BiasVariable` default; drMeta never sets `gridWidth`). Ex5: 315 per torsion; Ex6: 73 per distance. The whole grid is saved to disk every 50 steps (bug 3).

## Workflow

### 1. Equilibrate first, then add the META step
Run the usual EM → restrained NVT → NPT → equilibration steps (see drmd-config-authoring), then put the META step last.
On restarts, a META step starts from the previous step's `<stepName>.xml` like any other step.

### 2. Write the step (all keys explicit)
```yaml
  - stepName: 06_Metadynamics
    simulationType: META          # upper case, or the META checks are skipped
    duration: 10 ns               # integer value (process_sim_data uses int())
    timestep: 2 fs                # no HMR in META: keep 2 fs
    temperature: 300              # int; temperatureRange is NOT supported (KeyError)
    logInterval: 10 ps
    metaDynamicsInfo:
      height: 0.8                 # kJ/mol
      biasFactor: 10              # must be > 1
      frequency: 500              # steps between Gaussian depositions (ignored on main @ 1bcde0c, which always uses 50)
      biases:
        - biasVar: distance
          minValue: 2.7           # Angstrom
          maxValue: 10
          biasWidth: 0.5
          selection:
            keyword: custom
            customSelection:
              - {CHAIN_ID: A, RES_NAME: ASP, RES_ID: 3, ATOM_NAME: O}
              - {CHAIN_ID: A, RES_NAME: GLY, RES_ID: 7, ATOM_NAME: N}
```
Keep `frequency` in the config. `drMethodsWriter.write_metadynamics_simulation_methods` reads it and raises a KeyError without it (the error is caught and only the methods section is lost).

### 3. Preflight checklist (the validator will not do this)
1. `simulationType` is `META` in upper case; `duration`/`timestep`/`logInterval`/`temperature` are present.
2. 1 or 2 biases; all torsion or no torsion; `biasFactor > 1`; `minValue < maxValue`; `biasWidth > 0`.
3. Each `customSelection` entry matches exactly one atom of the prepared PDB, in CV order (2/3/4 atoms for distance/angle/torsion).
4. Grid size: `expected_grid_width(bias)` for each bias. Two CVs of ~300 points give a ~0.8 MB grid that is rewritten every 50 steps.
5. `firstAidMaxRetries` ≥ 1 (bug 2).

### 4. Run and verify (judge from files: drMD exits 0 even when a run failed)
In `<outputDir>/<pdbName>/<stepName>/`, check for:
- `<stepName>.xml` (the step finished; restarts will skip it), `<pdbName>.pdb`, `trajectory.pdb`, `trajectory.dcd`, `checkpoint.chk`;
- `bias_<id>_<n>.npy`: the bias deposited by this Metadynamics object (OpenMM `_syncWithDisk`; older indices are deleted);
- `00_reporters_and_plots/freeEnergy.csv` (+ vitals/progress CSVs and PNGs). If the XML exists but freeEnergy.csv is missing, see bug 4.
- Logs are in `<outputDir>/00_drMD_logs/`. A `firstAid/` sub-directory means a crash was caught and retried.

### 5. Restarts (drOperator.skip_resume_or_simulate + OpenMM biasDir)
- On construction, Metadynamics loads every `bias_*.npy` in the step directory written by another object id. So **any rerun in an existing step directory continues from the saved bias**: a checkpoint resume, a first-aid retry, or a rerun from the previous XML (drMD does not delete the directory; the `rmtree` is commented out).
- A resume reloads `checkpoint.chk` and the bias, but `load_simulation_state` resets the step count to 0 and `meta.step` runs the **full** `nSteps` again (same as NVT/NPT; see drmd-run-monitor-recover).
- For a clean rerun, **delete the whole step directory**. Deleting only the XML/CSV leaves the old bias in place.

### 6. Read the free-energy grid with real axes
`meta.getFreeEnergy()` returns `-((T+ΔT)/ΔT) * totalBias` in kJ/mol. Its array shape is `reversed(variables)`, so for two CVs **rows = bias 2 and columns = bias 1**. This matches OpenMM's `Continuous2DFunction` layout `values[i + xsize*j] = f(x_i, y_j)`. Grid node *i* of each CV is at `np.linspace(minValue, maxValue, gridWidth)[i]` (`_addGaussian`; table endpoints are included). The `getFreeEnergy` docstring says `i*(max-min)/gridWidth`, which differs by less than one bin.
```python
fe = load_free_energy_grid("out/Chignolin/06_Metadynamics", "Chignolin_Metadynamics_config.yaml", "06_Metadynamics")
fe["table"]        # DataFrame: index = CV2 values, columns = CV1 values (Series for 1 CV), kJ/mol
fe["axes"], fe["labels"], fe["gridWidths"], fe["warnings"]
plot_free_energy_grid(fe, "freeEnergy_labelled.png")   # heatmap (2 CVs) / line (1 CV), min shifted to 0
```
Pass the config that produced the run. The helper warns if the CSV shape differs from `ceil(5*range/width)` (edited config or wrong step).
Do not use the example's `plot_FEL.py` (bug 6).

## Worked examples
- **Ex5** `ExampleInputs/Worked_Example_5_Metadynamics_of_Alanine_Dipeptide`: ACE-ALA-NME, 5 ns META at 2 fs with two **torsion** CVs (φ: ACE1 C - ALA2 N - CA - C; ψ: ALA2 N - CA - C - NME3 N), -180 to 180, biasWidth 5.73° (≈0.1 rad), height 0.8, biasFactor 10 → 315×315 grid. The input PDB has a **blank chain ID** while the selections use `CHAIN_ID: A`. Confirm that the prepared PDB carries chain A before running (unverified).
- **Ex6** `ExampleInputs/Worked_Example_6_Metadynamics_of_Chignolin`: 10 ns META with two **distance** CVs (ASP3 O - GLY7 N; ASP3 N - THR8 O), 2.7-10 Å, biasWidth 0.5 → 73×73 grid. Each selection entry matches exactly one atom in `Chignolin.pdb`.

## Known bugs / pitfalls (main @ 1bcde0c)

Items marked **Fixed** are fixed on the `agent_skills` branch (and in drMD versions that include it); they still apply to main @ 1bcde0c and older checkouts.
Propose these fixes; do not patch the user's checkout unless asked.
1. **Fixed.** `drConfigTriage.check_simulationInfo` line 556: `allStepsOk *+ metaOptionsOk` is a no-op expression, so META validation errors never fail triage and surface later as runtime KeyErrors. Fix: `allStepsOk *= metaOptionsOk`. The META branch also compares case-sensitively; use `simulationWithDefaults["simulationType"].upper() == "META"`.
2. **Fixed.** `drFirstAid.firstAid_handler` (the second definition, line 105, which wins) decorates `run_metadynamics`. With `firstAidMaxRetries: 0` its loop never runs and it executes `raise "Unknown Error"` (TypeError), **so a META step never runs with first aid disabled**. Fix: `if maxRetries == 0: return simulationFunction(*args, **kwargs)`, and remove the decorator from `run_metadynamics` (drOperator already wraps it). With retries > 0 the two wraps nest, so the worst case is about maxRetries² attempts (static reading).
3. **Partly fixed (frequency is honoured, default 50; choose 500 or more to limit bias-file writes).** `drMeta.run_metadynamics` hard-codes `frequency=50, saveFrequency=50`, so the config `frequency` (500 in both examples) is ignored, and the methods text reports the config value. It also writes the full bias grid every 50 steps: about 40 GB of writes for Ex5 (315², 2.5 M steps) and 4.3 GB for Ex6. Fix: `frequency=metaDynamicsInfo.get("frequency", 500)`, `saveFrequency=` the same value or a multiple of it.
4. `run_metadynamics` writes `<stepName>.xml` before `np.savetxt`. With 3 biases `savetxt` raises `ValueError` (3-D array), which first aid retries; a later drMD run then skips the step because the XML exists and no freeEnergy.csv is ever written. Fix: reject >2 biases in `check_metadynamics_options`, or `np.save` the N-D array, and write the XML last.
5. Validator gaps that reach OpenMM as `ValueError` and therefore trigger pointless first-aid cycles: biasFactor ≤ 1, mixed torsion + non-torsion CVs, minValue ≥ maxValue. Add checks for these to `check_metadynamics_options`. In the same function, a non-dict bias crashes at `bias.get` (AttributeError).
6. `Worked_Example_6/plot_FEL.py` reads with `pd.read_csv(..., skiprows=1)`, which turns the first data row into column names (a 73×73 grid becomes 72×73). It labels ticks with `ax.get_xticks()`, i.e. heatmap cell positions 0.5 ... 72.5, not Å. The shipped `freeEnergy.png` shows exactly this. Use `load_free_energy_grid`.
7. META ignores `heavyProtons` (`createSystem` without `hydrogenMass`) and `temperatureRange` (`sim["temperature"]` KeyError). Do not copy a 4 fs HMR timestep into a META step.
8. RMSD CVs use the 00_prep coordinates as reference (`get_atom_coords_for_metadynamics(prmtop, inpcrd)`), not the end of equilibration. Set `minValue`/`maxValue` with that reference in mind.
