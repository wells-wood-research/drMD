---
name: drmd-config-authoring
description: "Write, edit, template and validate drMD batch config YAMLs (OpenMM/AMBER MD from github.com/wells-wood-research/drMD). Covers every section and key (pathInfo, hardwareInfo, miscInfo, ligandInfo, simulationInfo steps, declaring aftercareInfo), defaults and what drConfigTriage treats as fatal, time strings ('100 ps'), temperature vs temperatureRange, heavyProtons/timestep coupling, YAML anchors and merge keys, and the EM -> restrained NVT -> restrained NPT -> slow-timestep -> equilibration -> production template. Ships a static validator that runs drMD's own check_* functions without OpenMM plus a lint for run-time failures triage misses, and a config generator. Use whenever someone writes or debugs a drMD config.yaml, sees the drMD 'CONFIG ERROR' splash, a KeyError/ValueError from drConfigTriage or drSim.process_sim_data, or asks how long/which timestep/which ensemble to use in drMD."
---

# Writing drMD configs

A drMD run is driven by one batch YAML. `drConfigTriage.validate_config` checks it once. drMD then writes a
per-PDB copy and runs every `.pdb` in `inputDir` through the same `simulationInfo` steps. The checker has blind
spots: some mistakes pass triage and fail hours later in `drSim`, and some valid-looking mistakes crash the
checker itself. Validate statically before every run. The helpers here need only PyYAML and a drMD checkout,
with no OpenMM or AmberTools (`argpass`/`pdbUtils` are stubbed if missing).

Helpers in [`scripts/config_check.py`](scripts/config_check.py): `validate_drmd_config`, `print_drmd_config_report`,
`run_drmd_triage`, `lint_drmd_config`, `parse_drmd_time`, `make_drmd_config`, `write_drmd_config`.
Run them from the drMD repo root, either as a command (`uv run python .claude/skills/drmd-config-authoring/scripts/config_check.py <function> key=value ...`; `--help` lists the functions) or by import (`sys.path.insert(0, ".claude/skills/drmd-config-authoring/scripts")`, then `from config_check import ...`).

## How drMD reads a config (main @ 1bcde0c)

| Stage | Code | Behaviour |
|---|---|---|
| Parse | `drConfigTriage.read_input_yaml` | `yaml.safe_load`; a syntax error prints line/column and `exit(1)`. Anchors and `<<` merge keys work. |
| Defaults | `init_config_defaults` + `{**defaults, **config}` in `validate_config` | Shallow merge: a **missing section** is replaced whole by defaults; keys missing *inside* a section are filled by its `check_*`. `config_defaults.yaml` is never read. |
| Checks | `check_miscInfo` → `check_pathInfo` → `check_hardwareInfo` → `check_membraneInfo` → `check_simulationInfo` → `check_aftercareInfo` → `check_ligandInfo` | Any section not OK → `drSplash.print_config_error` → `exit(1)`. The splash colours a message orange if it contains "default", red otherwise. Colour does not tell you whether a message is fatal (see bug 1). |
| Unknown keys | none | Unknown top-level, step and miscInfo keys are **silently ignored** (only `membraneInfo` rejects them). |
| Per-run config | `drConfigWriter.make_per_protein_config` | Writes `<outputDir>/00_configs/<pdb>_config.yaml` (old one → `.bak`). This copy, with defaults filled in, is what `drOperator.drMD_protocol` runs. It is not re-validated. |
| Batch | `drMD.run_serial` / `run_parallel` | One run per `*.pdb` in `inputDir`. For replicates, copy the PDB under new names. |

## Sections and keys

| Key | Type / allowed | Default | Notes (code) |
|---|---|---|---|
| `pathInfo.inputDir` | existing dir | cwd **only if pathInfo is omitted** | `validate_path`; every `.pdb` is a run. Parameter files (`<RES>.mol2/.frcmod/.lib`) also live here. |
| `pathInfo.outputDir` | path | `<cwd>/outputs` only if pathInfo omitted | Not checked, created. Omitting it uses the default (fatal on main @ 1bcde0c, bug 1). |
| `hardwareInfo.platform` | CUDA / OpenCL / CPU, any case | CPU | Canonicalised in `check_hardwareInfo`. |
| `hardwareInfo.parallelCPU` | int ≥ 1 | 1 | Number of PDBs run concurrently (`run_parallel`). |
| `hardwareInfo.subprocessCpus` | int ≥ 1 | 1 | Sets `OMP_NUM_THREADS`/`OPENMM_CPU_THREADS` (`drMD.manage_cpu_usage_for_subprocesses`). `parallelCPU*subprocessCpus > mp.cpu_count()` is fatal on the machine that runs drMD. |
| `miscInfo.pH` | int/float 0–14 | 7 | pdb2pqr/propka in `drPrep`. Has no effect when the protein already has H (`make_proteinInfo` → `protons`). |
| `miscInfo.firstAidMaxRetries` | int ≥ 0 | 10 | `0` disables the firstAid wrapper (`drOperator.run_simulation`). It never wraps EM. See drmd-run-monitor-recover. |
| `miscInfo.boxGeometry` | cubic / octahedral | cubic | tleap `solvatebox` / `solvateoct` (`drPrep.make_amber_params`). |
| `miscInfo.boxSize` | **int**, Å | 10 | Solvent buffer passed to tleap. `10.0` is fatal. |
| `miscInfo.writeMyMethodsSection` | bool | True | `drMethodsWriter`. |
| `miscInfo.skipPdbTriage` | bool | False | Also skipped if `00_drMD_logs/pdb_triage.log` exists (`drMD.main`). |
| `miscInfo.trajectorySelections` | non-empty list of `{selection: {...}}` | `[{selection: {keyword: all}}]` | Atoms written to `trajectory.dcd`/`trajectory.pdb` (`drSim.init_reporters`). Syntax: drmd-restraints-selections. |
| `miscInfo.nonCanonicalResidueNames` | list | none, unvalidated | See drmd-noncanonical-amino-acids. |
| `ligandInfo` | list of `{ligandName: str, charge: int, protons/mol2/frcmod: bool}` | optional | All five keys are required once the block exists. **Not used at run time**: `make_ligandInfo` re-detects ligands from the PDB, takes mol2/frcmod from file presence in `inputDir` and charge from the mol2 or from `find_ligand_charge` (pH 7.4). See drmd-input-preparation. |
| `membraneInfo` | True or dict | absent | See drmd-membrane. If `simulationInfo` is absent, a default membrane protocol is inserted. |
| `aftercareInfo` | dict | absent | Declare keys only: `endPointInfo{stepNames, removeAtoms}`, `clusterInfo{stepNames, nClusters, clusterBy, removeAtoms, collate}`, `collateVitalsReports` (bool), `removeStepDirs` (list, unvalidated), `removeAllSimulationDirs` (bool, unvalidated, **deletes every step dir** in `drCleanup.directory_cleanup_handler`). |

## simulationInfo steps

Steps run in order. Each starts from the previous step's `<stepName>.xml`, with time and step count reset to 0
(`drSim.load_simulation_state`). All MD uses PME with a 1 nm cutoff, HBonds constraints and
LangevinMiddleIntegrator at 1/ps (`drSim.initialise_simulation`).

| Key | Rule | Default (only when the type is written exactly EM/NVT/NPT) |
|---|---|---|
| `stepName` | required str, no spaces, **unique**. It becomes the step directory. | none (fatal) |
| `simulationType` | `EM`, `NVT`, `NPT`, `META`. **Write it upper case** (bug 2). | NPT |
| `temperature` | positive int K | 300 if neither temperature nor temperatureRange is given |
| `temperatureRange` | list of ints K; not together with `temperature` | none |
| `maxIterations` (EM) | int; `-1` → `minimizeEnergy(maxIterations=0)`, i.e. until converged | -1 |
| `duration` (MD/META) | time string with an **integer** number | none (fatal for NVT/NPT) |
| `timestep` | time string, float allowed | `4 fs` if heavyProtons else `2 fs` |
| `logInterval` | time string | `10 ps` |
| `heavyProtons` | bool | False |
| `restraintInfo` | list. See drmd-restraints-selections. | none |
| `metaDynamicsInfo` (META) | See drmd-metadynamics. | none |

Ensembles: EM → `drSim.run_energy_minimisation`. NVT/NPT → `drSim.run_molecular_dynamics`; NPT adds a 1 bar
`MonteCarloBarostat` (membrane systems: `MonteCarloMembraneBarostat`, `drSim.make_barostat`).
META → `drMeta.run_metadynamics`, which always adds the barostat.

**Time strings** (`check_time_input`, `drSim.process_sim_data`) are `"<number> <unit>"` with exactly one space.
The unit is fs, ps, ns or ms and the number may be fractional (`1.5 ns`); `nSteps = round(duration/timestep)`.
On main @ 1bcde0c `ms` and fractional durations crash `process_sim_data` (bug 6): write `1500 ps` there. The vitals, progress,
DCD and checkpoint reporters all fire every `round(logInterval/timestep)` steps. logInterval therefore sets the
frame count, the trajectory size and how much work a crash can lose.

**temperatureRange** (`drSim.step_simulation`): the step is split into `len(range)` equal plateaus of
`round(nSteps/len)` steps, and `integrator.setTemperature` is called at each plateau. Use it for NVT heating.
In an NPT step the barostat is built with the **first** value (`initialise_simulation` → `make_barostat`).
It is not supported for EM or META, which raise KeyError (lint catches this).

**heavyProtons / timestep**: `heavyProtons: True` passes `hydrogenMass = 4 × 1.00784 amu` to
`prmtop.createSystem` (hydrogen mass repartitioning). Use it with a 4 fs timestep (the default when timestep
is omitted). With timestep ≤ 2 fs, drSim only logs a warning. It is a per-step setting, so a 0.5 fs "slow" step
without HMR can sit between HMR steps. Never set it on EM (KeyError on `sim["timestep"]`). META ignores it
(`drMeta` builds the System without `hydrogenMass`), so keep META at ≤ 2 fs.

## Workflow

1. **Start from a template**:
   ```python
   cfg = make_drmd_config("/abs/inputs", "/abs/outputs", protocol="standard", platform="CUDA",
                          productionDuration="100 ns", restrainKeywords=["protein", "ligand"])
   write_drmd_config(cfg, "my_config.yaml")   # restraints written once as &equilibrationRestraints
   ```
   | protocol | Steps (from the worked examples) |
   |---|---|
   | `standard` (WE1/WE2) | 01 EM(-1) → 02 NVT 100 ps 4 fs HMR, restrained k=1000 → 03 NPT, same → 04 NPT 10 ps **0.5 fs** no HMR, unrestrained → 05 NPT 5 ns 4 fs HMR → 06 NPT production 4 fs HMR, log 50 ps |
   | `heating` (PETase/WE9 style) | EM → NVT 125 ps 1 fs `temperatureRange [50..T]` restrained → NPT 250 ps 2 fs restrained → slow 0.5 fs → equilibration → production |
   | `quick_test` | standard with 10–20 ps steps on CPU, a smoke test before committing GPU hours |
   | `em_only` (WE3) | one EM step |
   Absolute paths are safest: the defaults depend on the cwd at launch.
2. **Edit**. Keep the ladder: minimise → restrain solute while the water relaxes (NVT, then NPT for density)
   → release restraints at a small timestep → unrestrained equilibration → production. Prefix stepNames with
   numbers. Run 2–3 replicate PDB copies.
3. **Share repeated blocks with anchors** (README "Advanced YAML-ing"). Any unknown top-level key can hold one.
   Merge keys also pass triage (tested):
   ```yaml
   equilibrationRestraints: &eqR
     - {restraintType: position, parameters: {k: 1000}, selection: {keyword: protein}}
   mdDefaults: &md {simulationType: NPT, timestep: 4 fs, heavyProtons: True, temperature: 300, logInterval: 10 ps}
   simulationInfo:
     - {stepName: 01_EM, simulationType: EM, maxIterations: -1}
     - {<<: *md, stepName: 02_NVT, simulationType: NVT, duration: 100 ps, restraintInfo: *eqR}
     - {<<: *md, stepName: 03_slow, timestep: 0.5 fs, heavyProtons: False, duration: 10 ps}
   ```
4. **Validate** (run this on every new or edited config):
   ```python
   res = validate_drmd_config("my_config.yaml", drmdSrc="/path/to/drMD")  # repo or src/; "" = lint only
   print_drmd_config_report(res)          # showNotes=False hides defaults/INFO
   ```
   `res["sections"]` is drMD's own verdict, from the real `check_*` functions in `validate_config` order. A
   section that is `CRASH` would give a traceback instead of the splash. `res["lint"]` holds run-time failures
   and silent misbehaviour that triage misses. Fix every FATAL, CRASH and ERROR, and read every WARN. Use
   `checkPaths=False` when validating a config written for another machine. `cpuCount=N` emulates the CPU
   count of the target node.
5. **After launching**, open `<outputDir>/00_configs/<pdb>_config.yaml` to see the effective steps with
   defaults filled in, e.g. which timestep a step actually got. For monitoring and restarts, see
   drmd-run-monitor-recover. Renaming or reordering steps changes what is skipped or resumed
   (`drOperator.skip_resume_or_simulate`).

## Known bugs/pitfalls in config handling (main @ 1bcde0c)

Items marked **Fixed** are fixed on the `agent_skills` branch (and in drMD versions that include it); they still apply to main @ 1bcde0c and older checkouts.

Patching the user's drMD checkout changes their code, so propose these fixes and apply them only when asked.
The lint flags each one; when `validate_drmd_config` is given `drmdSrc`, findings for bugs fixed in that checkout are downgraded to INFO (`detect_drmd_fixes`).

1. **Partly fixed (a missing outputDir now uses the default; a missing inputDir is still fatal, by design).** `check_pathInfo`: a `pathInfo` block without `outputDir` (or `inputDir`) sets `pathInfoOk = False`, but
   the message reads "Automatic Default Used!", so the splash shows orange and drMD still exits. Worked
   Example 4's own config fails this way. Fix: delete `pathInfoOk = False` in both default branches.
2. **Fixed.** `check_simulationInfo` validates `simulationType.upper()` but branches on exact `"NVT"/"NPT"/"EM"`.
   `NpT`/`npt`/`em` skip the duration/timestep/logInterval/maxIterations checks and defaults, so missing keys
   become KeyErrors in `drSim.process_sim_data`. An `em` step also gets wrapped in firstAid
   (`run_simulation` compares `== "EM"`). WE1/2/5/6/7 use `NpT` and only work because they spell out every
   key. Fix: `simulation["simulationType"] = simulationType.upper()` in `check_shared_simulation_options`.
3. **Partly fixed (META errors are now fatal; META still gets no timestep/logInterval defaults).** `check_simulationInfo`: `allStepsOk *+ metaOptionsOk` (typo for `*=`) makes every META error non-fatal.
   META steps also get no timestep/logInterval defaults.
4. **Fixed.** `check_restraintInfo` writes `disorders["restraintInfo"][...]` before creating that dict. An invalid
   restraint gives `KeyError: 'restraintInfo'` unless an earlier restraint in the same step was valid. Fix:
   `disorders.setdefault("restraintInfo", {})` at the top.
5. **Fixed.** `check_ligandInfo`: an entry without `ligandName` gives `KeyError: 'ligand_0'`. Fix: create
   `ligandInfoDisorders[ligandName] = {}` in that branch too.
6. **Fixed.** Time strings: triage accepts `ms` and fractional durations. `process_sim_data` has no `ms` and uses
   `int()` for the duration. Fix: add `"ms"` to `timescale` and use `float(durationData[0])`.
7. `check_shared_simulation_options`: a float temperature is fatal, but the following `if/else` overwrites
   the message with None (shown green); `temperature: 0` is treated as missing (truthiness); a non-list
   `temperatureRange` crashes on `len()`. Fix: `elif temperature < 0` and `is None` tests.
8. **Partly fixed (the aftercareInfoOk typo; the skipPdbTriage message key is not).** `check_miscInfo` files a bad `skipPdbTriage` under the `boxGeometry` key. `check_aftercareInfo` sets
   `afterCareInfoOk` (typo), so a non-bool `collateVitalsReports` is not fatal.
9. **Partly fixed (`all` now works as a wildcard; lists are still rejected).** `check_selection` rejects list `RES_ID`/`RES_NAME`, which `drSelector.get_atom_indexes` supports. It
   accepts `RES_NAME: all`, but drSelector only treats `"_"` as the wildcard, so `all` matches nothing.
10. EM with `heavyProtons: True` (KeyError `timestep`) or with `temperatureRange` (KeyError `temperature` in
   `run_energy_minimisation`). META with `temperatureRange` (KeyError).
11. README drift: the EM/NVT examples use `type:`/`temp:`. Both are ignored, so "EM" becomes an NPT step and
   fails for lack of duration. The heading says `heavyAtoms` instead of `heavyProtons`. The README says the
   outputDir default is `inputDir/outputs`; the code uses `<cwd>/outputs`. WE4's README listing shows step 06
   with HMR/4 fs, but the config omits heavyProtons, so it actually runs at 2 fs. The PETase demo repeats
   stepName `015_energy_minimisation`, so the second step is skipped.
12. Per-run configs are regenerated from the batch config on every launch (`make_per_protein_config`
   renames the old one to `.bak`). Hand edits to `00_configs/*.yaml` are lost; edit the batch YAML instead.

Verified statically: the checker results come from running drMD's own `drConfigTriage` (main @ 1bcde0c) on all
12 ExampleInputs YAMLs and synthetic fixtures. OpenMM, AmberTools and tleap were not available, so the
run-time failures (KeyError/ValueError in drSim/drMeta) are inferred from reading the code. They are
**unverified by execution**.
