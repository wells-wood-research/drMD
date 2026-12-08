---
name: drmd-run-monitor-recover
description: "Run drMD (OpenMM/AMBER MD pipeline, github.com/wells-wood-research/drMD) and keep it running: launching from the CLI or from Python, parallelCPU/subprocessCpus budgeting, CPU/CUDA/OpenCL platform choice, the exact output tree, logs and progress files, how restarts skip/resume/rerun steps, what firstAid crash recovery really does, and deciding whether a run succeeded even though drMD exits 0. Includes run_status(), which walks an output directory and reports each run and step (prepped, done, resumable, will rerun, firstAid retries, log and leap.log errors). Use when starting, monitoring, restarting or debugging a drMD batch; when a run 'finished' but outputs are missing; on 'Particle coordinate is NaN', 'Max retries reached', 'PREPARATION STEP FAILED', 'SIMULATIONS BOTCHED', tleap/leap.log errors, CUDA platform errors; or when asked 'is my drMD run done / where did it stop / how do I restart it'."
---

# Running, monitoring and recovering drMD runs

drMD runs every `.pdb` in `pathInfo.inputDir` through prep (pdb2pqr, tleap) and then through the `simulationInfo` steps. The step loop is restartable: drMD decides what to do with each step from the files on disk. Most failures are caught and logged, and the process still exits 0, so judge success from the output tree, not from the exit code. Everything below was read from `src/` at main @ 1bcde0c. It was checked statically: AmberTools and OpenMM are not installed on the authoring host, so drMD was not run.

Helpers in [`scripts/run_status.py`](scripts/run_status.py): `run_status`, `print_run_status`, `plan_hardware`, `scan_drmd_log`, `scan_leap_log`, `read_progress`, `step_status`, `prep_status`.
Run them from the drMD repo root, either as a command (`uv run python .claude/skills/drmd-run-monitor-recover/scripts/run_status.py <function> key=value ...`; `--help` lists the functions) or by import (`sys.path.insert(0, ".claude/skills/drmd-run-monitor-recover/scripts")`, then `from run_status import ...`).
Related skills: drmd-install (environment, `drDependencies`), drmd-config-authoring (YAML keys), drmd-input-preparation, drmd-restraints-selections, drmd-metadynamics, drmd-membrane, drmd-noncanonical-amino-acids, drmd-developer-guide.

## How a drMD run executes (main @ 1bcde0c)

| Stage | Code | Behaviour that matters for running |
|---|---|---|
| Entry | `drMD.main` | Reads `--config` (argpass) only when run as a script; as a module it uses `main(batchConfigYaml)`. |
| Validation | `drConfigTriage.validate_config`, `check_hardwareInfo` | Defaults: `parallelCPU: 1`, `subprocessCpus: 1`, `platform: CPU`, `firstAidMaxRetries: 10`. Rejects `parallelCPU*subprocessCpus > mp.cpu_count()`. Platform case-insensitive (CUDA/OpenCL/CPU). |
| Tools | `drDependencies.set_up_tool_paths`, `check_dependencies` | `sys.exit(1)` with install hints if a needed tool is missing (see drmd-install). |
| PDB triage | `drPdbTriage.pdb_triage` | Writes `00_drMD_logs/01_pdbTriage.log`; any problem → `exit(1)`. Skipped with `miscInfo.skipPdbTriage: True`. |
| Threads | `drMD.manage_cpu_usage_for_subprocesses("ON", n)` | Sets `OMP_NUM_THREADS` and `OPENMM_CPU_THREADS` = `subprocessCpus` for the whole process (inherited by workers). |
| Dispatch | `run_serial` (`parallelCPU == 1`) / `run_parallel` | Parallel: PDBs sorted, `np.array_split` into `parallelCPU` batches, `tqdm.process_map` with one bar per worker. Serial order = `os.listdir` order. |
| Per-run config | `drConfigWriter.make_per_protein_config` | Writes `00_configs/<pdb>_config.yaml`; an existing one is renamed `.yaml.bak` first. |
| Prep | `drPrep.prep_protocol`, `choose_to_skip_prep` | Skipped when `.prmtop`, `.inpcrd` and `*_solvated.pdb` all exist in `00_prep/WHOLE` (runs with ligands) or `00_prep/PROT` (otherwise). |
| Step loop | `drOperator.run_simulation`, `skip_resume_or_simulate` | See *Restart semantics*. Platform from `choose_platform` (`Platform.getPlatformByName`); no device index or precision property is set. |
| Wrappers | NVT/NPT: `firstAid_handler(monitor_progress(check_up(run_molecular_dynamics)))`; META: same as NVT/NPT (on main @ 1bcde0c firstAid was applied twice, bug 3); EM: no firstAid, no check-up | firstAid is only added when `firstAidMaxRetries > 0`. |
| Failure | `run_serial`/`per_core_worker` catch `Exception` per run → `handle_exceptions` → `drSplash.print_botched` at the end | Printed to the terminal only (not to a log file). |

## Workflow

### 1. Preflight

- Use **absolute** `inputDir`/`outputDir`. `drPrep` calls `os.chdir` into prep dirs (`prepare_protein_structure`, `make_amber_params`), and nothing converts config paths with `abspath`, so relative paths resolve against the wrong directory after the first prep (inferred from code, not run). All worked-example configs use absolute paths.
- Only the systems to simulate may be `.pdb` files in `inputDir`. The ncAA mol2/frcmod/lib files can stay there.
- Budget the hardware:
  ```python
  plan_hardware("my_config.yaml")            # counts PDBs in inputDir
  # WE3 (29 PDBs, parallelCPU 16, CUDA) on 32 cores -> pdbs_per_worker [2]*13+[1]*3,
  #   problem: 'all 16 workers share the default GPU ...'
  # same on 8 cores -> 'parallelCPU*subprocessCpus=16 > 8 cores: config triage rejects this'
  ```
  On CPU, use `parallelCPU × subprocessCpus ≤ cores` (enforced). On one GPU, `parallelCPU > 1` runs several contexts on the same device. On a multi-GPU node, start one drMD per GPU with `CUDA_VISIBLE_DEVICES` and separate input/output dirs.
- Platform: the CUDA platform must be registered in the OpenMM build. drmd-install covers the `cuda12` extra and the conda PTX/driver mismatch. Check with `python -c "import openmm; print([openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())])"`.

### 2. Launch

From the drMD repo root (uv owns the environment, see drmd-install). Capture stdout, because the end-of-batch failure summary is printed only there:
```bash
uv run python src/drMD.py --config /abs/path/config.yaml > drMD_stdout.log 2>&1 &     # or nohup / sbatch
```
From Python (e.g. a notebook), with `src/` on the path:
```python
import os, sys; sys.path.insert(0, "/path/to/drMD/src"); cwd = os.getcwd()
import drMD
try:
    drMD.main("/abs/path/config.yaml")
except SystemExit as e:          # config/triage/dependency/prep failures call exit(1)
    print("drMD stopped:", e.code)
finally:
    os.chdir(cwd)                # drPrep changes the working directory
```
`main` also replaces root-logger handlers (`drLogger.setup_logging`) and sets the thread environment variables. Run it in a subprocess when the host process matters.

### 3. Output tree (names from code)

```
<outputDir>/
  00_configs/<pdb>_config.yaml[.bak]          make_per_protein_config
  00_drMD_logs/01_pdbTriage.log               pdb_triage
               <pdb>_prep.log                 drPrep.set_up_logging (+ tleap/pdb2pqr stdout, stderr)
               <pdb>_simulations.log          drOperator.run_simulation (progress, firstAid, errors)
               aftercare.log                  drMD.main (post-run)
  00_membrane_inputs/  01_ligand_parameters/  (membrane / ligand runs)
  <pdb>/00_prep/PROT/   PROT.pdb, PROT_protonated.pdb, TLEAP.in, leap.log, <pdb>.prmtop/.inpcrd/_solvated.pdb
               IONS/IONS.pdb  <LIG>/          split_input_pdb (ions / each ligand)
               WHOLE/   merged system + tleap outputs when ligands OR ions exist
  <pdb>/<stepName>/  <stepName>.xml           final state = "step done"
               <pdb>.pdb                      endpoint (EM and MD)
               trajectory.dcd, trajectory.pdb, checkpoint.chk   (MD/META; init_reporters)
               progress_report.csv, vitals_report.csv  -> 00_reporters_and_plots/ after check-up (tidy_up moves all .csv/.png)
               vitals_report.pdf (needs weasyprint), freeEnergy.csv (META, also moved)
               firstAid/firstAid_step_EM_<n>/, firstAid_step_NpT_<n>/; *_partial_<n>.{csv,dcd,chk}
```
`00_AutoMethods`, `00_collated_pdbs`, `00_clustered_pdbs` and `00_vitals_reports` are aftercare outputs, which are out of scope here. Aftercare `removeAllSimulationDirs` / `removeStepDirs` delete run and step dirs after the batch (`drCleanup.directory_cleanup_handler`).

### 4. Monitor

- Live progress: `<step>/progress_report.csv` (OpenMM StateDataReporter: `#"Progress (%)"`, `Speed (ns/day)`, `Elapsed Time (s)`, `Time Remaining`). The `monitor_progress_decorator` thread polls it every 3 s and logs a line to `<pdb>_simulations.log` whenever the value changes. `read_progress(stepDir)` returns the last row and the file age.
- Whole batch at once:
  ```python
  st = run_status("/abs/outputDir", "/abs/config.yaml")   # config optional; per-run configs in 00_configs are preferred
  print_run_status(st)
  ```
  Each run gets a verdict: `complete`, `stopped_at:<step>`, `running_or_stalled:<step>` (progress file updated < 10 min ago), `failed_in_prep`, `not_started`, or `removed_by_aftercare`. Each step gets a state: `done`, `done_checkup_incomplete`, `resumable`, `will_rerun` or `not_started`, plus firstAid attempts, partial files, the error lines from the logs, leap.log problems, and warnings for the known bugs below.

### 5. Judge success (drMD exits 0 after a failed run)

`exit(1)` happens only for config/YAML errors, triage problems, missing dependencies and **any failed prep subprocess** (`drSplash.print_prep_failed`, which in serial mode stops the remaining batch). A simulation failure is caught per run, and `main` still prints "Simulations Complete!". A run succeeded when:
1. its `00_prep/<PROT|WHOLE>/` has prmtop, inpcrd and `*_solvated.pdb`, and leap.log's last session ends `Exiting LEaP: Errors = 0`;
2. every step dir has `<stepName>.xml`;
3. every non-EM step has `00_reporters_and_plots/` (otherwise the check-up failed after the XML was written);
4. `<pdb>_simulations.log` has no `Error running simulation`, `Unexpected Error for`, `Max retries reached` or `Error running checkup`.
`run_status` checks all four.

### 6. Restart semantics (`skip_resume_or_simulate`)

Rerun the same command with the same config. For each step, in order:

| On disk | Action |
|---|---|
| `<step>/<step>.xml` | **skip**; the XML becomes the next step's start state |
| `<step>/checkpoint.chk` (no XML) | **resume**: `rename_out_files` → `*_partial_<k>` (k = number of .dcd files), load checkpoint |
| step dir without either | **rerun** from the previous step's XML (the dir is not deleted) |
| no step dir | run from the previous step's XML (step 0: `saveFile=None`) |

- To force a step to rerun, delete its dir **and the dirs of all later steps** (later steps with an XML are otherwise skipped and keep stale states). To re-parameterise, delete `<pdb>/00_prep`, which invalidates every step.
- A resume is not a continuation. `drSim.load_simulation_state` resets time and step count to 0, and the step then runs its full `nSteps` from the checkpoint coordinates.
- An EM step never writes a checkpoint. It always starts from the prmtop/inpcrd coordinates (`run_energy_minimisation` → `setPositions(inpcrd.positions)`), so put EM first only.

### 7. firstAid (effective code: the second `firstAid_handler`, `drFirstAid.py:105`)

On `OpenMMException` or `ValueError` from an NVT/NPT/META step, `run_first_aid_protocol` renames `.dcd/.csv/.chk` in the step dir to `*_partial_<n>` and reads the crash step from the renamed checkpoint (`get_nsteps_at_crash`, which returns 0 if it cannot load it). It then runs, in `<step>/firstAid/`, an EM (`firstAid_step_EM_<n>`, max 1000 iterations, from the **original inpcrd coordinates**), followed by a 100 ps NPT at 10 K with a 0.1 fs timestep (`firstAid_step_NpT_<n>`, **10⁶ steps**: slow). It then reduces `sim["nSteps"]` by the crash step and calls the step again. On success, `drSplicer.merge_partial_outputs` concatenates the partial CSVs and DCDs. Other exception types are re-raised at once. Errors that are not numerical (a CUDA failure, a bad duration string) also surface as `OpenMMException`/`ValueError`, and firstAid retries them anyway. Read the first error in the log, not the last.
Set `firstAidMaxRetries: 0` while debugging a setup so that errors surface immediately; on main @ 1bcde0c this makes every META step fail (bug 3).

### 8. Diagnose common failures

| Symptom (where) | Likely cause / action |
|---|---|
| "PREPARATION STEP FAILED", tail of leap.log printed, exit 1 | `scan_leap_log("<pdb>/00_prep/<PROT|WHOLE>/leap.log")`: "does not have a type"/"Unknown residue" → missing ligand/ncAA params (drmd-noncanonical-amino-acids, drmd-input-preparation). pdb2pqr failure → see `<pdb>_prep.log` "Command error output". |
| `Expected output ... not found for System Parameterisation with TLEAP` | tleap exited 0 but wrote no prmtop; same leap.log check. |
| `Particle coordinate is NaN` → firstAid → "Max retries reached" | Clashes or a too-large step: keep EM first, restrain during heating, use 0.5–1 fs after restraint release (WE1 `04_NpT_slowTimeStep`), use `heavyProtons` only with 4 fs. Lower restraint `k` if the NaN appears at restraint release. |
| `There is no registered Platform called "CUDA"` (every run fails at the same place) | Wrong OpenMM build/extra; drmd-install. `CUDA_ERROR_UNSUPPORTED_PTX_VERSION` = toolkit newer than the driver. |
| `Error running checkup: ...` after a step's XML exists | MDAnalysis/plotting failed in `drCheckup.check_vitals`. The state is fine; the step is skipped on rerun and lacks plots. A `backbone` RMSD is computed on `trajectory.pdb`, so trajectorySelections without protein backbone probably fail here (unverified). |
| `TypeError` in `load_simulation_state` on step 0 | First step is not EM. |
| `invalid literal for int()` in `process_sim_data` | `duration` with a decimal (`1.5 ns`) passes triage but is parsed with `int()`; firstAid then retries it. Use integers (`1500 ps`). |
| "In Function: run_serial" in the botched summary | Misleading (bug 4); read the first line of "Full Debug Traceback". |

## Known bugs on the run path (main @ 1bcde0c)

Items marked **Fixed** are fixed on the `agent_skills` branch (and in drMD versions that include it); they still apply to main @ 1bcde0c and older checkouts.

Patching the user's drMD changes their code, so propose these fixes and apply them only when asked.

1. `drFirstAid.firstAid_handler` (2nd def): `retries` is incremented in `run_first_aid_protocol` **and** by `retries += 1` in the loop, so `firstAidMaxRetries: 10` gives 5 attempts (partials `_1,_3,_5…`). Fix: drop the loop's `retries += 1`.
2. Same function: the firstAid save file is assigned to a local `saveFile` and never put into `kwargs["saveFile"]`, so every retry restarts from the **original** start state (with fewer steps). The firstAid EM/NPT output is discarded. Fix: `kwargs["saveFile"] = saveFile` after `run_first_aid_protocol`.
3. **Fixed.** `drMeta.run_metadynamics` is decorated with `@drFirstAid.firstAid_handler()`, and `drOperator.run_simulation` wraps it again, so META retries nest. With `firstAidMaxRetries: 0` the inner wrapper never calls the step: its `while` loop is skipped, and it ends with `raise "Unknown Error"` (a `TypeError`). **Every META step therefore fails when firstAidMaxRetries is 0.** Fix: remove the decorator in drMeta, and replace the string raise with `raise RuntimeError(...)`.
4. **Partly fixed (scriptName is set when there is no traceback; the frame choice and splitting are not).** `drMD.handle_exceptions`: `tb.reverse()` followed by `tb[-1]` reports the outermost frame (`run_serial`, seen in a real captured log). `drSplash.print_botched` splits frames on `"in"` and truncates names (`run_energy_m`, `restra`). If the traceback is empty, `scriptName` is unbound. Fix: `last_frame = tb[0]`, and split on `" in "`.
5. `drPrep.choose_to_skip_prep` looks in `PROT` for runs without a ligand, but `no_ligand_prep_protocol` builds in `WHOLE` when the PDB has ions. Prep then reruns on every restart. Fix: check `WHOLE` first if it holds a prmtop.
6. `drMD.main` skips triage if `00_drMD_logs/pdb_triage.log` exists, but `pdb_triage` writes `01_pdbTriage.log`, so triage always reruns. Fix: use one name.
7. **Fixed.** `drOperator.run_simulation`: the resume log line uses `stepName`, which is assigned only in the skip branch. It logs the previous step's name, or raises `UnboundLocalError` when the first step is resumed. Fix: `stepName = sim["stepName"]` at the top of the loop.
8. Resume plus check-up: after a resume, `find_vitals_files` merges partials. `drSplicer.fix_merged_vitals` then assigns a time range sized `duration/logInterval` to a longer table, which probably raises `ValueError` (unverified). Its step column is `ps × logInterval`, not steps, and `int(logInterval*timestep_ps)` becomes 0 when a report interval is < 1 ps (`range` step 0). `merge_partial_reports` sorts names as strings (`_10` before `_2`).
9. **Fixed.** `drMD.run_parallel`: when `BrokenProcessPool` is caught, `botchedSimulations` is unbound (NameError). Failed runs do not advance the worker's progress bar.
10. `drPrep.make_amber_params` runs `"tleap -f TLEAP.in > TLEAP.out".split()` without a shell, so `>` is passed to tleap as an argument. Rely on `leap.log` and the prep log, not `TLEAP.out` (whether tleap tolerates the extra arguments is unverified).
11. **Fixed.** `drSim.process_sim_data` parses `duration` with `int()`, and its unit table has no `ms`, but `check_time_input` accepts decimals and `ms`.
