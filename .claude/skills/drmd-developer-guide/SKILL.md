---
name: drmd-developer-guide
description: "Guide for agents MODIFYING drMD's source code (OpenMM/AMBER MD pipeline, github.com/wells-wood-research/drMD): architecture and call graph, per-run data flow (batch config -> 00_configs/<pdb>_config.yaml -> drOperator), code conventions (camelCase, FilePath/DirectoryPath, drLogger, drSplash error screens, os.chdir in drPrep), step-by-step how-tos for adding a config key, an optional-dependency feature (drDependencies.FEATURES + pyproject extra), a simulation type, a selection keyword or a restraint type, how to test without a test suite, repo traps, the branch/PR workflow, and a consolidated known-bugs list with proposed fixes. Includes static helpers: a config-key auditor (keys read vs keys validated in drConfigTriage), a call-graph builder and a bug-pattern lint. Use whenever an agent edits, reviews, refactors or debugs drMD code, writes a drMD PR, adds a feature/config option, or asks where something happens in drMD."
---

# Changing drMD's code

drMD is a script-style package run from the repo (`uv run python src/drMD.py --config x.yaml`); modules import each
other as `from Surgery import drPrep`, so `src/` must be on `sys.path`. There is no test suite, and drMD can exit 0
after a failed run, so every change needs a static check, a short real run and an output check.
**`src/` is the only source of truth** (see Repo traps). Everything below was read from main @ 1bcde0c; AmberTools/
OpenMM were not available when this was written, so runtime behaviour is inferred from code unless marked as tested.

Helpers in [`scripts/code_audit.py`](scripts/code_audit.py): `load_drmd_sources(repoDirOrTarball)`, `audit_config_keys` / `print_config_audit`,
`build_call_graph` / `print_call_tree`, `lint_drmd_sources` / `print_lint`, `scan_key_accesses`, `flatten_keys`.
Run them from the drMD repo root, either as a command (`uv run python .claude/skills/drmd-developer-guide/scripts/code_audit.py <function> key=value ...`; `--help` lists the functions) or by import (`sys.path.insert(0, ".claude/skills/drmd-developer-guide/scripts")`, then `from code_audit import ...`).
Run all three checks before and after a change and compare the outputs.
These skills cover the user side, so do not repeat their content here: drmd-install, drmd-config-authoring, drmd-input-preparation,
drmd-run-monitor-recover, drmd-restraints-selections, drmd-metadynamics, drmd-membrane, drmd-noncanonical-amino-acids.

## Architecture (main @ 1bcde0c; 23 modules, 235 top-level functions)

| Package | Module | Role | Entry points |
|---|---|---|---|
| (root) | drMD | CLI and batch driver | `main`, `run_serial`, `run_parallel` → `per_core_worker`, `handle_exceptions` |
| Triage | drConfigTriage | YAML read, defaults, validation | `validate_config` → `check_miscInfo/pathInfo/hardwareInfo/membraneInfo/simulationInfo/aftercareInfo/ligandInfo`; `read_config` (per-run, **no validation**) |
| Triage | drConfigWriter | writes per-run config | `make_per_protein_config`, `make_proteinInfo`, `make_ligandInfo` (auto-detects ligands) |
| Triage | drPdbTriage | PDB sanity checks | `pdb_triage` (exits via `drSplash.print_pdb_error`) |
| Surgery | drOperator | per-run protocol | `drMD_protocol` → `drPrep.prep_protocol` + `run_simulation` (skip/resume, platform, firstAid wrap) |
| Surgery | drPrep | split PDB, protonate, ligand params, tleap | `prep_protocol` → `ligand_prep_protocol` / `no_ligand_prep_protocol` → `make_amber_params`; `run_with_log` |
| Surgery | drSim | OpenMM system, EM, NVT/NPT | `initialise_simulation`, `make_barostat`, `process_sim_data`, `run_energy_minimisation`, `run_molecular_dynamics` |
| Surgery | drMeta | well-tempered metadynamics | `run_metadynamics`, `gen_*_bias_variable` |
| Surgery | drRestraints | custom-force restraints | `restraints_handler` → `create_{position,distance,angle,torsion}_restraint`, `clear_all_restraints` |
| Surgery | drFirstAid | crash recovery decorator | `firstAid_handler` (**defined twice; the 2nd wins**), `run_first_aid_protocol` |
| Surgery | drMembrane | bilayer build | `prepare_membrane_inputs`, `build_membrane_system`, `orient_protein` |
| ExaminationRoom | drLogger / drCheckup / drCleanup / drClusterizer | logging + progress thread; per-step vitals decorator; aftercare | `setup_logging`, `log_info`, `monitor_progress_decorator`; `check_up_handler`; `clean_up_handler` |
| UtilitiesCloset | drDependencies | optional-feature registry | `FEATURES`, `set_up_tool_paths`, `check_dependencies`, `report` |
| UtilitiesCloset | drSelector / drListInitiator | selections; canonical name sets | `get_atom_indexes`, `slice_pdb_file`; `get_amino_acid_residue_names`, ... |
| UtilitiesCloset | drSplash / drMethodsWriter / drSplicer / drFixer / drCustomClasses | screens; methods text; merge partial outputs; renumbering; type aliases | `print_*`; `methods_writer_protocol`; `merge_partial_outputs`; `reset_chains_residues` |

Decorator stacks matter when you add a step function. `drSim.run_molecular_dynamics` = `monitor_progress_decorator(check_up_handler(fn))`.
`drOperator.run_simulation` wraps every non-EM step in `drFirstAid.firstAid_handler()` when `firstAidMaxRetries > 0`.
`drMeta.run_metadynamics` is also decorated with `firstAid_handler` itself, so it is wrapped twice (see the bugs).
`print_call_tree(build_call_graph(S), "drOperator.run_simulation", 2)` prints the current tree. From the command line, `uv run python .claude/skills/drmd-developer-guide/scripts/code_audit.py run_all_audits` runs the key audit, lint and a call tree in one go.

## Per-run data flow and the config hand-off

1. `drMD.main` → `drConfigTriage.read_input_yaml` → `validate_config`. The defaults are merged shallowly (`{**defaults, **config}`), so the
   validated config also carries a junk `simInfo` key. Each `check_*` function returns `(config, disorders, ok)`. A disorder string
   containing "default" prints orange, anything else prints red (`drSplash.print_config_error`, which calls `exit(1)`).
2. `drDependencies.set_up_tool_paths()` + `check_dependencies(batchConfig)` (exits 1 with install hints).
3. If `membraneInfo` is set: `drMembrane.prepare_membrane_inputs` repoints `pathInfo.inputDir` to `<out>/00_membrane_inputs`.
4. `drPdbTriage.pdb_triage`, unless `skipPdbTriage` (see bug: the skip-if-log-exists check never matches).
5. Per PDB: `drConfigWriter.make_per_protein_config` writes `<out>/00_configs/<pdb>_config.yaml` (it backs up an old one as `.bak`) with
   **only** `pathInfo` (rebuilt: `inputDir, inputPdb, outputDir=<out>/<pdb>, outputName`), `hardwareInfo`, `proteinInfo` (generated),
   `simulationInfo`, `miscInfo`, plus `ligandInfo` (**auto-detected from the PDB; the batch `ligandInfo` is validated but ignored**) and
   `membraneInfo`. Any other top-level section (e.g. `aftercareInfo`, or a new one you add) does **not** reach the run.
6. `drOperator.drMD_protocol(runYaml)` re-reads it with `read_config` (no validation) → `drPrep.prep_protocol` → `run_simulation`.
   Each step function is called with keyword arguments only: `prmtop, inpcrd, sim, saveFile, outDir, platform, refPdb, config`.
   It must return the path of `<outDir>/<stepName>/<stepName>.xml`. The decorators read `kwargs["sim"]`, `kwargs["config"]` and `kwargs["outDir"]`.
7. After all runs: `drMethodsWriter.methods_writer_protocol` (reads the `00_configs/*.yaml` files, not the batch config), then `drCleanup.clean_up_handler(batchConfig)`.

Per-run failures raise into `run_serial`/`per_core_worker`, which catch `Exception`, collect the error and print `drSplash.print_botched`.
The process still exits 0. drSplash screens call `exit(1)`, and `SystemExit` is not an `Exception`, so a prep failure (`run_with_log` → `print_prep_failed`) ends the **whole batch** with exit code 1.

## Conventions to follow

- camelCase variables and keys; snake_case functions; `## comment` banners; type hints with `FilePath`/`DirectoryPath` from
  `UtilitiesCloset.drCustomClasses`. These are classes but are only used as annotations (never instantiated), so treat them as `str`.
- Logging: `drLogger.setup_logging(<out>/00_drMD_logs/<name>.log)` replaces **all** root handlers, so the last caller wins (prep log,
  then `<prot>_simulations.log`). Write messages with `drLogger.log_info(msg, printToTerminal=False, persist=False)`.
- User-facing fatal errors: add a `drSplash.print_*` screen ending in `exit(1)` only for batch-level problems. Inside a run, raise an exception instead,
  so that `handle_exceptions` records it and the other PDBs still run.
- `os.chdir`: `drPrep.find_ligand_charge`, `prepare_ligand_parameters`, `prepare_protein_structure` and `make_amber_params` change the process cwd,
  and it is never restored. Build every path with `p.join(<absolute dir>, ...)`; never rely on cwd or relative config paths after prep.
- External programs: `drPrep.run_with_log(cmdStr|list, stepName, expectedOutput, debugFile)` does `command.split()` with no shell.
  Pass a list when paths may contain spaces (e.g. OneDrive paths), and never use `>` (see bugs).
- Enumerations: compare `.upper()`ed values. The validator accepts any case, but several consumers compare exactly (see bugs).

## How-to: add a config key end to end

1. **Default**: add it to `init_config_defaults` (or `get_membrane_defaults` for membraneInfo). Ignore `src/Triage/config_defaults.yaml`; nothing reads it.
2. **Validation**: in the matching `check_*`, add a block that sets `disorders[key]` to `None` (ok), to a string containing "default" (default used) or to an error string with `ok=False`.
   Write the default into `config` there too: the top-level merge is shallow, so a missing key inside a section is filled only by this code.
   For step keys use `check_shared_simulation_options` or `check_nvt_npt_options`/`check_em_options`/`check_metadynamics_options`.
3. **Hand-off**: keys in existing sections pass through automatically. A new top-level section must be added to `runConfig` in `make_per_protein_config`.
4. **Consumer**: read it with `config["section"]["key"]` (validated, so it is present) at the call site; for step keys use `sim["key"]`.
   If you derive per-step values, do it in `drSim.process_sim_data`, which guards on `sim["processed"]`.
5. **Methods text**: add a sentence in `drMethodsWriter` (`write_per_step_simulation_methods`, `write_solvation_charge_balance_methods`, ...) when the key changes the science.
   Reference only keys that are guaranteed to exist (the `metaDynamicsInfo["frequency"]` lookup there is a live bug).
6. **README**: add a `### :anatomical_heart: <key>` section under the section's `## :brain:` heading with `<a id="...">`, type, default and an example.
7. **Example**: add it to one ExampleInputs config.
8. **Check**: `print_config_audit(audit_config_keys(load_drmd_sources(repo)))` must not list the key under "read by code, never validated".

## How-to: other extension points

- **Optional dependency feature**: add an extra to `[project.optional-dependencies]` in pyproject.toml, then run `uv lock` and commit the lock with it.
  Register `FEATURES["name"] = {"description", "extra", "python": {import: pypi}, "executables": [...], "required": fn(config)->bool}`
  and optionally `"check": "<function name>"`. Module-level functions are looked up via `globals()` and called with `config` if they take an argument.
  Make heavy imports lazy at the point of use (as drMethodsWriter does for GPUtil, drCheckup for weasyprint) so that core runs never need the extra.
  Conflicting extras go in `[tool.uv] conflicts` (cuda12/cuda13).
- **Simulation type**: add the name to the list in `check_shared_simulation_options` and a branch in `check_simulationInfo` (compare `.upper()`).
  Add `choose_simulation_function` in drOperator, a step function with the kwargs signature above (decorate like `run_molecular_dynamics`),
  and a barostat decision in `drSim.initialise_simulation` (it adds one for NPT/META only). Add text in `drMethodsWriter.get_simulation_type_text`.
  `firstAid` wraps every non-EM type automatically. Remember that `run_energy_minimisation` starts from `inpcrd` positions, not `saveFile`.
- **Selection keyword**: add it to the list in `drConfigTriage.check_selection` and a branch in `drSelector.get_atom_indexes`, with name sets in `drListInitiator`.
  Also update `drMethodsWriter.selection_to_text` and the README. `get_atom_indexes` returns **row positions** of the PDB DataFrame, which are used
  as OpenMM atom indices, so they are valid only for PDBs written in topology order (the solvated/`refPdb` files).
- **Restraint type**: add it to the list in `check_restraintInfo`, parameter checks in `check_restraint_parameters`, a `create_<type>_restraint` + branch in
  `drRestraints.restraints_handler`, and units/target text in `drMethodsWriter.get_force_constant_units` / `get_restraint_target`.
  Name the force-constant parameter `k{kNumber}`: `clear_all_restraints` strips XML parameters starting with "k" when a state is reloaded, and anything else will leak into the next step.

## Testing without a test suite

1. Static: `S = load_drmd_sources(repo)`, then `print_lint(lint_drmd_sources(S))`, `print_config_audit(audit_config_keys(S))` and `python -m py_compile` on every changed file.
2. Validator: import `Triage.drConfigTriage` with `src/` on `sys.path`, call `validate_config(dict)` on fixtures, and catch `SystemExit` (= rejected).
   This needs only pyyaml/argpass/pdbutils/pandas, so it runs without AmberTools/OpenMM (pattern used to verify the bugs below).
3. Smoke run on CPU: copy a worked example (WE4 for defaults, WE2 for ligands, WE5 for META, WE9 minimal for membranes) into a scratch input dir.
   Cut every `duration` to a few integer ps (`"4 ps"`; `process_sim_data` uses `int()`), set `logInterval: "1 ps"`, `platform: CPU` and a fresh `outputDir`.
   Run `uv run python src/drMD.py --config smoke.yaml` from the repo root.
4. Judge by files, not the exit code: `00_configs/<pdb>_config.yaml`; `<pdb>/00_prep/{PROT|WHOLE}/<pdb>.prmtop`, `.inpcrd` and `<pdb>_solvated.pdb`;
   `<stepName>/<stepName>.xml` for every step; `<step>/00_reporters_and_plots/`; logs in `00_drMD_logs/`; and no "botched" screen in stdout.
   Re-run the same config: every step must log "Skipping".
5. Exercise the path you changed (firstAid: set a 4-fs non-HMR step; restart: delete one step dir; membrane: WE9 minimal).

## Repo traps

- `troubleshooting/chain-restraint-mismatch/source/` holds copies of drFixer (239 vs 262 lines), drSelector (114 vs 126) and drRestraints (identical today). Never edit or grep them as if they were src.
- `module_structure.md` is stale (lists requirements.txt and Prescriptions/; omits drPrep, drMembrane, drDependencies, drListInitiator). `src/ExaminationRoom/ROADMAP.txt` is a to-do list, not docs.
- `dist/*.whl`, `drMD.egg-info/`, `setup.py` are committed build leftovers; `[tool.uv] package = false`, so they are not used.
- `drFirstAid.firstAid_handler` is defined twice (lines 23 and 105); edit the second. Several `if __name__ == "__main__"` blocks (drFixer, drPdbTriage, drSplicer, drCheckup, drMethodsWriter) hold hard-coded `/home/esp/...` paths and stale keys (`loggingInfo` in drSplicer).
- `drSplash.print_drMD_logo` runs `clear` via subprocess, which does not exist on native Windows. drMD targets Linux.

## What the helpers report on main @ 1bcde0c (baseline to diff against)

- `audit_config_keys`: 568 accesses. Five keys are read but never validated: `aftercareInfo.{removeAllSimulationDirs, removeStepDirs, clusterInfo.collate}`,
  `miscInfo.nonCanonicalResidueNames` and `simulationInfo[].metaDynamicsInfo.frequency`. No validated key is unread. Example keys no code reads:
  `equilibriationRestraints`/`equilibrationRestraints` (YAML-anchor holders, harmless) and `loggingInfo.trajectorySelections` (WE3, stale, so its trajectory selection is ignored).
- `lint_drmd_sources`: 23 candidates (1 duplicate-def, 1 raise-str, 3 no-op, 1 case-typo, 3 concat-empty, 1 uses-none-return, 1 shell-redirect,
  6 case-sensitive-enum, 6 maybe-unbound). The maybe-unbound hits in `run_with_log`/`_run_in_dir`/`main` are safe only because the handler's drSplash screen exits.
  The one in `run_energy_minimisation_then_npt` is guarded by a flag. The aliasing is approximate (by variable name), so read each hit before acting on it.

## Branch / PR workflow (maintainer's convention)

- One branch per change with a descriptive name (e.g. `fix-firstaid-kwargs`) and **one PR per branch**. The PR body states the problem, the evidence (file:function), the change, how it was tested (static checks + smoke-run output files), and the remaining risks.
- PRs are merged by the maintainer with a normal merge commit (no squash/rebase). Do not merge your own PR unless the maintainer asks.
- Where no git CLI is available (some sandboxed agents), the GitHub REST API works: create the branch ref from main's sha, commit through blobs → tree → commit → update ref, then `POST /pulls`. Use a token with write access to the repository.
- When working in someone else's checkout, propose bug fixes; patch only when asked.

## Known bugs (main @ 1bcde0c): the top ones; the full list with fixes is in references/known-bugs.md

Items marked **Fixed** are fixed on the `agent_skills` branch (and in drMD versions that include it); they still apply to main @ 1bcde0c and older checkouts.

1. `drFirstAid.firstAid_handler` (2nd def): `run_first_aid_protocol(retries, maxRetries, *args, **kwargs)` edits a **copy** of kwargs. The recovered `saveFile`
   is discarded, and the retry restarts from the previous step's XML with `sim["nSteps"]` reduced (the shared `sim` dict *is* mutated). Retries also count twice
   (`run_first_aid_protocol` returns `retries+1`, then `retries += 1`). Fix: `saveFile, retries = ...; kwargs["saveFile"] = saveFile` and drop the extra increment.
2. **Fixed.** META with `firstAidMaxRetries: 0`: the decorator on `drMeta.run_metadynamics` skips the loop and hits `raise "Unknown Error"` → TypeError. Fix: `if maxRetries == 0: return simulationFunction(*args, **kwargs)` and `raise RuntimeError(...)`; remove the decorator from drMeta (drOperator already wraps it).
3. `drSim.run_energy_minimisation` never loads `saveFile` (it calls `setPositions(inpcrd.positions)`). An EM step after MD, and every firstAid EM, minimises the *prep* structure. Fix: `if saveFile: simulation = load_simulation_state(simulation, saveFile)` instead of the inpcrd positions.
4. **Fixed.** `drConfigTriage.check_simulationInfo`: `allStepsOk *+ metaOptionsOk` is a no-op, so invalid META steps pass (**tested**: META step with no metaDynamicsInfo → accepted). Fix: `*=`.
5. **Fixed.** Case-sensitive `simulationType`: `check_simulationInfo` compares `in ["NVT","NPT"]` exactly, so `NpT` steps (used in WE1/2/5/6/7) skip duration/timestep/logInterval checks and defaults (**tested**: `NpT` without duration → accepted; `NPT` → rejected). The same exact comparisons appear in `drOperator.run_simulation` (`== "EM"`) and `drMethodsWriter`. Fix: normalise `simulation["simulationType"] = simulationType.upper()` in `check_shared_simulation_options`.
6. `drPrep.make_amber_params` builds `"tleap -f X > TLEAP.out"`, which `run_with_log` splits and runs without a shell, so `>` and the path become tleap arguments. Whether TLEAP.out is written is unverified. Fix: pass `["tleap", "-f", tleapInput]` and write `result.stdout` to TLEAP.out.
7. **Fixed.** Validator crashes instead of reporting: `check_restraintInfo` writes `disorders["restraintInfo"][...]` before creating the dict (**tested**: KeyError), and `check_ligandInfo` does the same for a ligand without `ligandName` (**tested**: KeyError). Fix: `disorders.setdefault("restraintInfo", {})`, and use `ligandName = f"ligand_{i}"; ligandInfoDisorders[ligandName] = {}` first.
8. **Partly fixed (look_for_ncaa_params returns; the log-name mismatch remains).** `drPdbTriage.look_for_ncaa_params` never returns (bare `True`/`False`), and `pdb_triage` writes `01_pdbTriage.log` while `drMD.main` skips triage only if `pdb_triage.log` exists. Fix: `return ...`; use one name.
9. **Fixed.** `drSim.process_sim_data`: `int(durationData[0])` rejects `"0.5 ns"`, and `"ms"` is missing from `timescale`; the validator accepts both (**tested**: `0.5 ns` accepted). Fix: `float(...)`, and add `"ms"` or drop it from `check_time_input`.
10. `drPrep.choose_to_skip_prep` looks in `PROT/` for no-ligand runs, but `no_ligand_prep_protocol` builds in `WHOLE/` when the PDB has ions, so prep re-runs on every restart (`drMethodsWriter.get_solvation_atom_counts` has the same assumption → IndexError). Fix: check `WHOLE/` first, then `PROT/`.
