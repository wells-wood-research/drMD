# drMD known bugs and pitfalls (main @ 1bcde0c): consolidated list

Status: **tested** means reproduced by calling `drConfigTriage.validate_config` / `drSelector.get_atom_indexes` on fixtures (no OpenMM/AmberTools needed).
**static** means read from code only; runtime consequence inferred. Fixes are proposals; do not apply them to the user's checkout unless asked.
Items 1-10 are summarised in SKILL.md.

## Run control (drMD, drOperator, drFirstAid, drSim, drMeta)

1. `drFirstAid.firstAid_handler` (2nd def, line 105) + `run_first_aid_protocol`: `**kwargs` is copied, so the recovered saveFile is dropped and the retry restarts
   from the previous step's XML with `sim["nSteps"]` reduced. Retries increment twice. *static*. Fix: `saveFile, retries = run_first_aid_protocol(...)`,
   `kwargs["saveFile"] = saveFile`, remove the trailing `retries += 1`.
2. **[Fixed on branch `agent_skills`: the decorator is removed from drMeta, and `raise "Unknown Error"` now raises RuntimeError]** `drMeta.run_metadynamics` carries `@drFirstAid.firstAid_handler()` and is wrapped again by `drOperator.run_simulation`. With `firstAidMaxRetries: 0`
   the inner wrapper never enters its loop and ends at `raise "Unknown Error"` (TypeError). *static*. Fix: early `return simulationFunction(...)` when 0,
   `raise RuntimeError("firstAid failed")`, and drop the decorator in drMeta.
3. `drSim.run_energy_minimisation` ignores `saveFile` (it sets `inpcrd.positions`). A mid-protocol EM, and firstAid's EM (`run_firstAid_energy_minimisation`), restart from prep coordinates. *static*.
   Fix: load `saveFile` via `load_simulation_state` when given (an XML holds box vectors too).
4. `drSim.run_molecular_dynamics` / `drMeta.run_metadynamics` never set positions from `inpcrd`. With `saveFile=None` (a non-EM first step),
   `load_simulation_state` calls `p.splitext(None)` → TypeError. `drOperator.skip_resume_or_simulate` returns `("simulate", False)` when step 0's dir exists without xml/chk. *static*.
   Fix: in `load_simulation_state`, `if not saveFile: setPositions(inpcrd.positions); setPeriodicBoxVectors(*inpcrd.boxVectors)`; return `None` not `False`.
5. **[Fixed on branch `agent_skills`: `stepName` is set at the top of the loop]** `drOperator.run_simulation`: the resume branch logs `stepName`, which is bound only in the skip branch → UnboundLocalError on a first-step resume, or the wrong name otherwise. *static*. Fix: `stepName = sim["stepName"]` at the top of the loop.
6. **[Fixed on branch `agent_skills`: unknown platforms raise a clear ValueError]** `drOperator.choose_platform` has no `else` (UnboundLocalError on an unknown platform; the validator prevents this today). *static*.
7. **[Fixed on branch `agent_skills`: both variables are initialised]** `drMD.run_parallel`: `botchedSimulations` is unbound after `BrokenProcessPool` (NameError). `drMD.handle_exceptions`: `scriptName`/`fullTraceBack` are unbound for an empty traceback. *static*. Fix: initialise both.
8. **[Fixed on branch `agent_skills`: fractional durations and `ms` (the `teperature` typo and unused `nLogSteps` remain)]** `drSim.process_sim_data`: `int(duration)` (→ ValueError for "0.5 ns"; **tested** that the validator accepts it); no `"ms"` in `timescale` (KeyError); `"teperature"` typo (temperature is never wrapped in units, harmless); `nLogSteps` unused.
9. firstAid NPT (`run_firstAid_npt_simulation`): 100 ps at 0.1 fs = 1,000,000 steps per retry. The firstAid EM dict says `simulationType: NPT`, `timestep: 0.5 ps`. *static*. Consider 10 ps at 0.5 fs.
10. **[Fixed on branch `agent_skills`: `metaDynamicsInfo.frequency` is honoured, default 50 (hydrogenMass and temperatureRange points remain)]** `drMeta`: no `hydrogenMass` (heavyProtons ignored, so 4 fs META is unsafe); `sim["temperature"]` only (temperatureRange → KeyError); `frequency=50`/`saveFrequency=50`
    hard-coded, although README documents `metaDynamicsInfo.frequency` and WE5/WE6 set 500 (ignored). *static*. Resolved on main: drMeta now uses `drSim.make_barostat` (1 bar), so the old 1 atm vs 1 bar mismatch is gone.
11. `drCheckup.check_up_handler` re-raises any vitals/plot error after `<stepName>.xml` was saved. The run is reported as botched (the rerun then skips the step).
    Inside firstAid a `ValueError` raised from the checkup would trigger a firstAid retry of a finished step. *static; which libraries raise ValueError is unverified*.
12. `drSplicer.fix_merged_vitals` assumes the merged CSV has exactly `duration/logInterval` rows (length mismatch after overlapping partials). `int()` truncates sub-ps log intervals (step 0 → ValueError).
    `stepsRange` multiplies ps by steps. `merge_partial_reports` has `pd.concat` on a possibly empty list. Partials are sorted lexicographically (`_10` before `_2`). *static*.

## Config validation (drConfigTriage) and hand-off (drConfigWriter)

13. **[Fixed on branch `agent_skills`: `*=`]** `check_simulationInfo`: `allStepsOk *+ metaOptionsOk` → META errors are ignored (**tested**). Fix `*=`.
14. **[Fixed on branch `agent_skills`: simulationType is upper-cased once in `check_simulationInfo`]** Case-sensitive `simulationType` in `check_simulationInfo`, `drOperator.run_simulation` (`== "EM"`), `drMethodsWriter.write_per_step_simulation_methods` and `get_simulation_type_text`.
    `NpT` skips duration/timestep/logInterval validation and defaults (**tested**). Fix: upper-case it once in `check_shared_simulation_options`.
15. **[Fixed on branch `agent_skills`: the dict is created before the loop and valid restraints no longer wipe earlier errors]** `check_restraintInfo` writes into `disorders["restraintInfo"]` before creating it (KeyError, **tested**). The success branch resets the dict for each restraint, wiping earlier errors.
16. **[Fixed on branch `agent_skills`: missing or non-string `ligandName` is reported]** `check_ligandInfo`: a ligand without `ligandName` → KeyError (**tested**). The batch `ligandInfo` is validated but never used: `drConfigWriter.make_ligandInfo` auto-detects ligands (the code that used it is commented out).
17. **[Fixed on branch `agent_skills`: `aftercareInfoOk` typo (the other two points remain)]** `check_aftercareInfo`: `afterCareInfoOk = False` typo → `collateVitalsReports: "yes"` accepted (**tested**). `check_endPointInfo` returns a bare string for a non-dict (tuple-unpack error).
    `check_clusterInfo` rejects `nClusters: -1` although `drClusterizer.kmeans_clusters_to_pdb` uses -1 for silhouette selection.
18. Keys read but never validated (`audit_config_keys`): `aftercareInfo.removeAllSimulationDirs`, `aftercareInfo.removeStepDirs` (`rmtree` without an existence check), `aftercareInfo.clusterInfo.collate`, `miscInfo.nonCanonicalResidueNames`, `metaDynamicsInfo.frequency`.
19. `validate_config`: the shallow merge adds a junk `simInfo` key (**tested**). Unknown top-level keys are accepted silently (**tested**), so WE3's stale `loggingInfo.trajectorySelections` is ignored.
    A missing `pathInfo` is reported as "default used" but is fatal. In `check_miscInfo`, a bad `skipPdbTriage` is reported under `boxGeometry`, and `boxSize` must be an int (10.0 is rejected).
    `check_shared_simulation_options` treats `temperature: 0` as absent; `check_restraint_parameters` compares a non-numeric `phi0`/`r0`/`theta0` → TypeError.
20. **[Fixed on branch `agent_skills`: `"all"` is treated as a wildcard like `"_"` (list and all-wildcard points remain)]** Selections: `check_selection` accepts `RES_NAME: "all"` but `drSelector.get_atom_indexes` treats only `"_"` as a wildcard. **Tested** on WE1 6eqe_1.pdb: `"_"` → 1 atom, `"all"` → 0 atoms.
    The selector supports lists that the validator rejects (and a list currently crashes the validator via item 15). An all-`"_"` custom entry → `np.logical_and.reduce([])` (*static*).
21. **[Fixed on branch `agent_skills`: length check matches the index read (propka pH point remains)]** `drConfigWriter.extract_charge_from_mol2`: `len(data) >= 7` but it reads `data[8]` (IndexError on 8-column atom lines). `make_ligandInfo` calls propka at a hard-coded pH 7.4, not `miscInfo.pH`. *static*.
22. `drDependencies._uses_ligands` checks the batch `ligandInfo`, but ligands are auto-detected, so obabel/antechamber/parmchk2 are not checked for most ligand runs. *static*.

32. **[Fixed on branch `agent_skills`]** `check_simulationInfo`: a step without `stepName` set the local `simulationInfo = False` instead of `simulationInfoOk`, so validation passed and the run later failed with KeyError.

33. **[Fixed on branch `agent_skills`]** `check_pathInfo`: a missing `outputDir` was given the default but still made validation fail, so Worked Example 4 ("Using drMD defaults", which sets only inputDir) could not run.

## Prep (drPrep, drPdbTriage, drFixer)

23. `make_amber_params`: `tleap -f X > TLEAP.out` is run without a shell (via `run_with_log`'s `split()`). *static; effect on TLEAP.out unverified*.
    All string commands (obabel, antechamber, parmchk2, propka3) break on paths with spaces. Fix: list commands.
24. `run_with_log`: `result` is unbound if `drSplash.print_prep_failed` ever stops exiting. `ligand_mol2` passes `<inputDir>/sqm.out` as the debug file, while antechamber writes sqm.out in the cwd (the ligand prep dir) → the error screen may itself raise FileNotFoundError. *static*.
25. `choose_to_skip_prep` checks `PROT/` for no-ligand runs, but ion-containing inputs are built in `WHOLE/` → re-prep on every restart.
    `drMethodsWriter.get_solvation_atom_counts` makes the same assumption → IndexError (caught; the methods file is then truncated). *static*.
26. **[Fixed on branch `agent_skills`: `look_for_ncaa_params` returns its result (log-name and ion-name points remain)]** `drPdbTriage.look_for_ncaa_params` returns None; log-name mismatch `01_pdbTriage.log` vs `pdb_triage.log` (triage reruns every time). `check_for_ions_with_incorrect_names` only inspects the first residue of each chain. *static*.
27. **[Fixed on branch `agent_skills`: empty list guarded (the `find_ligand_charge` cwd point remains)]** `drFixer._account_for_no_CA_ncaas`: `pd.concat` on an empty list (see drmd-noncanonical-amino-acids). `find_ligand_charge` writes the ligand PDB and `.pka` into `00_configs` (cwd).
28. `drRestraints.create_position_restraint` uses `inpcrd` (prep) coordinates as reference, so restraints in later steps pull back to the prep geometry, not the step's start. *static; may be intended*.

## Reporting, logging, misc

29. `drMethodsWriter.write_ligand_parameterisation_methods` inverts the meaning of `protons`/`mol2`/`frcmod` (True = the user supplied it). `write_metadynamics_simulation_methods` reads `frequency` → KeyError aborts the rest of the methods file.
    The solvation text hard-codes "10 Å" regardless of `boxSize`. *static*.
30. `drLogger.setup_logging` replaces root handlers globally. After `close_logging`, `log_info`'s `logging.basicConfig` attaches a stderr handler, so messages go to the terminal, not a file. `drSplash.print_drMD_logo` runs `clear` (fails on native Windows).
31. `drListInitiator.get_lipid_headgroup_atom_names` docstring mentions cholesterol O1, but the set is `{"P31","P"}` (cholesterol is not restrained by `lipid_headgroups`). `drCleanup.remove_siulation_directories` name typo (internal only).
