---
name: drmd-install
description: "Install drMD (OpenMM/AMBER MD from github.com/wells-wood-research/drMD) and prove the install works. Covers cloning, uv sync and the cuda12/cuda13/membrane extras, Python-version limits (3.11-3.12), creating the drMD-tools conda/micromamba env (AmberTools 23 + OpenBabel), how drDependencies finds tleap/AMBERHOME, choosing and testing the OpenMM platform (CPU/CUDA/OpenCL), HPC/Slurm tips, a minimal CPU smoke test (Chignolin EM + 10 ps NVT), and fixes for common install failures. Use whenever someone sets up drMD on a new machine, cluster or GPU node, upgrades it, sees 'Feature ... is missing dependencies', 'program tleap was not found', 'Tools environment: NOT FOUND', 'OpenMM has no CUDA platform', CUDA_ERROR_UNSUPPORTED_PTX_VERSION, a uv resolution error on Python 3.13, or wants to check that drMD runs at all before a real simulation."
---

# Installing drMD and proving it works

drMD has two dependency sources. **uv** owns every Python package (`pyproject.toml` + `uv.lock`, run from the repo,
never pip-installed). A small **conda env called `drMD-tools`** provides the non-PyPI programs (tleap, antechamber,
parmchk2, packmol-memgen, obabel). drMD finds that env by itself and puts it on `PATH`, so nobody activates it.
Most install problems come from the two halves not finding each other, from the wrong Python, or from an OpenMM
build that lacks the GPU platform. All of these can be checked in about a minute, before a real run.

Helpers in [`scripts/install_check.py`](scripts/install_check.py): `install_preflight`, `parse_dependency_report`,
`write_smoke_test`, `check_smoke_outputs`.
Run them from the drMD repo root, either as a command (`uv run python .claude/skills/drmd-install/scripts/install_check.py <function> key=value ...`; `--help` lists the functions) or by import (`sys.path.insert(0, ".claude/skills/drmd-install/scripts")`, then `from install_check import ...`).

## How drMD checks its own install (main @ 1bcde0c)

| What | Code | Behaviour |
|---|---|---|
| Python deps | `pyproject.toml`, `[tool.uv] package = false` | `uv sync` builds `.venv`; drMD runs as `uv run python src/drMD.py --config x.yaml` from the repo root. `pip install drMD[extra]` does **not** work. |
| Python versions | `requires-python >=3.11`; `[tool.uv] environments` `<3.13`; `.python-version` = 3.11 | The lock resolves only 3.11-3.12 (resolution markers 3.11 and 3.12 in `uv.lock`). |
| Extras | `[project.optional-dependencies]` | `cuda12` / `cuda13` (`openmm[cudaNN]`, declared mutually exclusive in `conflicts`), `membrane` (`mempro>=0.6`, `jax[cpu]<0.7.2`). Lock: openmm 8.6.1, numpy 1.26.4, pandas 2.3.3, mempro 0.8.1, jax 0.7.1. |
| Feature registry | `drDependencies.FEATURES` | `core` (always: openmm, pdbUtils, mdtraj, MDAnalysis, pandas, yaml, argpass, inflect, jinja2, sklearn, propka, pdb2pqr; programs `pdb2pqr`, `tleap`), `ligands` (obabel, antechamber, parmchk2) if the config has `ligandInfo`, `membrane` (packmol-memgen + an orientation method) if `membraneInfo`, `cuda` (CUDA platform present) if `platform: CUDA`. |
| Tools discovery | `drDependencies.find_tools_prefix` | First hit wins: `$DRMD_TOOLS_PREFIX` → `$AMBERHOME` (each only if the dir exists) → `tleap` on PATH (prefix = `../..` of its realpath) → an env named `drMD-tools` listed in `~/.conda/environments.txt` or under `$CONDA_PREFIX`/`$MAMBA_ROOT_PREFIX`/`$CONDA_ROOT`/`~/miniconda3`/`~/miniforge3`/`~/mambaforge`/`~/anaconda3`/`~/micromamba`/`~/.local/share/mamba` `/envs/` (must contain `bin/tleap`). |
| PATH set-up | `drDependencies.set_up_tool_paths` | `PATH = <.venv bin> : <tools bin> : old PATH`; sets `AMBERHOME` to the tools prefix only if it is unset and `<prefix>/dat/leap` exists. |
| Gate | `drMD.main` | `validate_config` → `set_up_tool_paths` → `check_dependencies(config)`; any problem prints the "Feature 'x' (...) is missing dependencies ... To fix:" block (`install_hint`) and `sys.exit(1)` **before** any run. |
| Status report | `drDependencies.report` (`__main__`) | Lists Python env, tools env (or `NOT FOUND`), and OK/missing for every feature regardless of config. |
| Platform | `drConfigTriage.check_hardwareInfo`, `drOperator.choose_platform` | Accepts `CUDA`/`OpenCL`/`CPU` in any case (default CPU) and calls `openmm.Platform.getPlatformByName`. Only CUDA is checked up front; a missing OpenCL platform fails per run **after** prep. |
| Optional libs | `drMethodsWriter` (GPUtil), `drCheckup` (weasyprint) | Import guarded: no GPUtil → methods text says "without GPU acceleration"; no weasyprint/pango → `vitals_report.pdf` skipped, PNGs still written. Neither blocks a run. |

## Workflow

### 1. Clone and build the Python env

Linux, macOS or WSL2 only (see pitfall 1 for native Windows). Use a path **without spaces** (pitfall 2).
```bash
git clone https://github.com/wells-wood-research/drMD && cd drMD
curl -LsSf https://astral.sh/uv/install.sh | sh       # once per machine (README)
uv sync                                             # core; uses Python 3.11 from .python-version
uv sync --extra cuda12 --extra membrane             # combine every extra you need in ONE command
```
`uv sync` is exact: it removes packages from extras you leave out. Always repeat the full set of `--extra` flags.
Plain `uv run` does not add or remove extras (verified on a Linux workstation). Pick `cuda12` or `cuda13`, never both
(the lock declares a conflict). `cuda12` (openmm-cuda-12 8.6.1 wheels) gave a working CUDA platform on driver 580.
Do not use conda's `openmm`: it pulled cuda-version 13.5 and failed with `CUDA_ERROR_UNSUPPORTED_PTX_VERSION` on the same driver.

### 2. Create the tools env (once)
```bash
micromamba env create -f drMD_tools.yaml     # or conda/mamba; name: drMD-tools; ambertools=23 + openbabel (conda-forge)
```
About 40 s with micromamba. micromamba registered the env in `~/.conda/environments.txt`, which is how
`find_tools_prefix` finds it. To use an existing AmberTools install instead, `export DRMD_TOOLS_PREFIX=/path/to/env`.

### 3. Check the install
```bash
uv run python src/UtilitiesCloset/drDependencies.py > dep_report.txt; cat dep_report.txt
```
```python
install_preflight("/path/to/drMD", workDir="/path/to/smoke")   # layout, .venv Python, tools env route, spaces, OS
rep = parse_dependency_report(open("dep_report.txt").read())     # also parses drMD's 'missing dependencies' blocks
rep["features"]; rep["fixes"]; rep["commands"]                   # per-feature OK, problem->fix, deduped commands
```
`core` must be OK. `ligands` must be OK if any input PDB contains a ligand: drMD auto-detects ligands per PDB
(`drConfigWriter.make_ligandInfo`), but the gate only checks `ligands` when the *batch* config has `ligandInfo` (pitfall 4).
`membrane` and `cuda` only matter if you use them (membrane details: **drmd-membrane**).

### 4. Choose and test the platform
```bash
uv run python -c "import openmm as mm; print(mm.__version__, [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())], mm.Platform.getPluginLoadFailures())"
uv run python -m openmm.testInstallation     # OpenMM's own cross-platform force comparison
```
- `CUDA` must appear in the list for `platform: CUDA`. If it does not, `getPluginLoadFailures()` shows why (driver/toolkit mismatch, missing libcuda).
- The plain PyPI `openmm` 8.6.1 wheel already listed `Reference, CPU, OpenCL` on a Windows test host. OpenCL still needs a vendor ICD at runtime (unverified on Linux).
- Per the README, EM does not benefit from a GPU. Use `CPU` for EM-only batches and for the smoke test.
- Run these checks on the node type that will run the jobs. A GPU-less login node has no usable CUDA platform (inferred from `_check_cuda_platform`).

### 5. Smoke test (EM + 10 ps NVT of ~a few thousand atoms on one CPU core; runtime unverified, expect minutes)
```python
st = write_smoke_test("/path/to/drMD", "/path/to/smoke", platform="CPU", stripHydrogens=True, includeMD=True)
# then run st["command"]:  cd <repo> && uv run python src/drMD.py --config <smoke>/smoke_config.yaml
```
This writes `inputs/smoke.pdb`, Chignolin from Worked Example 6 (10 residues, 77 heavy atoms). With `stripHydrogens=True`
the hydrogens are removed, so `proteinInfo.protons` is False and pdb2pqr + propka run as well. It also writes a config: EM
(1000 iterations), then 10 ps NVT at 2 fs, CPU, `parallelCPU: 1`, `subprocessCpus: 1`, `firstAidMaxRetries: 0`, pdbTriage on,
methods section off. That run touches every core component: triage, pdb2pqr, tleap, OpenMM EM and MD, and the reporters.
Use `platform="CUDA"` for a second run on a GPU node. `includeMD=False` gives EM only.

### 6. Verify (do not trust the exit code)
```python
check_smoke_outputs("/path/to/smoke/outputs", pdbName="smoke", stepNames=st["stepNames"])
```
Per-run exceptions are caught in `drMD.run_serial`, so a failed run can still exit 0. `ok` is True only if
`00_prep/PROT/smoke.prmtop` + `.inpcrd` + `*_solvated.pdb` exist (`drPrep.choose_to_skip_prep` names) and every step dir has
`<stepName>.xml` (`drSim` `simulation.saveState`). The helper also reports the `leap.log` error count and any
Error/Traceback lines in `outputs/00_drMD_logs/*.log` (`smoke_prep.log`, `smoke_simulations.log`, `01_pdbTriage.log`).
To rerun from scratch, delete `outputs/` (finished steps and prep are skipped on rerun; see **drmd-run-monitor-recover**).

## HPC / cluster notes

- Put `UV_CACHE_DIR` and `UV_PYTHON_INSTALL_DIR` on scratch (home quotas), and set `PYTHONNOUSERSITE=1` so `~/.local` packages cannot leak in. All three were needed on a shared HPC node.
- Build `.venv` and `drMD-tools` once on a login node, then run `drDependencies.py` *inside a job* on the target node type.
- A site AmberTools module that exports `AMBERHOME` takes priority over `drMD-tools` (`find_tools_prefix` order). Set `DRMD_TOOLS_PREFIX` to choose explicitly.
- `check_hardwareInfo` rejects `parallelCPU*subprocessCpus > multiprocessing.cpu_count()`. That compares against the whole node, not your Slurm allocation, so match them yourself (e.g. `subprocessCpus = $SLURM_CPUS_PER_TASK`). drMD exports it as `OMP_NUM_THREADS`/`OPENMM_CPU_THREADS` (`drMD.manage_cpu_usage_for_subprocesses`).
- Use `parallelCPU > 1` (process pool, `drMD.run_parallel`) for many small EM jobs (Worked Example 3), not for one big system.

## Common failures

| Symptom | Cause | Fix |
|---|---|---|
| `Tools environment : NOT FOUND`, `program 'tleap' was not found` | drMD-tools missing, not registered, or under a non-standard root | `micromamba env create -f drMD_tools.yaml`, or `export DRMD_TOOLS_PREFIX=<env>` |
| `program 'pdb2pqr' was not found` / `Python package ... is not installed` | Run outside `.venv` (system `python src/drMD.py`), or `uv sync` not run | `uv sync`; always launch with `uv run` (or `.venv/bin/python`) |
| `OpenMM has no CUDA platform (available: ...)` | No cuda extra; extra dropped by a later `uv sync`; login node; driver too old | `uv sync --extra cuda12 [--extra membrane]`; check `getPluginLoadFailures()` on a GPU node |
| `CUDA_ERROR_UNSUPPORTED_PTX_VERSION` | Conda OpenMM built for a newer CUDA than the driver | Use the uv `cuda12` extra (or upgrade the driver for `cuda13`) |
| uv cannot resolve / jax wants numpy>=2.1 | Python 3.13 | `rm -rf .venv && uv sync --python 3.11` |
| `orientation 'mempro' requested but MemPrO is not installed` | membrane extra missing | `uv sync --extra membrane` (+ your other extras) |
| Prep fails at tleap/obabel/antechamber with odd file errors | Space in repo/input/output path | Move to a path without spaces (pitfall 2) |
| Run "finishes" (exit 0) but no `.xml` in step dirs | Exception caught per run, e.g. `platform: OpenCL` with no OpenCL device | `check_smoke_outputs`; read `00_drMD_logs/<pdb>_simulations.log` |
| `FileNotFoundError: 'clear'` at start-up | Native Windows | Use WSL2 (pitfall 1) |
| No `vitals_report.pdf` | weasyprint lacks the system pango library | Install pango via the OS package manager; harmless otherwise |

## Known bugs / pitfalls on the install path (main @ 1bcde0c)

Items marked **Fixed** are fixed on the `agent_skills` branch (and in drMD versions that include it); they still apply to main @ 1bcde0c and older checkouts.

Patching the user's drMD checkout changes their code, so propose these fixes and apply them only when asked.

1. **Native Windows cannot run drMD.** `drSplash.print_drMD_logo` calls `subprocess.run(["clear"])`, which raises FileNotFoundError on Windows. ambertools is also not on conda-forge for Windows (unverified), and `_bin_dir` assumes `Library/bin`. Use WSL2. Fix: `os.system("cls" if os.name == "nt" else "clear")`, or drop the clear.
2. **Spaces in paths break prep.** `drPrep.run_with_log` does `command.split()` on string commands with no shell (tleap, obabel, antechamber, parmchk2, propka3 are built as f-strings). Any path containing a space (synced cloud folders such as OneDrive, for example) is split into several arguments. pdb2pqr is passed as a list and is safe. Fix: build every command as a list.
3. **`tleap -f TLEAP.in > TLEAP.out` has no shell**, so `>` and `TLEAP.out` are passed to tleap as arguments (`make_amber_params` + `run_with_log`). Whether TLEAP.out is written is unverified. Treat `leap.log` (written in the prep dir) as the authoritative log. Fix: `subprocess.run([...], stdout=open(tleapOutput, "w"))`.
4. **The ligand dependency gate misses auto-detected ligands.** `drDependencies._uses_ligands` checks the *batch* config's `ligandInfo`, but ligands are found per PDB in `drConfigWriter.make_ligandInfo`. Missing obabel/antechamber then surfaces mid-prep. `run_with_log` → `drSplash.print_prep_failed` → `exit(1)`, which stops the whole batch. Fix: in `drMD.main`, also require `ligands` when any input PDB has non-canonical, non-ion residues.
5. **`propka3` is not in `FEATURES["core"]["executables"]`** although `drPrep.find_ligand_charge` shells out to it. It comes with the `propka` package in `.venv`, so this only bites outside `uv run`.
6. **OpenCL is never pre-checked.** `_uses_cuda` only covers CUDA. `drOperator.choose_platform` raises after prep has finished, and the exception is swallowed into the "botched" list (exit 0). Fix: generalise the `cuda` feature check to the requested platform.
7. **pdbTriage never caches.** `drMD.main` skips triage if `00_drMD_logs/pdb_triage.log` exists, but `drPdbTriage.pdb_triage` writes `01_pdbTriage.log` (confirmed by running it). Triage therefore reruns every time. This is harmless but slow for big batches. Fix: use one name.
8. If a tleap call raises before `leap.log` exists, `print_prep_failed` itself raises FileNotFoundError on `open(debugFileToCheck)`. The original error is lost, and the run is logged as botched instead of exiting.
9. **Fixed.** `drMD.run_parallel`: if `BrokenProcessPool` is raised, `botchedSimulations` is unbound, so the next line raises UnboundLocalError (often an OOM symptom with a large `parallelCPU`).

## Verification status

All code facts above are from reading `src/` at 1bcde0c. The following were **run** on a native Windows host in a Python 3.11
env (openmm 8.6.1, numpy 1.26.4, pdbutils; no AmberTools): `drDependencies.report()` and `check_dependencies()`
(CPU and CUDA configs), `validate_config` on the smoke config (passes), `drPdbTriage.pdb_triage` on the stripped Chignolin
(no disorders; writes `01_pdbTriage.log`), and the OpenMM platform listing. tleap, the prep and MD were **not** run here.
The uv/CUDA/membrane/HPC facts come from test installs on a Linux GPU workstation (NVIDIA 580-series driver); everything else was checked against the code.
