# drMD agent skills

Skills that teach AI coding agents (Claude Code, Claude, and other agents that read the
[Agent Skills](https://agentskills.io) `SKILL.md` format) how to set up, run and troubleshoot drMD correctly.
They live in `.claude/skills/`. Each skill is a folder with a `SKILL.md` (instructions + YAML frontmatter that tells the agent when to use it)
and a `scripts/` folder of helper functions that the agent (or you) can run.

| Skill | Covers | Helper script |
|---|---|---|
| [`drmd-install`](drmd-install/SKILL.md) | Install drMD with uv + the drMD-tools conda env, extras (cuda12/cuda13/membrane), dependency report, smoke test | [`install_check.py`](drmd-install/scripts/install_check.py) |
| [`drmd-config-authoring`](drmd-config-authoring/SKILL.md) | Write and validate batch configs: every section/key, defaults, enums, time strings, YAML anchors, step templates | [`config_check.py`](drmd-config-authoring/scripts/config_check.py) |
| [`drmd-input-preparation`](drmd-input-preparation/SKILL.md) | Prepare input PDBs: pdbTriage checks and fixes, protonation, disulphides, ligands (ligandInfo, mol2/frcmod), replicates | [`pdb_check.py`](drmd-input-preparation/scripts/pdb_check.py) |
| [`drmd-run-monitor-recover`](drmd-run-monitor-recover/SKILL.md) | Run drMD, budget CPUs/GPUs, read the output tree and logs, skip/resume/rerun rules, firstAid crash recovery, judging success | [`run_status.py`](drmd-run-monitor-recover/scripts/run_status.py) |
| [`drmd-restraints-selections`](drmd-restraints-selections/SKILL.md) | Selection syntax (keywords, custom selections) and position/distance/angle/torsion restraints, with recipes | [`selection_tools.py`](drmd-restraints-selections/scripts/selection_tools.py) |
| [`drmd-metadynamics`](drmd-metadynamics/SKILL.md) | Well-tempered metadynamics: metaDynamicsInfo, collective variables, outputs; load freeEnergy.csv with real CV axes | [`free_energy.py`](drmd-metadynamics/scripts/free_energy.py) |
| [`drmd-membrane`](drmd-membrane/SKILL.md) | Membrane-protein simulations (membraneInfo): lipids, leaflets, orientation, salt, default protocol, untested combinations | [`membrane_check.py`](drmd-membrane/scripts/membrane_check.py) |
| [`drmd-noncanonical-amino-acids`](drmd-noncanonical-amino-acids/SKILL.md) | Non-canonical amino acids: mol2/frcmod/lib parameters, PDB prep, nonCanonicalResidueNames, preflight checks | [`ncaa_preflight.py`](drmd-noncanonical-amino-acids/scripts/ncaa_preflight.py) |
| [`drmd-developer-guide`](drmd-developer-guide/SKILL.md) | For agents changing drMD's code: architecture, data flow, how to add config keys/features, testing, known bugs | [`code_audit.py`](drmd-developer-guide/scripts/code_audit.py) |

Trajectory analysis is deliberately not covered here.

## Installing the skills

**Claude Code, working inside this repository**: nothing to do. Claude Code loads project skills from
`.claude/skills/`, so any session started in the drMD repo root (where drMD is run from) picks them up and uses
them when a task matches a skill's description (for example "set up a drMD run for my membrane protein").

**Claude Code, working elsewhere** (e.g. a project folder that holds your PDBs and configs): copy or symlink the
skill folders into your personal skills directory:

```bash
mkdir -p ~/.claude/skills && cp -r /path/to/drMD/.claude/skills/drmd-* ~/.claude/skills/
```

The helper scripts locate drMD relative to their own path, so if you copy the skills, run the scripts from the
copy inside the drMD checkout (or pass `repoDir=`/`drmdSrc=` explicitly).

**Claude apps / API**: zip a skill folder and upload it as a custom skill.

**Other agents**: point the agent at `.claude/skills/<name>/SKILL.md`, or paste the relevant SKILL.md into its context.

## Using the helper scripts

The scripts need only packages that drMD already installs (PyYAML, numpy, pandas, matplotlib), so run them
in drMD's own environment from the repo root:

```bash
uv run python .claude/skills/drmd-config-authoring/scripts/config_check.py --help                      # list functions
uv run python .claude/skills/drmd-config-authoring/scripts/config_check.py validate_drmd_config config=my_config.yaml
uv run python .claude/skills/drmd-input-preparation/scripts/pdb_check.py triage_input_dir inputDir=my_inputs
uv run python .claude/skills/drmd-noncanonical-amino-acids/scripts/ncaa_preflight.py --config my_config.yaml
```

Arguments are `key=value` pairs parsed as YAML (`ncaaNames=[AIB]`, `selection={keyword: backbone}`).
Add `--json` to print a function's return value as well as its report. The functions can also be imported:
`sys.path.insert(0, ".claude/skills/<name>/scripts")`.

## Status and maintenance

- Written against drMD `main` @ `1bcde0c` (November 2026). Every statement about drMD behaviour cites the function
  it comes from. The skills were checked by reading the code; the helper scripts were run on the worked-example
  inputs and on synthetic fixtures built to drMD's file naming. They have **not** yet been checked against
  complete drMD runs. Please report anything that does not match what drMD does.
- Each skill lists the drMD bugs that affect its topic, with proposed fixes. The consolidated list is
  [`drmd-developer-guide/references/known-bugs.md`](drmd-developer-guide/references/known-bugs.md).
  Items marked **Fixed** were fixed by the bug-fix commits that follow the skills on the `agent_skills` branch;
  the scripts read the drMD source to tell whether a checkout has those fixes. When a bug is fixed, update the skills that mention it.
- After changing drMD's code, run `uv run python .claude/skills/drmd-developer-guide/scripts/code_audit.py run_all_audits`
  to see config keys that are read but never validated, candidate bug patterns, and the call tree.
