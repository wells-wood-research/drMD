"""code_audit.py - helper functions for the drmd-developer-guide agent skill (drMD main @ 1bcde0c).

Static audits of the drMD source: config keys read vs validated, call graph, lint for known bug patterns.

Command line (from the drMD repo root):
    uv run python .claude/skills/drmd-developer-guide/scripts/code_audit.py <function> key=value ...
    uv run python .claude/skills/drmd-developer-guide/scripts/code_audit.py --help      # list functions and signatures
Python:
    import sys; sys.path.insert(0, ".claude/skills/drmd-developer-guide/scripts"); from code_audit import *
"""
"""drmd-developer-guide helpers: static checks for agents changing drMD's code (stdlib ast only; nothing is run)."""
import ast
import os
import re
import tarfile
import yaml

ROOT_PATHS = {"config": "", "batchConfig": "", "runConfig": "", "configDicts": "@configs",
              "sim": "simulationInfo[]", "simulation": "simulationInfo[]", "simulationWithDefaults": "simulationInfo[]",
              "simInfo": "simulationInfo[]", "firstAidSimInfo": "simulationInfo[]", "simulationInfo": "simulationInfo",
              "miscInfo": "miscInfo", "hardwareInfo": "hardwareInfo", "pathInfo": "pathInfo", "proteinInfo": "proteinInfo",
              "membraneInfo": "membraneInfo", "ligandInfo": "ligandInfo", "ligand": "ligandInfo[]",
              "aftercareInfo": "aftercareInfo", "clusterInfo": "aftercareInfo.clusterInfo",
              "endPointInfo": "aftercareInfo.endPointInfo", "endpointInfo": "aftercareInfo.endPointInfo",
              "restraintInfo": "simulationInfo[].restraintInfo", "restraint": "simulationInfo[].restraintInfo[]",
              "parameters": "simulationInfo[].restraintInfo[].parameters",
              "metaDynamicsInfo": "simulationInfo[].metaDynamicsInfo", "bias": "simulationInfo[].metaDynamicsInfo.biases[]",
              "selection": "<selection>", "trajectorySelections": "miscInfo.trajectorySelections"}
DEFAULT_FUNCS = {"init_config_defaults": "", "get_membrane_defaults": "membraneInfo"}
VALIDATOR_MODULE = "Triage/drConfigTriage.py"

def load_drmd_sources(path):
    """src/**/*.py (keys relative to src/) and ExampleInputs/**/*.yaml from a drMD checkout or GitHub tarball."""
    py, cfgs = {}, {}
    def keep(rel, read):
        if rel.startswith("src/") and rel.endswith(".py"):
            py[rel[4:]] = read()
        elif rel.startswith("ExampleInputs/") and rel.endswith((".yaml", ".yml")):
            cfgs[rel] = read()
    if os.path.isdir(path):
        for d, _, files in os.walk(path):
            for f in files:
                full = os.path.join(d, f)
                keep(os.path.relpath(full, path).replace("\\", "/"), lambda: open(full, encoding="utf-8", errors="replace").read())
    else:
        with tarfile.open(path) as tf:   # in memory: full extraction hits MAX_PATH on Windows
            for m in [m for m in tf.getmembers() if m.isfile() and "/" in m.name]:
                keep(m.name.split("/", 1)[1], lambda: tf.extractfile(m).read().decode("utf-8", "replace"))
    return {"py": py, "configs": cfgs}

def normalise_key_path(path):
    """Collapse everything up to the last 'selection' segment into '<selection>' (one shared selection schema)."""
    segs = path.split(".")
    hits = [i for i, s in enumerate(segs) if s.replace("[]", "") in ("selection", "<selection>")]
    return ".".join(["<selection>"] + segs[hits[-1] + 1:]) if hits else path

def scan_key_accesses(tree, module):
    """[(keyPath, 'read'|'write', 'module:function:line')] for config-dict accesses; follows simple aliases in order."""
    out = []
    def join(base, key):
        return "" if base == "@configs" else normalise_key_path(key if base == "" else base + "." + key)
    def item(base):
        return "" if base == "@configs" else base + "[]"
    def strconst(n):
        return isinstance(n, ast.Constant) and isinstance(n.value, str)
    def resolve(node, al):
        if isinstance(node, ast.Name):
            return al.get(node.id, ROOT_PATHS.get(node.id))
        if isinstance(node, ast.Subscript):
            if isinstance(node.value, ast.Name) and node.value.id == "kwargs" and isinstance(node.slice, ast.Constant):
                return {"config": "", "sim": "simulationInfo[]"}.get(node.slice.value)
            base = resolve(node.value, al)
            return None if base is None else (join(base, node.slice.value) if strconst(node.slice) else item(base))
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "get" \
                and node.args and strconst(node.args[0]):
            base = resolve(node.func.value, al)
            return None if base is None else join(base, node.args[0].value)
        return None
    def keys_of(node, lits):
        if strconst(node):
            return [node.value] if re.fullmatch(r"[A-Za-z_]\w*", node.value) else []
        return lits.get(node.id, []) if isinstance(node, ast.Name) else []
    def bind(target, base, al):
        al.update({n.id: None for n in ast.walk(target) if isinstance(n, ast.Name)})   # loop vars mask root names
        if base is not None and isinstance(target, ast.Name):
            al[target.id] = item(base)
    def walk(node, al, lits, fn):
        loc = f"{module}:{fn}:{getattr(node, 'lineno', 0)}"
        if isinstance(node, ast.FunctionDef):
            fn, al, lits = (node.name if fn == "<module>" else fn), {}, {}
        if isinstance(node, ast.For):
            walk(node.iter, al, lits, fn)
            inner, ilits, it, tgt = dict(al), dict(lits), node.iter, node.target
            if isinstance(it, ast.Call) and getattr(it.func, "id", "") == "enumerate" and it.args:
                it, tgt = it.args[0], (tgt.elts[1] if isinstance(tgt, ast.Tuple) else tgt)
            tname = tgt.elts[0] if isinstance(tgt, ast.Tuple) else tgt
            if isinstance(it, (ast.List, ast.Tuple)) and isinstance(tname, ast.Name):   # for argName in ["pH", ...]
                ilits[tname.id] = [e.value for e in [x.elts[0] if isinstance(x, ast.Tuple) else x for x in it.elts] if strconst(e)]
            inner.update({n.id: None for n in ast.walk(node.target) if isinstance(n, ast.Name)})
            bind(tgt, resolve(it, al), inner)
            [walk(st, inner, ilits, fn) for st in node.body]
            [walk(st, al, lits, fn) for st in node.orelse]
            return
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            [walk(x, al, lits, fn) for x in ([node.value] if node.value is not None else []) + targets]
            if len(targets) == 1 and isinstance(targets[0], ast.Name) and node.value is not None:
                path = resolve(node.value, al)
                if path is not None:
                    al[targets[0].id] = path
                base = al.get(targets[0].id, ROOT_PATHS.get(targets[0].id))
                if isinstance(node.value, ast.Dict) and base is not None:   # runConfig = {"proteinInfo": ...}
                    out.extend((join(base, k.value), "write", loc) for k in node.value.keys if strconst(k))
            return
        if isinstance(node, (ast.ListComp, ast.SetComp, ast.GeneratorExp, ast.DictComp)):
            inner = dict(al)
            for gen in node.generators:
                walk(gen.iter, inner, lits, fn)
                bind(gen.target, resolve(gen.iter, inner), inner)
                [walk(c, inner, lits, fn) for c in gen.ifs]
            [walk(x, inner, lits, fn) for x in ([node.key, node.value] if isinstance(node, ast.DictComp) else [node.elt])]
            return
        base, keyNode = None, None
        if isinstance(node, ast.Subscript):
            base, keyNode = resolve(node.value, al), node.slice
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "get" and node.args:
            base, keyNode = resolve(node.func.value, al), node.args[0]
        elif isinstance(node, ast.Compare) and isinstance(node.ops[0], (ast.In, ast.NotIn)):   # "key" in config
            base, keyNode = resolve(node.comparators[0], al), node.left
        if base is not None:
            kind = "write" if isinstance(getattr(node, "ctx", None), ast.Store) else "read"
            out.extend((join(base, k), kind, loc) for k in keys_of(keyNode, lits))
        [walk(child, al, lits, fn) for child in ast.iter_child_nodes(node)]
    walk(tree, {}, {}, "<module>")
    return out

def flatten_keys(obj, prefix=""):
    """Key paths of a YAML config (lists -> '[]'), normalised like the code paths."""
    if isinstance(obj, list):
        return set().union(*[flatten_keys(v, prefix + "[]") for v in obj])
    paths = set()
    for k, v in (obj.items() if isinstance(obj, dict) else []):
        path = normalise_key_path(f"{prefix}.{k}" if prefix else str(k))
        paths |= {path} | flatten_keys(v, path)
    return paths

def audit_config_keys(sources):
    """Config keys read by consumers vs keys validated/defaulted in drConfigTriage vs keys used in ExampleInputs."""
    acc, validated = [], set()
    for mod, text in sources["py"].items():
        tree = ast.parse(text)
        acc += scan_key_accesses(tree, mod)
        for fn in [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in DEFAULT_FUNCS]:
            stack = [(d, DEFAULT_FUNCS[fn.name]) for d in [n for n in ast.walk(fn) if isinstance(n, ast.Dict)][:1]]
            while stack:   # literal defaults dicts ("simInfo" is the per-step template)
                node, base = stack.pop()
                for k, v in [(k, v) for k, v in zip(node.keys, node.values) if isinstance(k, ast.Constant)]:
                    key = "simulationInfo[]" if k.value == "simInfo" else k.value
                    validated.add(key if base == "" else f"{base}.{key}")
                    stack += [(v, key if base == "" else f"{base}.{key}")] if isinstance(v, ast.Dict) else []
    validated |= {path for path, kind, loc in acc if loc.startswith(VALIDATOR_MODULE)}
    consumer = [a for a in acc if not a[2].startswith(VALIDATOR_MODULE)]
    internal = {path for path, kind, loc in consumer if kind == "write"}   # keys drMD itself adds (proteinInfo, nSteps...)
    reads = {}
    [reads.setdefault(path, []).append(loc) for path, kind, loc in consumer if kind == "read"]
    def covered(path, pool):
        return path in pool or any(q.startswith(path + ".") for q in pool)
    unvalidated = {k: v for k, v in sorted(reads.items()) if k and k not in validated and k not in internal}
    validatedUnread = sorted(v for v in validated if v and not covered(v, reads) and v not in internal)
    exampleUnread = {}
    for name, text in sources["configs"].items():
        try:
            keys = flatten_keys(yaml.safe_load(text))
        except yaml.YAMLError:
            continue
        [exampleUnread.setdefault(k, []).append(name.split("/")[-1]) for k in keys if not covered(k, set(reads) | validated)]
    return {"unvalidated_reads": unvalidated, "validated_unread": validatedUnread,
            "example_keys_unread": dict(sorted(exampleUnread.items())), "n_accesses": len(acc)}

def print_config_audit(audit, maxLocs=2):
    print(f"config-key accesses scanned: {audit['n_accesses']}")
    for title, rows in [("read by code, never validated/defaulted in drConfigTriage", audit["unvalidated_reads"]),
                        ("validated/defaulted, never read outside drConfigTriage", {k: [] for k in audit["validated_unread"]}),
                        ("keys in ExampleInputs configs that no code reads", audit["example_keys_unread"])]:
        print(f"\n[{title}]")
        for k, locs in rows.items():
            print(f"  {k:<50} {', '.join(sorted(set(locs))[:maxLocs])}")

def build_call_graph(sources):
    """{'module.func': sorted drMD callees}; counts calls and bare references (choose_simulation_function returns drSim.run_*)."""
    trees = {m: ast.parse(t) for m, t in sources["py"].items()}
    mods = {os.path.basename(m)[:-3]: m for m in trees}
    defs = {m: {n.name for n in tree.body if isinstance(n, ast.FunctionDef)} for m, tree in trees.items()}
    graph = {}
    for m, tree in trees.items():
        for fn in [n for n in tree.body if isinstance(n, ast.FunctionDef)]:   # a re-defined name keeps the last body
            callees = set()
            for f in ast.walk(fn):
                if isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name) and f.value.id in mods \
                        and f.attr in defs[mods[f.value.id]]:
                    callees.add(f"{f.value.id}.{f.attr}")
                elif isinstance(f, ast.Name) and isinstance(f.ctx, ast.Load) and f.id in defs[m] - {fn.name}:
                    callees.add(f"{os.path.basename(m)[:-3]}.{f.id}")   # same-module call or reference (process_map(per_core_worker))
            graph[f"{os.path.basename(m)[:-3]}.{fn.name}"] = sorted(callees)
    return graph

def print_call_tree(graph, start="drMD.main", depth=3):
    seen = set()
    def show(node, level):
        print("  " * level + node + (" ..." if node in seen and graph.get(node) else ""))
        if node not in seen and level < depth:
            seen.add(node)
            [show(c, level + 1) for c in graph.get(node, [])]
    show(start, 0)

def lint_drmd_sources(sources):
    """Candidate bugs (pattern matches to review, not proof): duplicate-def, no-op-statement, raise-str, case-typo,
    concat-empty, uses-none-return, shell-redirect, case-sensitive-enum, maybe-unbound (try handler falls through)."""
    found, noValue, trees = [], {}, {m: ast.parse(t) for m, t in sources["py"].items()}
    for m, tree in trees.items():
        for fn in [n for n in tree.body if isinstance(n, ast.FunctionDef)]:
            if not any(isinstance(r, ast.Return) and r.value is not None for r in ast.walk(fn)):
                noValue.setdefault(fn.name, set()).add(os.path.basename(m)[:-3])
    for m, tree in trees.items():
        def add(node, fn, rule, msg):
            found.append((m, getattr(node, "lineno", 0), fn, rule, msg))
        names = [n.name for n in tree.body if isinstance(n, ast.FunctionDef)]
        [add(tree, d, "duplicate-def", f"{d} defined {names.count(d)}x; the last one wins") for d in sorted({x for x in names if names.count(x) > 1})]
        for fn in [n for n in tree.body if isinstance(n, ast.FunctionDef)]:
            nodes = list(ast.walk(fn))
            nm = [n for n in nodes if isinstance(n, ast.Name)]
            stores, loads = {n.id for n in nm if isinstance(n.ctx, ast.Store)}, {n.id for n in nm if isinstance(n.ctx, ast.Load)}
            for s in sorted(stores - loads):
                twins = [x for x in stores | loads if x != s and x.lower() == s.lower()]
                [add(fn, fn.name, "case-typo", f"'{s}' assigned but never read; did you mean '{twins[0]}'?") for _ in twins[:1]]
            emptyLists = {n.targets[0].id for n in nodes if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
                          and isinstance(n.value, ast.List) and not n.value.elts}
            guarded = {x.id for t in nodes if isinstance(t, (ast.If, ast.IfExp)) for x in ast.walk(t.test) if isinstance(x, ast.Name)}
            callsRunWithLog = any(isinstance(c, ast.Call) and getattr(c.func, "id", "") == "run_with_log" for c in nodes)
            for n in nodes:
                if isinstance(n, ast.Expr) and isinstance(n.value, (ast.Constant, ast.BinOp, ast.Compare, ast.Name)) \
                        and not (isinstance(n.value, ast.Constant) and isinstance(n.value.value, str)):
                    add(n, fn.name, "no-op-statement", f"statement has no effect: {ast.unparse(n)[:60]}")
                if isinstance(n, ast.Raise) and isinstance(n.exc, (ast.Constant, ast.JoinedStr)):
                    add(n, fn.name, "raise-str", "raising a str is a TypeError in Python 3")
                if isinstance(n, ast.Call) and getattr(n.func, "attr", "") == "concat" and n.args \
                        and getattr(n.args[0], "id", None) in emptyLists - guarded:
                    add(n, fn.name, "concat-empty", f"pd.concat({n.args[0].id}) raises ValueError if the list stays empty")
                if isinstance(n, ast.JoinedStr) and callsRunWithLog and re.search(r"\s>\s", ast.unparse(n)):
                    add(n, fn.name, "shell-redirect", "'>' in a command that run_with_log str.split()s and runs without a shell")
                tests = [n.test] if isinstance(n, (ast.If, ast.IfExp, ast.While)) else []
                tests += [n.value] if isinstance(n, (ast.Assign, ast.AnnAssign, ast.Return)) and n.value is not None else []
                for c in [c for x in tests for c in ast.walk(x) if isinstance(c, ast.Call)]:
                    name = getattr(c.func, "attr", getattr(c.func, "id", None))
                    owner = getattr(c.func.value, "id", None) if isinstance(c.func, ast.Attribute) else os.path.basename(m)[:-3]
                    if owner in noValue.get(name, set()):
                        add(c, fn.name, "uses-none-return", f"value of {name}() used, but it never returns a value")
                if isinstance(n, ast.Compare) and isinstance(n.left, ast.Subscript) and getattr(n.left.slice, "value", None) == "simulationType":
                    add(n, fn.name, "case-sensitive-enum", "simulationType compared without .upper(); triage accepts any case")
                exits = (ast.Raise, ast.Return, ast.Continue, ast.Break)
                if isinstance(n, ast.Try) and not any(isinstance(x, exits) or (isinstance(x, ast.Call) and getattr(
                        x.func, "id", getattr(x.func, "attr", "")) in ("exit", "_exit")) for h in n.handlers for x in ast.walk(h)):
                    tryNodes = {id(x) for st in n.body for x in ast.walk(st)}
                    inTry = {x.id for x in nm if id(x) in tryNodes and isinstance(x.ctx, ast.Store)}
                    loadAt = {(x.id, x.lineno) for x in nm if isinstance(x.ctx, ast.Load)}
                    outside = {x.id for x in nm if isinstance(x.ctx, ast.Store) and id(x) not in tryNodes and (x.id, x.lineno) not in loadAt}
                    end = max(getattr(h, "end_lineno", 0) for h in n.handlers)
                    after = {x.id for x in nm if isinstance(x.ctx, ast.Load) and x.lineno > end}
                    [add(n, fn.name, "maybe-unbound", f"'{v}' bound only inside try; handler falls through") for v in sorted((inTry - outside) & after)]
    return sorted(set(found))

def print_lint(findings):
    [print(f"{m}:{line} [{rule}] {fn}: {msg}") for m, line, fn, rule, msg in findings]
    print(f"{len(findings)} findings")


def run_all_audits(path=None, start="drOperator.run_simulation", depth=2):
    """Command-line convenience: load the sources (default: this repository), then print the config-key audit,
    the lint findings and the call tree from `start`."""
    if path is None:
        path = REPO_ROOT
    sources = load_drmd_sources(path)
    print("=== config keys: read by code vs validated ===")
    print_config_audit(audit_config_keys(sources))
    print("\n=== lint (candidate bug patterns; read each hit) ===")
    print_lint(lint_drmd_sources(sources))
    print(f"\n=== call tree from {start} (depth {depth}) ===")
    print_call_tree(build_call_graph(sources), start, depth)


# ---------------------------------------------------------------------------
# Command-line wrapper: python <this file> <function> key=value ...
# Add --json to also print the return value when the function prints its own report.
# Values are parsed as YAML (numbers, booleans, lists like [AIB,CRO], dicts like {keyword: protein}).
# Arguments that point at the drMD checkout (repoDir, drmdSrc) default to this repository.
# ---------------------------------------------------------------------------
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))


def cli(argv=None):
    import inspect
    import json
    import sys
    import yaml
    argv = sys.argv[1:] if argv is None else argv
    funcs = {n: f for n, f in globals().items()
             if inspect.isfunction(f) and f.__module__ == __name__ and n != "cli"}
    if not argv or argv[0] in ("-h", "--help") or argv[0] not in funcs:
        print(__doc__)
        print("Functions:")
        for n in sorted(funcs):
            print(f"  {n}{inspect.signature(funcs[n])}")
        return 0 if (not argv or argv[0] in ("-h", "--help")) else 2
    func = funcs[argv[0]]
    kwargs = {}
    for arg in argv[1:]:
        key, sep, val = arg.partition("=")
        kwargs[key] = yaml.safe_load(val) if sep else True
    params = inspect.signature(func).parameters
    for repoArg in ("repoDir", "drmdSrc"):
        if repoArg in params and repoArg not in kwargs and params[repoArg].default in (inspect.Parameter.empty, "", None):
            kwargs[repoArg] = REPO_ROOT
    if func.__name__ == "load_drmd_sources" and "path" not in kwargs:
        kwargs["path"] = REPO_ROOT
    wantJson = kwargs.pop("--json", False)
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        result = func(**kwargs)
    printed = buf.getvalue()
    sys.stdout.write(printed)
    if result is not None and (wantJson or not printed.strip()):
        text = json.dumps(result, indent=1, default=str)
        print(text if len(text) < 20000 else text[:20000] + "\n... (truncated; import the function for the full result)")
    return 0


if __name__ == "__main__":
    raise SystemExit(cli())
