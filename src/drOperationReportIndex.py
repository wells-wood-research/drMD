"""
Builds the portable drMD report: one self-contained directory that can be zipped,
downloaded and opened from disk (file://) with no web server, internet or embedding.

    <outputDir>/00_drMD_Report/
        index.html                         <- operation report: browse every step report
        Full_Methods_Report.md             <- (if the batch wrote one)
        assets/                            <- one shared copy of the stylesheets and plotly.min.js
        <Operation>/
            [<run>/]                       <- only for operations that run in parts (ESI_1, CM_1, ...)
            <protein>/
                <step>/
                    vitals_report.html, rmsd_report.html, free_energy_report.html, ccs_report.html
                    figures/               <- interactive Plotly figures shown in the reports
                    data/                  <- CSV files behind the reports
                    pixel_maps/            <- CCS binary pixel maps (.bin) and their PNG previews
                    clusters/              <- CCS cluster centroid images

Reports are copied from the simulation output tree together with exactly the files they
reference (found from their src/href attributes), and those links are rewritten to the new
locations. Nothing is fetched at view time, so every page works from a plain folder.

Each drMD wing exports its operation's reports here before its directory clean-up runs
(so removeStepDirs / removeAllSimulationDirs cannot lose them); drReferral then syncs any
remaining reports and writes the index once the batch has finished.
"""
## BASIC PYTHON LIBRARIES
import os
import re
import json
import shutil
from datetime import datetime
from os import path as p
from urllib.parse import quote, unquote

## CLEAN CODE
from typing import Dict, List, Optional, Tuple
from jinja2 import Environment, FileSystemLoader

BUNDLE_DIRNAME = "00_drMD_Report"
BUNDLE_MARKER = ".drmd_portable_report"
SHARED_ASSETS = {"plotly.min.js", "report_theme.css"}

## report file name -> (tab title, tab order)
REPORT_FILES: Dict[str, Tuple[str, int]] = {
    "vitals_report.html": ("Vitals", 0),
    "rmsd_report.html": ("RMSD / RMSF", 1),
    "free_energy_report.html": ("Free Energy", 2),
    "ccs_report.html": ("CCS", 3),
}

## directories in the simulation output that never contain step reports
SKIP_DIRS = {
    BUNDLE_DIRNAME, "00_portable_reports", "00_full_reports", "00_report_assets",
    "00_plotly_plots", "00_reporters_and_plots", "00_configs", "00_drMD_logs",
    "00_collated_pdbs", "00_prep", "00_AutoMethods", "00_clustered_pdbs",
    "00_vitals_reports", "01_ligand_parameters", "frames",
}
CCS_DIRNAME = "00_ccs_analysis"
## folders the portable report puts inside a step (never steps themselves)
BUNDLE_SUBDIRS = {"assets", "figures", "data", "pixel_maps", "clusters", "files"}

_REF_RE = re.compile(r'(\b(?:src|href)\s*=\s*")([^"]*)(")', re.IGNORECASE)
_SCHEME_RE = re.compile(r"^[a-zA-Z][a-zA-Z0-9+.\-]*:")


######################################################################################################
def build_operation_report_index(report_root: str,
                                 operation_order: Optional[List[str]] = None) -> Optional[str]:
    """
    Copy every step report found under report_root into report_root/00_drMD_Report and (re)write its index.

    Steps already in the portable report whose simulation directories have since been deleted
    are kept.

    Args:
        report_root (str): A batch output directory (one sub-directory per operation),
                           or a single operation's output directory.
        operation_order (list[str] | None): Operation directory names in the order they ran.
    Returns:
        str | None: Path to the portable report's index.html, or None if there are no reports
    """
    export_step_reports(report_root, report_root, replace_existing=False)
    return write_report_index(report_root, operation_order)


######################################################################################################
def export_step_reports(source_dir: str, report_root: str, replace_existing: bool = True) -> int:
    """
    Copy the step reports found under source_dir (and the files they use) into the portable
    report in report_root.

    Args:
        source_dir (str): An operation output directory (or a batch directory) to export from
        report_root (str): The directory holding 00_drMD_Report; source_dir must be inside it
        replace_existing (bool): Clear this operation's previous export first
    Returns:
        int: Number of reports exported
    """
    source_dir, report_root = p.abspath(source_dir), p.abspath(report_root)
    if not p.isdir(source_dir):
        raise NotADirectoryError(f"Output directory not found: {source_dir}")
    prefix = [] if source_dir == report_root else p.relpath(source_dir, report_root).split(os.sep)
    if prefix and prefix[0] == "..":
        raise ValueError(f"{source_dir} is not inside the report root {report_root}")

    discovered = _discover_step_reports(source_dir)
    if not discovered:
        return 0

    bundle_dir = _open_bundle(report_root)
    assets_dir = p.join(bundle_dir, "assets")
    if replace_existing and prefix and p.isdir(p.join(bundle_dir, *prefix)):
        shutil.rmtree(p.join(bundle_dir, *prefix))

    n_reports = 0
    for rel_parts, report_paths in discovered.items():
        step_parts = prefix + list(rel_parts)
        if len(step_parts) == 2:        ## report_root is itself a single operation
            step_parts = [p.basename(report_root)] + step_parts
        step_dir = p.join(bundle_dir, *step_parts)
        if p.isdir(step_dir):
            shutil.rmtree(step_dir)
        exporter = _StepExporter(step_dir, assets_dir)
        for report_path in report_paths:
            exporter.export_html(report_path, p.join(step_dir, p.basename(report_path)))
            n_reports += 1
        _record_operation(bundle_dir, step_parts[0])
    return n_reports


######################################################################################################
def write_report_index(report_root: str, operation_order: Optional[List[str]] = None) -> Optional[str]:
    """
    Write 00_drMD_Report/index.html listing the step reports currently in the portable report.

    Returns:
        str | None: Path to index.html, or None if the portable report holds no step reports
    """
    report_root = p.abspath(report_root)
    bundle_dir = p.join(report_root, BUNDLE_DIRNAME)
    if not p.isdir(bundle_dir):
        return None

    order = list(operation_order or [])
    order += [op for op in _read_manifest(bundle_dir) if op not in order]

    steps: List[Dict] = []
    for root, dirs, files in os.walk(bundle_dir):
        dirs[:] = [d for d in dirs if d not in BUNDLE_SUBDIRS]
        names = sorted((n for n in files if n in REPORT_FILES), key=lambda n: REPORT_FILES[n][1])
        parts = p.relpath(root, bundle_dir).split(os.sep)
        if not names or len(parts) < 3:
            continue
        operation, run_parts, protein, step = parts[0], parts[1:-2], parts[-2], parts[-1]
        steps.append({
            "id": "/".join(parts),
            "operation": operation,
            "run": " / ".join(run_parts),
            "protein": protein,
            "step": step,
            "reports": [{"title": REPORT_FILES[n][0], "href": _href(p.join(root, n), bundle_dir)}
                        for n in names],
            "_sort": _step_sort_key(operation, run_parts, protein, step, order),
        })
    if not steps:
        return None
    steps.sort(key=lambda step: step["_sort"])
    for step in steps:
        del step["_sort"]

    methods_href = None
    methods_report = p.join(report_root, "Full_Methods_Report.md")
    if p.isfile(methods_report):
        shutil.copy2(methods_report, p.join(bundle_dir, "Full_Methods_Report.md"))
        methods_href = "Full_Methods_Report.md"

    template_dir = p.dirname(p.abspath(__file__))
    os.makedirs(p.join(bundle_dir, "assets"), exist_ok=True)
    shutil.copy2(p.join(template_dir, "operation_report_index.css"),
                 p.join(bundle_dir, "assets", "operation_report_index.css"))
    env = Environment(loader=FileSystemLoader(template_dir), autoescape=True)
    template = env.get_template("operation_report_index_template.html")
    index_path = p.join(bundle_dir, "index.html")
    with open(index_path, "w", encoding="utf-8") as index_file:
        index_file.write(template.render(
            batchName=p.basename(report_root),
            generated=datetime.now().strftime("%Y-%m-%d %H:%M"),
            operations=_group_for_navigation(steps),
            steps=steps,
            reportCount=sum(len(step["reports"]) for step in steps),
            methodsHref=methods_href,
        ))
    return index_path


######################################################################################################
def export_report_page(source_html: str, dest_html: str, files_dir: str, assets_dir: str) -> None:
    """
    Copy one report page, and every local file it references, so the copy works on its own.

    Args:
        source_html (str): The report page to copy
        dest_html (str): Where to write the copy
        files_dir (str): Directory for the page's figures/, data/, ... folders
        assets_dir (str): Directory for the shared stylesheet and plotly.min.js
    """
    _StepExporter(p.abspath(files_dir), p.abspath(assets_dir)).export_html(source_html, p.abspath(dest_html))


######################################################################################################
def _discover_step_reports(source_dir: str) -> Dict[Tuple[str, ...], List[str]]:
    """
    Find every step report below source_dir, keyed by its step path relative to source_dir
    with any 00_ccs_analysis level removed, e.g. ("GasEquilibration", "6eqe_1", "02_NVT").

    Layouts handled:
        [<operation>/][<run>/...]<protein>/<step>/<report>.html
        [<operation>/][<run>/...]00_ccs_analysis/<protein>/<step>/ccs_report.html
    """
    found: Dict[Tuple[str, ...], List[str]] = {}
    for root, dirs, files in os.walk(source_dir):
        dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS)
        names = [n for n in files if n in REPORT_FILES]
        if not names:
            continue
        parts = p.relpath(root, source_dir).split(os.sep)
        if CCS_DIRNAME in parts:
            parts.remove(CCS_DIRNAME)
        if len(parts) < 2:
            continue
        found.setdefault(tuple(parts), []).extend(p.join(root, n) for n in names)
    for paths in found.values():
        paths.sort(key=lambda rp: REPORT_FILES[p.basename(rp)][1])
    return found


######################################################################################################
class _StepExporter:
    """Copies report pages, and every local file they reference, into one step directory."""

    def __init__(self, step_dir: str, assets_dir: str):
        self.step_dir = step_dir
        self.assets_dir = assets_dir
        self.placed: Dict[str, str] = {}    ## source path -> destination path
        self.claimed: Dict[str, str] = {}   ## destination path -> source path

    def export_html(self, source_html: str, dest_html: str) -> None:
        """Copy an HTML page, rewriting its local src/href links to the exported copies."""
        source_html = p.abspath(source_html)
        self.placed[source_html] = dest_html
        self.claimed[dest_html] = source_html
        with open(source_html, "r", encoding="utf-8") as html_file:
            html = html_file.read()
        source_dir = p.dirname(source_html)
        dest_dir = p.dirname(dest_html)

        def rewrite(match: re.Match) -> str:
            url = match.group(2)
            if not url or url.startswith(("#", "/")) or _SCHEME_RE.match(url):
                return match.group(0)
            path_part, suffix = re.match(r"([^?#]*)(.*)", url).groups()
            source_file = p.normpath(p.join(source_dir, unquote(path_part)))
            if not p.isfile(source_file):
                return match.group(0)
            dest_file = self._place(source_file)
            return match.group(1) + _href(dest_file, dest_dir) + suffix + match.group(3)

        html = _REF_RE.sub(rewrite, html)
        os.makedirs(dest_dir, exist_ok=True)
        with open(dest_html, "w", encoding="utf-8") as out_file:
            out_file.write(html)

    def _place(self, source_file: str) -> str:
        """Copy a referenced file to its place in the portable report (once) and return the destination."""
        source_file = p.abspath(source_file)
        if source_file in self.placed:
            return self.placed[source_file]

        name = p.basename(source_file)
        if name in SHARED_ASSETS:
            dest = p.join(self.assets_dir, name)
            os.makedirs(self.assets_dir, exist_ok=True)
            if not p.isfile(dest) or p.getsize(dest) != p.getsize(source_file):
                shutil.copy2(source_file, dest)
            self.placed[source_file] = dest
            return dest

        dest = self._unique_dest(p.join(self.step_dir, _subdir_for(source_file), name), source_file)
        self.placed[source_file] = dest
        if name.lower().endswith((".html", ".htm")):
            self.export_html(source_file, dest)          ## figure pages link to plotly.min.js
        else:
            os.makedirs(p.dirname(dest), exist_ok=True)
            shutil.copy2(source_file, dest)
        return dest

    def _unique_dest(self, dest: str, source_file: str) -> str:
        stem, ext = p.splitext(dest)
        candidate, counter = dest, 2
        while candidate in self.claimed and self.claimed[candidate] != source_file:
            candidate = f"{stem}_{counter}{ext}"
            counter += 1
        self.claimed[candidate] = source_file
        return candidate


def _subdir_for(source_file: str) -> str:
    """Which folder of the step directory a referenced file belongs in."""
    ext = p.splitext(source_file)[1].lower()
    parent = p.basename(p.dirname(source_file))
    if ext == ".bin" or (parent == "frames" and ext == ".png"):
        return "pixel_maps"
    if ext == ".gif":
        return "clusters"
    if ext in {".csv", ".dat", ".tsv", ".txt"}:
        return "data"
    if ext in {".html", ".htm", ".png", ".svg", ".jpg", ".jpeg", ".pdf"}:
        return "figures"
    return "files"


######################################################################################################
def _open_bundle(report_root: str) -> str:
    """Create the portable report directory (with its marker) if needed and return it."""
    bundle_dir = p.join(report_root, BUNDLE_DIRNAME)
    if p.isdir(bundle_dir):
        _check_ours(bundle_dir)
    os.makedirs(p.join(bundle_dir, "assets"), exist_ok=True)
    if not p.isfile(p.join(bundle_dir, BUNDLE_MARKER)):
        _write_manifest(bundle_dir, [])
    return bundle_dir


def _check_ours(bundle_dir: str) -> None:
    """Refuse to modify a directory of that name that drMD did not create."""
    if os.listdir(bundle_dir) and not p.isfile(p.join(bundle_dir, BUNDLE_MARKER)):
        raise FileExistsError(f"{bundle_dir} exists but was not created by drMD; move it and re-run.")


def _read_manifest(bundle_dir: str) -> List[str]:
    """Operation names in the order they were first exported."""
    try:
        with open(p.join(bundle_dir, BUNDLE_MARKER), "r", encoding="utf-8") as marker:
            return list(json.load(marker).get("operationOrder", []))
    except (OSError, ValueError, AttributeError):
        return []


def _write_manifest(bundle_dir: str, operation_order: List[str]) -> None:
    with open(p.join(bundle_dir, BUNDLE_MARKER), "w", encoding="utf-8") as marker:
        json.dump({"note": "Generated by drMD; drMD rebuilds this directory on every run.",
                   "operationOrder": operation_order}, marker, indent=2)


def _record_operation(bundle_dir: str, operation: str) -> None:
    order = _read_manifest(bundle_dir)
    if operation not in order:
        _write_manifest(bundle_dir, order + [operation])


######################################################################################################
def _href(path: str, from_dir: str) -> str:
    """Relative, URL-quoted link from from_dir to path."""
    return quote(p.relpath(path, from_dir).replace(os.sep, "/"), safe="/._-~")


def _natural_key(text: str) -> list:
    """Sort ESI_2 before ESI_10."""
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", text)]


def _step_sort_key(operation: str, run_parts: List[str], protein: str, step: str, order: List[str]) -> tuple:
    op_rank = order.index(operation) if operation in order else len(order)
    return (op_rank, _natural_key(operation), [_natural_key(r) for r in run_parts],
            _natural_key(protein), _natural_key(step))


def _group_for_navigation(steps: List[Dict]) -> List[Dict]:
    """[{name, groups: [{protein, run, steps: [...]}]}], keeping the order of steps."""
    operations: List[Dict] = []
    for step in steps:
        if not operations or operations[-1]["name"] != step["operation"]:
            operations.append({"name": step["operation"], "groups": []})
        groups = operations[-1]["groups"]
        if not groups or (groups[-1]["protein"], groups[-1]["run"]) != (step["protein"], step["run"]):
            groups.append({"protein": step["protein"], "run": step["run"], "steps": []})
        groups[-1]["steps"].append(step)
    return operations


######################################################################################################
if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Build the portable drMD report for an output directory.")
    parser.add_argument("output_dir", help="drMD batch (or single operation) output directory")
    args = parser.parse_args()
    result = build_operation_report_index(args.output_dir)
    print(f"Created portable report: {result}" if result else "No step reports found.")
