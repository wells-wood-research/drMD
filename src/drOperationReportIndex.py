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
def build_operation_report_index(reportRoot: str,
                                 orderedOperations: Optional[List[str]] = None) -> Optional[str]:
    """
    Copy every step report found under reportRoot into reportRoot/00_drMD_Report and (re)write its index.

    Steps already in the portable report whose simulation directories have since been deleted
    are kept.

    Args:
        reportRoot (str): A batch output directory (one sub-directory per operation),
                           or a single operation's output directory.
        orderedOperations (list[str] | None): Operation directory names in the order they ran.
    Returns:
        str | None: Path to the portable report's index.html, or None if there are no reports
    """
    export_step_reports(reportRoot, reportRoot, replaceExisting=False)
    return write_report_index(reportRoot, orderedOperations)


######################################################################################################
def export_step_reports(sourceDir: str, reportRoot: str, replaceExisting: bool = True) -> int:
    """
    Copy the step reports found under sourceDir (and the files they use) into the portable
    report in reportRoot.

    Args:
        sourceDir (str): An operation output directory (or a batch directory) to export from
        reportRoot (str): The directory holding 00_drMD_Report; sourceDir must be inside it
        replaceExisting (bool): Clear this operation's previous export first
    Returns:
        int: Number of reports exported
    """
    sourceDir, reportRoot = p.abspath(sourceDir), p.abspath(reportRoot)
    if not p.isdir(sourceDir):
        raise NotADirectoryError(f"Output directory not found: {sourceDir}")
    prefix = [] if sourceDir == reportRoot else p.relpath(sourceDir, reportRoot).split(os.sep)
    if prefix and prefix[0] == "..":
        raise ValueError(f"{sourceDir} is not inside the report root {reportRoot}")

    discovered = _discover_step_reports(sourceDir)
    if not discovered:
        return 0

    bundleDir = _open_bundle(reportRoot)
    assetsDir = p.join(bundleDir, "assets")
    if replaceExisting and prefix and p.isdir(p.join(bundleDir, *prefix)):
        shutil.rmtree(p.join(bundleDir, *prefix))

    nReports = 0
    for relParts, reportPaths in discovered.items():
        stepParts = prefix + list(relParts)
        if len(stepParts) == 2:        ## reportRoot is itself a single operation
            stepParts = [p.basename(reportRoot)] + stepParts
        stepDir = p.join(bundleDir, *stepParts)
        if p.isdir(stepDir):
            shutil.rmtree(stepDir)
        exporter = _StepExporter(stepDir, assetsDir)
        for reportPath in reportPaths:
            exporter.export_html(reportPath, p.join(stepDir, p.basename(reportPath)))
            nReports += 1
        _record_operation(bundleDir, stepParts[0])
    return nReports


######################################################################################################
def write_report_index(reportRoot: str, orderedOperations: Optional[List[str]] = None) -> Optional[str]:
    """
    Write 00_drMD_Report/index.html listing the step reports currently in the portable report.

    Returns:
        str | None: Path to index.html, or None if the portable report holds no step reports
    """
    reportRoot = p.abspath(reportRoot)
    bundleDir = p.join(reportRoot, BUNDLE_DIRNAME)
    if not p.isdir(bundleDir):
        return None

    operationNames = list(orderedOperations or [])
    operationNames += [op for op in _read_manifest(bundleDir) if op not in operationNames]

    steps: List[Dict] = []
    for root, dirs, files in os.walk(bundleDir):
        dirs[:] = [d for d in dirs if d not in BUNDLE_SUBDIRS]
        names = sorted((n for n in files if n in REPORT_FILES), key=lambda n: REPORT_FILES[n][1])
        parts = p.relpath(root, bundleDir).split(os.sep)
        if not names or len(parts) < 3:
            continue
        operation, runParts, protein, step = parts[0], parts[1:-2], parts[-2], parts[-1]
        steps.append({
            "id": "/".join(parts),
            "operation": operation,
            "run": " / ".join(runParts),
            "protein": protein,
            "step": step,
            "reports": [{"title": REPORT_FILES[n][0], "href": _href(p.join(root, n), bundleDir)}
                        for n in names],
            "_sort": _step_sort_key(operation, runParts, protein, step, operationNames),
        })
    if not steps:
        return None
    steps.sort(key=lambda step: step["_sort"])
    for step in steps:
        del step["_sort"]

    methodsHref = None
    methodsReport = p.join(reportRoot, "Full_Methods_Report.md")
    if p.isfile(methodsReport):
        shutil.copy2(methodsReport, p.join(bundleDir, "Full_Methods_Report.md"))
        methodsHref = "Full_Methods_Report.md"

    templateDir = p.dirname(p.abspath(__file__))
    os.makedirs(p.join(bundleDir, "assets"), exist_ok=True)
    shutil.copy2(p.join(templateDir, "operation_report_index.css"),
                 p.join(bundleDir, "assets", "operation_report_index.css"))
    env = Environment(loader=FileSystemLoader(templateDir), autoescape=True)
    template = env.get_template("operation_report_index_template.html")
    indexPath = p.join(bundleDir, "index.html")
    with open(indexPath, "w", encoding="utf-8") as indexFile:
        indexFile.write(template.render(
            batchName=p.basename(reportRoot),
            generated=datetime.now().strftime("%Y-%m-%d %H:%M"),
            operations=_group_for_navigation(steps),
            steps=steps,
            reportCount=sum(len(step["reports"]) for step in steps),
            methodsHref=methodsHref,
        ))
    return indexPath


######################################################################################################
def export_report_page(sourceHtml: str, destHtml: str, filesDir: str, assetsDir: str) -> None:
    """
    Copy one report page, and every local file it references, so the copy works on its own.

    Args:
        sourceHtml (str): The report page to copy
        destHtml (str): Where to write the copy
        filesDir (str): Directory for the page's figures/, data/, ... folders
        assetsDir (str): Directory for the shared stylesheet and plotly.min.js
    """
    _StepExporter(p.abspath(filesDir), p.abspath(assetsDir)).export_html(sourceHtml, p.abspath(destHtml))


######################################################################################################
def _discover_step_reports(sourceDir: str) -> Dict[Tuple[str, ...], List[str]]:
    """
    Find every step report below sourceDir, keyed by its step path relative to sourceDir
    with any 00_ccs_analysis level removed, e.g. ("GasEquilibration", "6eqe_1", "02_NVT").

    Layouts handled:
        [<operation>/][<run>/...]<protein>/<step>/<report>.html
        [<operation>/][<run>/...]00_ccs_analysis/<protein>/<step>/ccs_report.html
    """
    found: Dict[Tuple[str, ...], List[str]] = {}
    for root, dirs, files in os.walk(sourceDir):
        dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS)
        names = [n for n in files if n in REPORT_FILES]
        if not names:
            continue
        parts = p.relpath(root, sourceDir).split(os.sep)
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

    def __init__(self, stepDir: str, assetsDir: str):
        self.stepDir = stepDir
        self.assetsDir = assetsDir
        self.placed: Dict[str, str] = {}    ## source path -> destination path
        self.claimed: Dict[str, str] = {}   ## destination path -> source path

    def export_html(self, sourceHtml: str, destHtml: str) -> None:
        """Copy an HTML page, rewriting its local src/href links to the exported copies."""
        sourceHtml = p.abspath(sourceHtml)
        self.placed[sourceHtml] = destHtml
        self.claimed[destHtml] = sourceHtml
        with open(sourceHtml, "r", encoding="utf-8") as htmlFile:
            html = htmlFile.read()
        sourceDir = p.dirname(sourceHtml)
        destDir = p.dirname(destHtml)

        def rewrite(match: re.Match) -> str:
            url = match.group(2)
            if not url or url.startswith(("#", "/")) or _SCHEME_RE.match(url):
                return match.group(0)
            pathPart, suffix = re.match(r"([^?#]*)(.*)", url).groups()
            sourceFile = p.normpath(p.join(sourceDir, unquote(pathPart)))
            if not p.isfile(sourceFile):
                return match.group(0)
            destFile = self._place(sourceFile)
            return match.group(1) + _href(destFile, destDir) + suffix + match.group(3)

        html = _REF_RE.sub(rewrite, html)
        os.makedirs(destDir, exist_ok=True)
        with open(destHtml, "w", encoding="utf-8") as outFile:
            outFile.write(html)

    def _place(self, sourceFile: str) -> str:
        """Copy a referenced file to its place in the portable report (once) and return the destination."""
        sourceFile = p.abspath(sourceFile)
        if sourceFile in self.placed:
            return self.placed[sourceFile]

        name = p.basename(sourceFile)
        if name in SHARED_ASSETS:
            dest = p.join(self.assetsDir, name)
            os.makedirs(self.assetsDir, exist_ok=True)
            if not p.isfile(dest) or p.getsize(dest) != p.getsize(sourceFile):
                shutil.copy2(sourceFile, dest)
            self.placed[sourceFile] = dest
            return dest

        dest = self._unique_dest(p.join(self.stepDir, _subdir_for(sourceFile), name), sourceFile)
        self.placed[sourceFile] = dest
        if name.lower().endswith((".html", ".htm")):
            self.export_html(sourceFile, dest)          ## figure pages link to plotly.min.js
        else:
            os.makedirs(p.dirname(dest), exist_ok=True)
            shutil.copy2(sourceFile, dest)
        return dest

    def _unique_dest(self, dest: str, sourceFile: str) -> str:
        stem, ext = p.splitext(dest)
        candidate, counter = dest, 2
        while candidate in self.claimed and self.claimed[candidate] != sourceFile:
            candidate = f"{stem}_{counter}{ext}"
            counter += 1
        self.claimed[candidate] = sourceFile
        return candidate


def _subdir_for(sourceFile: str) -> str:
    """Which folder of the step directory a referenced file belongs in."""
    ext = p.splitext(sourceFile)[1].lower()
    parent = p.basename(p.dirname(sourceFile))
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
def _open_bundle(reportRoot: str) -> str:
    """Create the portable report directory (with its marker) if needed and return it."""
    bundleDir = p.join(reportRoot, BUNDLE_DIRNAME)
    if p.isdir(bundleDir):
        _check_ours(bundleDir)
    os.makedirs(p.join(bundleDir, "assets"), exist_ok=True)
    if not p.isfile(p.join(bundleDir, BUNDLE_MARKER)):
        _write_manifest(bundleDir, [])
    return bundleDir


def _check_ours(bundleDir: str) -> None:
    """Refuse to modify a directory of that name that drMD did not create."""
    if os.listdir(bundleDir) and not p.isfile(p.join(bundleDir, BUNDLE_MARKER)):
        raise FileExistsError(f"{bundleDir} exists but was not created by drMD; move it and re-run.")


def _read_manifest(bundleDir: str) -> List[str]:
    """Operation names in the order they were first exported."""
    try:
        with open(p.join(bundleDir, BUNDLE_MARKER), "r", encoding="utf-8") as marker:
            return list(json.load(marker).get("operationOrder", []))
    except (OSError, ValueError, AttributeError):
        return []


def _write_manifest(bundleDir: str, orderedOperations: List[str]) -> None:
    with open(p.join(bundleDir, BUNDLE_MARKER), "w", encoding="utf-8") as marker:
        json.dump({"note": "Generated by drMD; drMD rebuilds this directory on every run.",
                   "operationOrder": orderedOperations}, marker, indent=2)


def _record_operation(bundleDir: str, operation: str) -> None:
    operationNames = _read_manifest(bundleDir)
    if operation not in operationNames:
        _write_manifest(bundleDir, operationNames + [operation])


######################################################################################################
def _href(path: str, fromDir: str) -> str:
    """Relative, URL-quoted link from fromDir to path."""
    return quote(p.relpath(path, fromDir).replace(os.sep, "/"), safe="/._-~")


def _natural_key(text: str) -> list:
    """Sort ESI_2 before ESI_10."""
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", text)]


def _step_sort_key(operation: str, runParts: List[str], protein: str, step: str, operationNames: List[str]) -> tuple:
    opRank = operationNames.index(operation) if operation in operationNames else len(operationNames)
    return (opRank, _natural_key(operation), [_natural_key(r) for r in runParts],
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
