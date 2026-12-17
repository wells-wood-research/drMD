## BASIC PYTHON LIBRARIES
import os
import sys
from os import path as p

## drMD LIBRARIES
from ExaminationRoom import drLogger

## CLEAN CODE
from typing import Dict

## Set by drReferral to the batch output directory, so every operation's reports go into one portable report
REPORT_ROOT_ENV_VAR = "DRMD_REPORT_ROOT"


######################################################################################################
def load_report_builder():
    """Import drOperationReportIndex, which lives in drMD's src directory and is shared by every wing."""
    srcDir = p.dirname(p.dirname(p.dirname(p.abspath(__file__))))
    if srcDir not in sys.path:
        sys.path.append(srcDir)
    import drOperationReportIndex
    return drOperationReportIndex


######################################################################################################
def full_report_handler(batchConfig: dict) -> None:
    """
    Copies this operation's HTML reports into the portable report (00_drMD_Report) and rewrites its index.

    Runs before directory_cleanup_handler, so the reports survive removeStepDirs / removeAllSimulationDirs.
    When run by drReferral the portable report sits in the batch output directory and collects every
    operation; otherwise it sits in this operation's output directory.

    Args:
        batchConfig (dict): The batch configuration dictionary.
    Returns:
        None
    """
    aftercareInfo: Dict = batchConfig.get("aftercareInfo", {})
    if not aftercareInfo.get("fullReport", True):
        return

    drOperationReportIndex = load_report_builder()
    outDir: str = p.abspath(batchConfig["pathInfo"]["outputDir"])
    reportRoot: str = p.abspath(os.environ.get(REPORT_ROOT_ENV_VAR) or outDir)
    if p.relpath(outDir, reportRoot).startswith(".."):
        reportRoot = outDir     ## not part of that batch

    try:
        nReports = drOperationReportIndex.export_step_reports(outDir, reportRoot)
        indexPath = drOperationReportIndex.write_report_index(reportRoot)
    except (OSError, ValueError) as e:
        drLogger.log_info(f"Could not build the portable report: {e}", True, True)
        return

    if not nReports:
        drLogger.log_info("No HTML simulation reports were found to add to the portable report.", True)
    if indexPath:
        drLogger.log_info(f"Portable report: {indexPath}", True)
