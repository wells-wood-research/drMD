## BASIC PYTHON LIBRARIES
import os
from os import path as p
import numpy as np
import yaml
import argpass
import re
import shlex
import pytraj as pt
import subprocess
from StandardOperations import drManual
from ESIWing.SpecialistEquipment import  drESI
from drOperationReportIndex import build_operation_report_index, BUNDLE_DIRNAME
import MDAnalysis as mda
import io
import logging
import select
import sys
from shutil import copy2, copyfile, rmtree
import math
import copy
from csv import DictReader, DictWriter

## ERROR HANDLING ##

## PARALLELISATION LIBRARIES


## CLEAN CODE
from typing import Optional, Tuple

## operation types drReferral knows how to run (case-insensitive in configs)
OPERATION_TYPES: Tuple[str, ...] = ("Solution", "Vacuum", "VacuumCM", "ESI")
## a VacuumCM operation longer than this many 20 ps chunks prints a warning
CM_CHUNK_WARNING_LIMIT: int = 50

class DirectoryPath:
    def __init__(self, path: str):
        if not p.isdir(path):
            raise ValueError(f"{path} is not a valid directory path")
        self.path = p.abspath(path)

    def __str__(self):
        return self.path

class FilePath:
    def __init__(self, path: str):
        if not p.isfile(path):
            raise ValueError(f"{path} is not a valid file path")
        self.path = p.abspath(path)

    def __str__(self):
        return self.path
    
def main(batchConfigYaml: Optional[FilePath] = None) -> None:
    '''
    Main function for drReferral
    processes input config file
    separated config file into separate files for each operation
    handles ESI desolvation simulations
    Runs drMD

    Args:
        batchConfigYaml (Optional[FilePath]): Path to the batch config YAML file. Ignored when run from the command line, where it is read from the arguments.
    Returns:
        Nothing
    '''
    if __name__ == "__main__":
        batchConfigYaml: FilePath = get_config_input_arg()
    ## read batch config file into a dictionary
    batchConfig: dict = load_batch_config(batchConfigYaml)

    ## Establish file directories (listing the input PDBs fails early if inputDir does not exist)
    outDir: DirectoryPath = batchConfig["pathInfo"]["outputDir"]
    list_pdb_files(batchConfig["pathInfo"]["inputDir"])

    ## every drMD run below adds its HTML reports to one portable report in this output directory
    ## (read by ExaminationRoom.drFullReport in each wing; inherited by the drMD subprocesses)
    os.environ["DRMD_REPORT_ROOT"] = p.abspath(outDir)

    ## Checks to see if the config file has multiple "Operations" or is just a standard config file
    if batchConfig.get('Operations') != None:
        run_operations(batchConfig, outDir)
    ## If the config file is the standard config file then run as normal
    elif batchConfig.get('simulationInfo') != None:
        run_single_config(batchConfig, batchConfigYaml, outDir)

    print("\n")


######################################################################################################
def load_batch_config(batchConfigYaml: FilePath) -> dict:
    '''
    Reads the batch config file, exiting with a message if it cannot be read or is not a YAML mapping

    Args:
        batchConfigYaml (FilePath): Path to the batch config YAML file
    Returns:
        batchConfig (dict): the batch config
    '''
    try:
        batchConfig: dict = read_input_yaml(batchConfigYaml)
    except (FileNotFoundError, yaml.YAMLError, KeyError, TypeError, ValueError) as e:
        print(f"-->{' '*4}Could not read config file {batchConfigYaml}: {e}")
        sys.exit(1)
    ## read_input_yaml returns None for an empty file
    if not isinstance(batchConfig, dict):
        print(f"-->{' '*4}Config file {batchConfigYaml} is empty or is not a YAML mapping.")
        sys.exit(1)
    return batchConfig

######################################################################################################
def run_single_config(batchConfig: dict, batchConfigYaml: FilePath, outDir: str) -> None:
    '''
    Runs a standard (single operation) config file in the GasWing or SolutionWing, then writes the portable report

    Args:
        batchConfig (dict): the config
        batchConfigYaml (FilePath): path to the config file, passed on to drMD
        outDir (str): output directory
    Returns:
        Nothing
    '''
    ## assume if boxGeometry and size are not specified then vacuum simulations are to be ran
    miscInfo: dict = batchConfig.get('miscInfo') or {}
    if miscInfo.get('boxGeometry') is None and miscInfo.get('boxSize') is None:
        drMDCommand = build_drmd_command("GasWing", batchConfigYaml)
        run_drmd(drMDCommand)
    else:
        drMDCommand = build_drmd_command("SolutionWing", batchConfigYaml)
        run_drmd(drMDCommand)

    write_portable_report(outDir)

######################################################################################################
def setup_operations_run(outDir: str) -> None:
    '''
    Removes any old combined methods report and creates the Config_Files directory (in the working directory)

    Args:
        outDir (str): batch output directory
    Returns:
        Nothing
    '''
    combinedReport= p.join(outDir, "Full_Methods_Report.md")
    try:
        os.remove(combinedReport)
    except FileNotFoundError:
        pass

    ## creates a new file for the new config files
    try:
        os.makedirs("Config_Files")
    except FileExistsError:
        print("Directory Config_Files already exists.")
    except PermissionError:
        print("Permission denied: Unable to create Config_Files.")
    except Exception as e:
        print(f"An error occurred: {e}")

######################################################################################################
def run_operations(batchConfig: dict, outDir: str) -> None:
    '''
    Runs each "Operation" in turn, each one starting from the collated outputs of the one before,
    stopping at the first operation that does not complete, then writes the portable report

    Args:
        batchConfig (dict): batch config; its pathInfo is updated as the operations run
        outDir (str): batch output directory
    Returns:
        Nothing
    '''
    validate_operations(batchConfig['Operations'])
    setup_operations_run(outDir)

    orderedOperations: list = []
    for procedure in batchConfig['Operations']:
        orderedOperations.append(procedure['OperationName'])
        if not run_operation(batchConfig, procedure, outDir):
            break

    write_portable_report(outDir, orderedOperations)

######################################################################################################
def validate_operations(operations: list) -> None:
    '''
    Completes every operation's type (and standard simulationInfo) and checks it before any operation runs,
    so a mistake in a later operation is reported straight away rather than after the earlier ones have run

    Args:
        operations (list): the batch config's Operations
    Returns:
        Nothing
    Raises:
        KeyError / ValueError: if an operation has no type, an unknown type, or an unreadable VacuumCM duration
    '''
    for procedure in operations:
        complete_procedure(procedure)
        if procedure["type"] == "VacuumCM":
            ## checks the duration and warns about very long chunk chains
            split_cm_duration(procedure["simulationInfo"][-1]["duration"], procedure["OperationName"])

######################################################################################################
def run_operation(batchConfig: dict, procedure: dict, outDir: str) -> bool:
    '''
    Runs one operation in the wing for its type, then points inputDir at its collated outputs

    Args:
        batchConfig (dict): batch config; its pathInfo is updated for this operation
        procedure (dict): the operation (completed with its type and simulationInfo here)
        outDir (str): batch output directory
    Returns:
        bool: True if the operation completed and the next operation can run
    '''
    ## to run multiple drMD simulations one after the other, pdb files needed to be collated through aftercare
    ## trajectory.pdb (the DCD topology) is never an input structure, so list_pdb_files skips it
    pdbDir: DirectoryPath = batchConfig["pathInfo"]["inputDir"]
    list_pdb_files(pdbDir)

    ##sets up a new outDir for each operation
    newOutDir= outDir+ f"/{procedure['OperationName']}"
    (batchConfig["pathInfo"]).update({"outputDir": newOutDir} )

    complete_procedure(procedure)

    ## Handles the different system types (solution phase, gas phase and ESI simulations)
    if procedure["type"] == "Solution":
        refer_to_wing("SolutionWing", batchConfig, procedure)
    elif procedure["type"] == "Vacuum":
        pdbDir= run_vacuum_operation(batchConfig, procedure, outDir, pdbDir)
    elif procedure["type"] == "ESI":
        result= run_esi_operation(batchConfig, procedure, outDir, pdbDir, newOutDir)
        if result is None:
            return False
        pdbDir, newOutDir= result
    elif procedure["type"] == "VacuumCM":
        result= run_vacuum_cm_operation(batchConfig, procedure, outDir, pdbDir, newOutDir)
        if result is None:
            return False
        pdbDir, newOutDir= result
    else:
        raise ValueError(f"Operation {procedure['OperationName']} has unknown type '{procedure['type']}': use one of {', '.join(OPERATION_TYPES)}")

    return finish_operation(batchConfig, procedure, outDir, pdbDir, newOutDir)

######################################################################################################
def complete_procedure(procedure: dict) -> None:
    '''
    Fills in an operation's type and, for standard operations, its simulationInfo (in place)

    Args:
        procedure (dict): the operation
    Returns:
        Nothing
    Raises:
        KeyError: if no type was given or could be worked out
        ValueError: if the type is not one of OPERATION_TYPES
    '''
    ## accept "Type" as well as "type"
    if procedure.get("type") is None and procedure.get("Type") is not None:
        procedure["type"] = procedure.pop("Type")

    ## handles "condensed" config files that use standard operations configs found in "StandardOpperations"
    ## (ESI operations get their simulationInfo from drESI for each cycle)
    if procedure.get('simulationInfo') == None and str(procedure.get("type")).strip().upper() != "ESI":
        simulationInfo= drManual.standard_operation(procedure['OperationName'])
        if simulationInfo != None:
            procedure.update( {'simulationInfo': simulationInfo['simulationInfo']})
        ## only derive the type from the name if the user did not give one
        if procedure.get("type") is None:
            procedure.update({'type': drManual.get_simulation_type(procedure['OperationName'])})

    ## fail with a clear message if no type was given or derived
    if procedure.get("type") is None:
        raise KeyError(f"Operation {procedure['OperationName']} has no 'type': use one of {', '.join(OPERATION_TYPES)}")

    ## accept any capitalisation of a known type, and reject anything else
    knownTypes: dict = {opType.lower(): opType for opType in OPERATION_TYPES}
    opType= knownTypes.get(str(procedure["type"]).strip().lower())
    if opType is None:
        raise ValueError(f"Operation {procedure['OperationName']} has unknown type '{procedure['type']}': use one of {', '.join(OPERATION_TYPES)}")
    procedure["type"]= opType

######################################################################################################
def refer_to_wing(wingName: str, batchConfig: dict, procedure: dict) -> None:
    '''
    Writes Config_Files/<OperationName>.yaml for the operation and runs it in a drMD wing

    Args:
        wingName (str): drMD module directory, e.g. "GasWing"
        batchConfig (dict): batch config (pathInfo, hardwareInfo, miscInfo ...)
        procedure (dict): the operation
    Returns:
        Nothing
    '''
    write_referral(batchConfig, procedure)
    drMDCommand = build_drmd_command(wingName, f"Config_Files/{procedure['OperationName']}.yaml")
    run_drmd(drMDCommand)

######################################################################################################
def finish_operation(batchConfig: dict, procedure: dict, outDir: str, pdbDir: str, newOutDir: str) -> bool:
    '''
    Adds the operation's methods to the combined methods report and makes its collated outputs
    (and ligand parameters) the input of the next operation

    Args:
        batchConfig (dict): batch config; its inputDir is updated
        procedure (dict): the operation that has just run
        outDir (str): batch output directory
        pdbDir (str): input directory the operation's last run started from
        newOutDir (str): output directory of the operation's last run
    Returns:
        bool: True if the collated outputs exist, so the next operation can run
    '''
    if procedure["type"] == "ESI":
        ## every ESI cycle writes its own methods.md: add them all, in cycle order
        for cycleDir in esi_cycle_dirs(p.join(outDir, procedure["OperationName"])):
            cycleName= f"{procedure['OperationName']} ({p.basename(cycleDir)})"
            combine_method_report(p.join(cycleDir, "methods.md"), outDir, dict(procedure, OperationName= cycleName))
    else:
        combine_method_report(p.join(newOutDir, "methods.md"), outDir, procedure)
    newInDir= newOutDir+ "/00_collated_pdbs/"+ procedure["simulationInfo"][-1]["stepName"]
    (batchConfig["pathInfo"]).update({"inputDir": newInDir})
    carry_over_ligand_params(pdbDir, newInDir, newOutDir)
    if not p.isdir(newInDir):
        print(f"\nNo output PDBs found at {newInDir}: {procedure['OperationName']} did not complete, stopping here.")
        return False
    return True

######################################################################################################
def run_vacuum_operation(batchConfig: dict, procedure: dict, outDir: str, pdbDir: str) -> str:
    '''
    Runs a Vacuum operation in the GasWing on working copies of its inputs with the solvent removed

    Args:
        batchConfig (dict): batch config; its inputDir is pointed at the working copies
        procedure (dict): the operation
        outDir (str): batch output directory
        pdbDir (str): the operation's input directory
    Returns:
        workDir (str): directory of the working copies the operation was run on
    '''
    ## work on copies, so the user's inputs / the previous operation's outputs are never modified
    workDir= p.join(outDir, OPERATION_INPUTS_DIRNAME, procedure["OperationName"])
    pdbFiles= make_working_inputs(pdbDir, workDir)
    (batchConfig["pathInfo"]).update({"inputDir": workDir})
    ## removes water from the (copied) PDB files
    for pdb in pdbFiles:
        waterCount= count_water(pdb)
        if waterCount !=0:
            remove_solvent(pdb)
    refer_to_wing("GasWing", batchConfig, procedure)
    return workDir

######################################################################################################
def run_vacuum_cm_operation(batchConfig: dict, procedure: dict, outDir: str,
                            pdbDir: str, newOutDir: str) -> Optional[Tuple[str, str]]:
    '''
    Runs a VacuumCM operation in the GasWing as a chain of chunks (EM then up to 20 ps of NVT),
    each started from the previous chunk, then combines the chunks and writes their combined report

    Args:
        batchConfig (dict): batch config; its pathInfo is updated for each chunk
        procedure (dict): the operation; its simulationInfo is replaced by each chunk's steps
        outDir (str): batch output directory
        pdbDir (str): the operation's input directory
        newOutDir (str): the operation's output directory
    Returns:
        (pdbDir, newOutDir) of the last chunk, or None if a chunk did not complete
    '''
    procedureName= procedure["OperationName"]
    ## each chunk is an energy minimisation followed by (up to) 20 ps of NVT, started from the previous chunk
    chunkDurations= split_cm_duration(procedure["simulationInfo"][-1]["duration"], procedureName, quiet= True)
    emStep, nvtStep= build_cm_chunk_steps(procedure["simulationInfo"], procedureName)
    for i, chunkDuration in enumerate(chunkDurations):
        procedure["simulationInfo"]= [copy.deepcopy(emStep), dict(copy.deepcopy(nvtStep), duration= chunkDuration)]
        newOutDir= outDir+ f"/{procedureName}/CM_{i+1}"
        (batchConfig["pathInfo"]).update({"outputDir": newOutDir})
        refer_to_wing("GasWing", batchConfig, procedure)
        newInDir= newOutDir+ "/00_collated_pdbs/"+ procedure["simulationInfo"][-1]["stepName"]
        if not p.isdir(newInDir):
            print(f"\nNo output PDBs found at {newInDir}: {procedureName} chunk CM_{i+1} did not complete, stopping here.")
            return None
        (batchConfig["pathInfo"]).update({"inputDir": newInDir})
        carry_over_ligand_params(pdbDir, newInDir, newOutDir)
        pdbDir= newInDir
    combineDir= outDir+ f"/{procedureName}"
    combine_simulation(combineDir, batchConfig, stepName= nvtStep["stepName"])
    run_combined_report(combineDir, f"Config_Files/{procedure['OperationName']}.yaml")
    return pdbDir, newOutDir

######################################################################################################
def esi_settings(batchConfig: dict, procedure: dict) -> dict:
    '''
    Checks and fills in an ESI operation's mode (default Positive) and cutoff (default 100 Angstroms)
    and finds the charge and forcefield in the active miscInfo

    Args:
        batchConfig (dict): batch config
        procedure (dict): the ESI operation; its mode and cutoff are stored in it
    Returns:
        dict: mode, charge, forcefield, cutoff and maxESIIter
    Raises:
        ValueError: if the mode is not Positive or Negative
        KeyError: if no charge is given in miscInfo
    '''
    ## default to positive mode, and store it so write_referral passes it on in ESIInfo
    mode= procedure.get("mode", "Positive")
    if mode not in ("Positive", "Negative"):
        raise ValueError(f"ESI mode must be 'Positive' or 'Negative', not '{mode}'")
    procedure["mode"]= mode

    ## the operation's own miscInfo replaces the top-level one (as in write_referral)
    activeMiscInfo: dict = procedure.get("miscInfo") or batchConfig.get("miscInfo") or {}
    charge= activeMiscInfo.get("charge")
    if charge is None:
        raise KeyError(f"ESI operation {procedure['OperationName']} needs 'charge' in miscInfo "
                       "to work out how many ions to add to the droplet")

    maxESIIter= procedure.get("maxESIIter")

    ## if no cutoff is specified, use the default of 100 Angstroms (10 nm)
    if  procedure.get('cutoff') == None:
        cutoff= 100
        procedure.update({'cutoff': cutoff})
    else:
        cutoff= procedure['cutoff']

    return {"mode": mode, "charge": charge, "forcefield": activeMiscInfo.get("forcefield"),
            "cutoff": cutoff, "maxESIIter": maxESIIter}

######################################################################################################
def run_esi_operation(batchConfig: dict, procedure: dict, outDir: str,
                      pdbDir: str, newOutDir: str) -> Optional[Tuple[str, str]]:
    '''
    Runs an ESI operation as ESI_<n> cycles in the ESIWing (the first builds the droplet, later ones
    remove the waters beyond the cutoff) until no water is left, then combines the cycles

    Args:
        batchConfig (dict): batch config; its pathInfo is updated for each cycle
        procedure (dict): the ESI operation; OperationName is set to <operation>_ESI_<n> during each cycle and restored afterwards
        outDir (str): batch output directory
        pdbDir (str): the operation's input directory
        newOutDir (str): the operation's output directory
    Returns:
        (pdbDir, newOutDir) of the last cycle, or None if a cycle did not complete
    '''
    settings: dict = esi_settings(batchConfig, procedure)
    esiCount= 0
    procedureName= procedure["OperationName"]

    ## number of water molecules left (largest over all PDBs) after the last cycle
    waterCount= 0
    previousWaterCount= None
    operationFailed= False

    ## the first cycle always runs (it builds the droplet), later cycles run while there is still water
    while esiCount == 0 or waterCount >=1:
        esiCount +=1
        pdbDir, newOutDir= run_esi_cycle(batchConfig, procedure, outDir, procedureName, esiCount, waterCount, settings)

        ## input directory is the directory that contains the outputs from the previous simulation
        newInDir= newOutDir+ "/00_collated_pdbs/"+ procedure["simulationInfo"][-1]["stepName"]
        if not p.isdir(newInDir):
            print(f"\nNo output PDBs found at {newInDir}: {procedureName} cycle ESI_{esiCount} did not complete, stopping here.")
            operationFailed= True
            break
        (batchConfig["pathInfo"]).update({"inputDir": newInDir})
        carry_over_ligand_params(pdbDir, newInDir, newOutDir)
        pdbDir= newInDir
        pdbFiles = list_pdb_files(pdbDir)

        ## counts how much water is left: the largest number of water molecules in any of the pdb files
        waterCount= max((count_water(pdb) for pdb in pdbFiles), default=0)
        print(f"\n-->{' '*4}{procedureName} cycle ESI_{esiCount}: {waterCount} water molecules left")

        if esi_cycles_should_stop(procedureName, esiCount, settings["maxESIIter"], waterCount, previousWaterCount):
            break
        previousWaterCount= waterCount
    ## restore the user's operation name for the combined methods report
    procedure["OperationName"]= procedureName
    if operationFailed:
        return None
    combine_simulation_esi(outDir+ f"/{procedureName}", batchConfig)
    return pdbDir, newOutDir

######################################################################################################
def run_esi_cycle(batchConfig: dict, procedure: dict, outDir: str, procedureName: str,
                  esiCount: int, waterCount: int, settings: dict) -> Tuple[str, str]:
    '''
    Runs one ESI_<n> cycle: prepares working copies of the cycle's inputs (droplet or water stripping)
    and runs them in the ESIWing as Config_Files/<operation>_ESI_<n>.yaml

    Args:
        batchConfig (dict): batch config; its pathInfo is pointed at this cycle's working inputs and output directory
        procedure (dict): the ESI operation; its simulationInfo and OperationName are set for this cycle
        outDir (str): batch output directory
        procedureName (str): the user's name for the operation
        esiCount (int): cycle number
        waterCount (int): water molecules left after the previous cycle
        settings (dict): from esi_settings
    Returns:
        (workDir, newOutDir): this cycle's input and output directories
    '''
    ## sets up an incremented ESI simulation
    simulationInfo= drESI.esi_operation(esiCount, waterCount)
    procedure.update( {'simulationInfo': simulationInfo['simulationInfo']})

    ## work on copies of this cycle's inputs, so the user's inputs and the
    ## previous cycle's / operation's collated outputs are never modified
    pdbDir: DirectoryPath = batchConfig["pathInfo"]["inputDir"]
    workDir= p.join(outDir, OPERATION_INPUTS_DIRNAME, procedureName, f"ESI_{esiCount}")
    pdbFiles= make_working_inputs(pdbDir, workDir)
    (batchConfig["pathInfo"]).update({"inputDir": workDir})
    newOutDir= outDir+ f"/{procedureName}/ESI_{esiCount}"
    (batchConfig["pathInfo"]).update({"outputDir": newOutDir})

    ## builds the droplet (first cycle) or removes all waters outside the cutoff distance (later cycles)
    ## PDBs already named for this cycle (e.g. <name>_ESI_<n>.pdb, but not ESI_<n>0) are run as they are
    ## and the other working copies are dropped; this only ever deletes files in workDir
    cyclePattern= re.compile(rf"ESI_{esiCount}(?!\d)")
    cyclePdbs= [pdbs for pdbs in pdbFiles if cyclePattern.search(p.basename(pdbs))]
    if cyclePdbs:
        for pdbs in pdbFiles:
            if pdbs not in cyclePdbs and p.dirname(p.abspath(pdbs)) == p.abspath(workDir):
                os.remove(pdbs)
    else:
        for pdbs in pdbFiles:
            drESI.esi_handler(settings["cutoff"], pdbs, esiCount, settings["mode"], settings["charge"], settings["forcefield"],
                              ligandCharge= total_ligand_charge(batchConfig))
    ## the config is Config_Files/<operation>_ESI_<n>.yaml, so a second ESI operation does not overwrite the first one's
    procedure.update({'OperationName': f'{procedureName}_ESI_{esiCount}'})

    ## run the simulation with the new pdb file
    ## write_referral names the config after OperationName (<operation>_ESI_<n>), so run that file
    refer_to_wing("ESIWing", batchConfig, procedure)
    return workDir, newOutDir

######################################################################################################
def esi_cycles_should_stop(procedureName: str, esiCount: int, maxESIIter: Optional[int],
                           waterCount: int, previousWaterCount: Optional[int]) -> bool:
    '''
    Decides whether to stop the ESI cycles early: when maxESIIter cycles have run or,
    without maxESIIter, when a cycle removed no water (rather than looping forever)

    Returns:
        bool: True to stop
    '''
    ## if a maximum iteration has been specified, stop the simulations when reached
    if maxESIIter != None and esiCount >= maxESIIter:
        return True
    ## without maxESIIter, stop if a cycle removed no water, rather than looping forever
    if maxESIIter == None and waterCount >= 1 and previousWaterCount != None and waterCount >= previousWaterCount:
        print(f"\n-->{' '*4}{procedureName}: cycle ESI_{esiCount} removed no water "
              f"({previousWaterCount} -> {waterCount} water molecules), stopping the ESI cycles here. "
              "Set a larger 'cutoff' or 'maxESIIter' in this operation to change this.")
        return True
    return False

######################################################################################################
LIGAND_PARAM_EXTS = (".mol2", ".frcmod", ".lib", ".prepi", ".prep")

def carry_over_ligand_params(oldInDir: str, newInDir: str, opOutDir: Optional[str] = None) -> None:
    '''
    Copies ligand / non-canonical residue parameter files (mol2, frcmod, lib, prepi)
    into the next operation's input directory, so drPrep can find them there.

    Sources (in order, existing files in newInDir are never overwritten):
        - the previous input directory
        - any 01_ligand_parameters directory generated by the previous operation

    Args:
        oldInDir: input directory of the operation that has just run
        newInDir: input directory for the next operation (00_collated_pdbs/<stepName>)
        opOutDir: output directory of the operation that has just run
    Returns:
        Nothing
    '''
    if not p.isdir(newInDir):
        return

    sourceDirs = [oldInDir]
    if opOutDir is not None:
        sourceDirs += [p.join(opOutDir, "01_ligand_parameters"),
                       p.join(p.dirname(opOutDir), "01_ligand_parameters")]

    for srcDir in sourceDirs:
        if srcDir is None or not p.isdir(srcDir) or p.abspath(srcDir) == p.abspath(newInDir):
            continue
        for fileName in os.listdir(srcDir):
            if p.splitext(fileName)[1].lower() not in LIGAND_PARAM_EXTS:
                continue
            dest = p.join(newInDir, fileName)
            if not p.exists(dest):
                copy2(p.join(srcDir, fileName), dest)

######################################################################################################
## working copies of the inputs of operations that modify PDBs (Vacuum, ESI) go in <outputDir>/00_operation_inputs/<OperationName>
## NOTE: kept outside the drMD output dir of the operation, where the wings would treat it as a run directory
OPERATION_INPUTS_DIRNAME = "00_operation_inputs"

def list_pdb_files(pdbDir: str) -> list:
    '''
    Lists the input PDB files in a directory, skipping trajectory.pdb (the DCD topology written by drMD)

    Args:
        pdbDir: directory to look in
    Returns:
        pdbFiles: full paths of the PDB files
    '''
    return [p.join(pdbDir, pdbFile) for pdbFile in sorted(os.listdir(pdbDir))
            if p.splitext(pdbFile)[1] == ".pdb" and pdbFile != "trajectory.pdb"]

def total_ligand_charge(batchConfig: dict) -> int:
    """Sum of the charges given in ligandInfo (0 if there are no ligands or charges)."""
    total= 0
    for ligand in batchConfig.get("ligandInfo") or []:
        if ligand.get("charge") is not None:
            total += int(ligand["charge"])
    return total

def esi_cycle_dirs(operationDir: str) -> list:
    '''
    Lists the ESI_<n> cycle directories of an ESI operation, in numeric order (ESI_2 before ESI_10)

    Args:
        operationDir (str): the ESI operation's output directory
    Returns:
        list: full paths of the cycle directories (empty if operationDir does not exist)
    '''
    if not p.isdir(operationDir):
        return []
    names = [d for d in os.listdir(operationDir) if re.fullmatch(r"ESI_\d+", d) and p.isdir(p.join(operationDir, d))]
    return [p.join(operationDir, d) for d in sorted(names, key=natural_sort_key)]

def natural_sort_key(name: str) -> list:
    '''
    Sort key that orders numbers numerically, so CM_2 comes before CM_10
    '''
    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", name)]

def make_working_inputs(srcDir: str, workDir: str) -> list:
    '''
    Copies the input PDBs (not trajectory.pdb) and any ligand parameter files from srcDir into workDir,
    so that an operation can modify the copies without touching the user's inputs or a previous operation's outputs.
    Any old workDir (e.g. from an earlier run) is replaced.

    Args:
        srcDir: directory with the input PDB files
        workDir: working directory to create
    Returns:
        pdbFiles: full paths of the copied PDB files
    '''
    if p.abspath(srcDir) == p.abspath(workDir):
        return list_pdb_files(workDir)
    if p.isdir(workDir):
        rmtree(workDir)
    os.makedirs(workDir)
    for pdbFile in list_pdb_files(srcDir):
        copy2(pdbFile, workDir)
    carry_over_ligand_params(srcDir, workDir)
    return list_pdb_files(workDir)

######################################################################################################
## duration units accepted by split_cm_duration, in ps
DURATION_UNITS_PS = {"fs": 1e-3, "ps": 1.0, "ns": 1e3, "us": 1e6, "µs": 1e6, "μs": 1e6}

def parse_duration_ps(duration, operationName: str = "", quiet: bool = False) -> float:
    '''
    Converts a duration such as "50 ps", "0.5ns", "20000 fs", "1 us" (or a bare number, read as ps) to ps
    '''
    if isinstance(duration, (int, float)) and not isinstance(duration, bool):
        if not quiet:
            print(f"-->{' '*4}{operationName}: duration {duration} has no unit, reading it as ps")
        return float(duration)
    match = re.fullmatch(r"\s*([0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\s*([A-Za-zµμ]*)\s*", str(duration))
    if match is None:
        raise ValueError(f"{operationName}: cannot read duration '{duration}', use e.g. '100 ps' or '1 ns'")
    value, unit = match.groups()
    if unit == "":
        if not quiet:
            print(f"-->{' '*4}{operationName}: duration {duration} has no unit, reading it as ps")
        return float(value)
    unitPs = DURATION_UNITS_PS.get(unit) or DURATION_UNITS_PS.get(unit.lower())
    if unitPs is None:
        raise ValueError(f"{operationName}: unknown duration unit '{unit}' in '{duration}', use fs, ps, ns or us")
    return float(value) * unitPs

def build_cm_chunk_steps(simulationInfo: list, operationName: str = "") -> Tuple[dict, dict]:
    '''
    Builds the two steps run in every VacuumCM chunk: an energy minimisation then an NVT step.
    The EM step is the operation's first EM step (or a default one), the NVT step is the operation's
    last step, run as NVT. Any other steps in the operation are not run.
    '''
    lastStep: dict = copy.deepcopy(simulationInfo[-1])
    if str(lastStep.get("simulationType", "NVT")).upper() != "NVT":
        print(f"\n{operationName}: VacuumCM runs its last step ({lastStep['stepName']}) as NVT, not {lastStep.get('simulationType')}")
        lastStep["simulationType"]= "NVT"
    emSteps = [step for step in simulationInfo[:-1] if str(step.get("simulationType", "")).upper() == "EM"]
    if emSteps:
        emStep: dict = copy.deepcopy(emSteps[0])
    else:
        temperature = lastStep.get("temperature", (lastStep.get("temperatureRange") or [300])[0])
        emStep = {"stepName": "01_energy_minimisation", "simulationType": "EM",
                  "temperature": temperature, "maxIterations": -1}
    skippedSteps = [step["stepName"] for step in simulationInfo[:-1] if not (emSteps and step is emSteps[0])]
    if skippedSteps:
        print(f"\n{operationName}: VacuumCM chunks only run {emStep['stepName']} and {lastStep['stepName']}; not running {', '.join(skippedSteps)}")
    if emStep["stepName"] == lastStep["stepName"]:
        raise ValueError(f"{operationName}: the EM step and the last step must have different stepNames")
    return emStep, lastStep

######################################################################################################
def split_cm_duration(duration, operationName: str = "", chunkPs: int = 20, quiet: bool = False) -> list:
    '''
    Splits a VacuumCM duration into chunks of chunkPs, the last chunk being the remainder,
    e.g. "50 ps" -> ["20 ps", "20 ps", "10 ps"]. Durations are written as integers, as drMD expects.
    Warns when there are more than CM_CHUNK_WARNING_LIMIT chunks; quiet=True skips the messages
    (validate_operations has already printed them).
    '''
    totalFs = int(round(parse_duration_ps(duration, operationName, quiet) * 1000))
    if totalFs <= 0:
        raise ValueError(f"{operationName}: the last step's duration ('{duration}') must be greater than 0 for a VacuumCM operation")
    chunkFs = chunkPs * 1000
    nChunks = math.ceil(totalFs / chunkFs)
    lastFs = totalFs - (nChunks - 1) * chunkFs
    lastChunk = f"{lastFs // 1000} ps" if lastFs % 1000 == 0 else f"{lastFs} fs"
    if nChunks > CM_CHUNK_WARNING_LIMIT and not quiet:
        print(f"\n-->{' '*4}WARNING: {operationName}: a VacuumCM duration of {duration} runs as {nChunks} chunks of {chunkPs} ps, "
              f"each a separate drMD run with its own energy minimisation. This will take much longer than one "
              f"Vacuum operation; check the duration is what you meant.")
    return [f"{chunkPs} ps"] * (nChunks - 1) + [lastChunk]

######################################################################################################
def write_portable_report(outDir: str, orderedOperations: Optional[list] = None) -> None:
    """
    Adds any reports not yet collected (e.g. combined VacuumCM reports) to the portable report
    and writes its index page.

    Args:
        outDir (str): The batch output directory
        orderedOperations (list | None): Operation names in the order they were run
    """
    try:
        indexPath = build_operation_report_index(str(outDir), orderedOperations)
    except (OSError, ValueError) as e:
        print(f"\nCould not build the portable report: {e}")
        return
    if indexPath is None:
        print("\nNo HTML reports were produced, so no portable report was written.")
        return
    print(f"\nPortable report: {p.join(p.abspath(outDir), BUNDLE_DIRNAME)}")
    print("    Open index.html in a browser. Copy or zip this whole folder to share it.")

######################################################################################################
def build_drmd_command(moduleName: str, configPath: str) -> list[str]:
    """
    Build a subprocess command for launching drMD with the current Python interpreter.

    Args:
        moduleName (str): Name of the drMD module directory, e.g. "GasWing".
        configPath (str): Path to the config file to pass to the child process.

    Returns:
        list[str]: Command tokens for subprocess execution.
    """
    scriptPath = p.join(p.dirname(p.abspath(__file__)), moduleName, "drMD.py")
    return [sys.executable, scriptPath, "--config", configPath]

######################################################################################################
def write_referral(equipment: dict, procedure: dict) -> None:
    '''
    Writes a new config file to be run in drMD for the operation


    Args:
        equipment: this contains pathInfo and Hardware Info that should stay constant (anything before the operations)
        procedure: this contains simulation info and restraints that should change between operations
    Returns:
        Nothing
    '''

    ## Checks if aftercareInfo is present
    ## if not sets up endpointInfo so that following simulations can run endpointPDBs
    if procedure.get('aftercareInfo') == None:
        stepNames= [procedure["simulationInfo"][-1]["stepName"]]
        endpointInfo= {"stepNames": stepNames}
        aftercareInfo= {"endPointInfo": endpointInfo}
    elif procedure['aftercareInfo'].get('endPointInfo') == None:
        ## work on a copy, so the default end point is not written back into the operation: an ESI operation
        ## is reused for every cycle, and each cycle must collect the end point of its own last step
        aftercareInfo = copy.deepcopy(procedure["aftercareInfo"])
        aftercareInfo.update({"endPointInfo": {"stepNames": [procedure["simulationInfo"][-1]["stepName"]]}})
    else:
        aftercareInfo = procedure["aftercareInfo"]
    
    ##if miscInfo is constant
    if procedure.get("miscInfo") == None:
        referral= { 
        "pathInfo": equipment["pathInfo"],
        "hardwareInfo": equipment["hardwareInfo"],
        "miscInfo": equipment["miscInfo"],
        "simulationInfo": procedure["simulationInfo"],
        'aftercareInfo': aftercareInfo
        }
    
    ## If miscInfo changes between operations
    elif procedure.get("miscInfo") != None:
        referral= { 
        "pathInfo": equipment["pathInfo"],
        "hardwareInfo": equipment["hardwareInfo"],
        "miscInfo": procedure["miscInfo"],
        "simulationInfo": procedure["simulationInfo"],
        'aftercareInfo': aftercareInfo
        }
    
    if equipment.get("ligandInfo") != None:
        referral.update({"ligandInfo": equipment["ligandInfo"]})

    ## if there are restraints to be added
    ## (the operation's own restraints take priority over top-level ones)
    restraints = procedure.get("equilibriationRestraints")
    if restraints is None:
        restraints = equipment.get("equilibriationRestraints")
    if restraints is not None:
        referral.update({"equilibriationRestraints": restraints})
    procedureName= procedure["OperationName"]
    
    if procedure.get("mode") != None and procedure.get("cutoff") != None:
        esiDict= {"mode": procedure["mode"], "cutoff": procedure["cutoff"]}
        referral.update({"ESIInfo": esiDict})

    ## write the new config file
    with open(f'Config_Files/{procedureName}.yaml', 'w') as config:
        yaml.dump(referral, config)
    return 
######################################################################################################
def get_config_input_arg() -> FilePath:
    """
    Sets up argpass to read the config.yaml file from command line
    Reads a YAML file using the "--config" flag with argpass

    Returns:
    - configFile (FilePath)
    """
    # create an argpass parser, read config file,
    parser = argpass.ArgumentParser()
    parser.add_argument("--config")
    args = parser.parse_args()

    configFile: FilePath = args.config

    return configFile

######################################################################################################   
def read_input_yaml(configFile: FilePath) -> dict:
    """
    Reads YAML file into a dict

    Args:
        configFile (FilePath): Path to the YAML configuration file.

    Returns:
    - config (dict): Parsed YAML content as a dictionary.
    """
    yellow = "\033[33m"
    reset = "\033[0m"
    teal = "\033[38;5;37m"
    try:
        with open(configFile, "r") as yamlFile:
            config: dict = yaml.safe_load(yamlFile)
            return config
    except FileNotFoundError:
        print(f"-->{' '*4}Config file {configFile} not found.")
        exit(1)
    except yaml.YAMLError as exc:
        print(f"-->{' '*4}{yellow}Error while parsing YAML file:{reset}")
        if hasattr(exc, 'problem_mark'):
            mark = exc.problem_mark
            print(f"{' '*7}Problem found at line {mark.line + 1}, column {mark.column + 1}:")
            if exc.context:
                print(f"{' '*7}{exc.problem} {exc.context}")
            else:
                print(f"{' '*7}{exc.problem}")
            print(f"{' '*7}Please correct the data and retry.")
        else:
            print(f"{' '*7}Something went wrong while parsing the YAML file.")
            print(f"{' '*7}Please check the file for syntax errors.")
        print(f"\n{teal}TIP:{reset} Large language models (LLMs) like GPT-4 can be helpful for debugging YAML files.")
        print(f"{' '*5}If you get stuck with the formatting, ask a LLM for help!")
        exit(1)

######################################################################################################
def read_config(configYaml: str) -> dict:
    """
    Reads a config.yaml file and returns its contents as a dictionary.
    This is performed by drOperator on automatically generated configs,

    Args:
        configYaml (str): The path to the config.yaml file.

    Returns:
        dict: The contents of the config.yaml file as a dictionary.
    """
    try:
        # Open the config.yaml file and read its contents into a dictionary
        with open(configYaml, "r") as yamlFile:
            config: dict = yaml.safe_load(yamlFile)
    except FileNotFoundError:
        raise FileNotFoundError(f"config file {configYaml} not found")
    except yaml.YAMLError as exc:
        raise yaml.YAMLError("Error parsing YAML file:", exc)

    return config
######################################################################################################
def count_water(pdbFileName: str) -> int:
    """
    Reads a pdbfile to count the number of water molecules present

    Args:
        pdbFileName (str): file path to pdbfile 

    Returns:
        water_count(int): number of water molecules (residues, not atoms) in the pdb file.
    """
    waterCount=0
    previousResidue= None
    with open(pdbFileName, 'r') as pdb:
        for line in pdb:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            ## a new residue starts whenever resName/chain/resSeq/iCode changes (as in drESI.strip_distant_waters)
            residue= line[17:27]
            if residue != previousResidue and line[17:21].strip().upper() in drESI.WATER_RES_NAMES:
                waterCount +=1
            previousResidue= residue
    return waterCount
######################################################################################################
def remove_solvent(pdbFile: str) -> None:
    """
    removes all solvent and Ions in the pdb file for vacuum simulations using pytraj

    Args:
        pdbFile(str): file path to pdbfile 
    """
    
    traj= pt.load(pdbFile)
    ## pytraj's Trajectory.strip() modifies traj in place, so strip each selection that is present, then write traj
    ## (hydrogens are kept: the protein needs them)
    for mask in [f":{resName}" for resName in sorted(drESI.WATER_RES_NAMES)] + [":Na+", ":Cl-"]:
        if len(traj.top.select(mask)) > 0:
            traj.strip(mask)
    pt.write_traj(f"{pdbFile}", traj, overwrite=True)

######################################################################################################
def run_drmd(command, printOutput= True,logOutput=False, check=True, *args, **kwargs):
    """
    runs drMD as a command and prints the output 

    Args:
        command (str): command to run drMD (a string is split with shlex; a list is used as-is)
        printOutput (bool): Whether to echo the command's stdout/stderr in real time. Defaults to True.
        logOutput (bool): Whether to log the captured stdout/stderr after the command finishes. Defaults to False.
        check (bool): Whether to raise an exception if the command exits with a non-zero return code. Defaults to True.
        *args (tuple): Not used (passing them to subprocess.Popen is commented out).
        **kwargs (dict): Not used (passing them to subprocess.Popen is commented out).
    """
    if isinstance(command, str):
        commandParts = shlex.split(command)
    else:
        commandParts = list(command)

    logging.debug(f"Running command: {commandParts}")
    process = subprocess.Popen(  # type: ignore
        commandParts,
        shell=False,
        bufsize=1,  # Output is line buffered, required to print output in real time
        universal_newlines=True,  # Required for line buffering
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        #*args,
        #**kwargs,
    )
    stdoutbuf = io.StringIO()
    stderrbuf = io.StringIO()
    stdoutFileno = process.stdout.fileno()  # type: ignore
    stderrFileno = process.stderr.fileno()  # type: ignore
    # This returns None until the process terminates
    while process.poll() is None:

        # select() waits until there is data to read (or an "exceptional case") on any of the streams
        readready, writeready, exceptionready = select.select(
            [process.stdout, process.stderr],
            [],
            [process.stdout, process.stderr],
            0.5,
        )

        # Check if what is ready is a stream, and if so, which stream.
        # Copy the stream to the buffer so we can use it,
        # and print it to stdout/stderr in real time if printOutput is True.
        for stream in readready:
            if stream.fileno() == stdoutFileno:
                line = process.stdout.readline()  # type: ignore
                stdoutbuf.write(line)
                if printOutput:
                    sys.stdout.write(line)
            elif stream.fileno() == stderrFileno:
                line = process.stderr.readline()  # type: ignore
                stderrbuf.write(line)
                if printOutput:
                    sys.stderr.write(line)
            else:
                raise Exception(
                    f"Unknown file descriptor in select result. Fileno: {stream.fileno()}"
                )

        # If what is ready is an exceptional situation, blow up I guess;
        # I haven't encountered this and this should probably do something more sophisticated.
        for stream in exceptionready:
            if stream.fileno() == stdoutFileno:
                raise Exception("Exception on stdout")
            elif stream.fileno() == stderrFileno:
                raise Exception("Exception on stderr")
            else:
                raise Exception(
                    f"Unknown exception in select result. Fileno: {stream.fileno()}"
                )

    # Check for any remaining output after the process has exited.
    # Without this, the last line of output may not be printed,
    # if output is buffered (very normal)
    # and the process doesn't explicitly flush upon exit
    # (also very normal, and will definitely happen if the process crashes or gets KILLed).
    for stream in [process.stdout, process.stderr]:
        for line in stream.readlines():
            if stream.fileno() == stdoutFileno:
                stdoutbuf.write(line)
                if printOutput:
                    sys.stdout.write(line)
            elif stream.fileno() == stderrFileno:
                stderrbuf.write(line)
                if printOutput:
                    sys.stderr.write(line)

    # We'd like to just seek(0) on the stdout/stderr buffers, but "underlying stream is not seekable",
    # So we create new buffers above, write to them line by line, and replace the old ones with these.
    process.stdout.close()  # type: ignore
    stdoutbuf.seek(0)
    process.stdout = stdoutbuf
    process.stderr.close()  # type: ignore
    stderrbuf.seek(0)
    process.stderr = stderrbuf

    if check and process.returncode != 0:
        msg = f"Command failed with exit code {process.returncode}: {command}"
        logging.error(msg)
        logging.info(f"stdout: {process.stdout.getvalue()}")
        logging.info(f"stderr: {process.stderr.getvalue()}")
        raise Exception(msg)

    logging.info(f"Command completed with return code {process.returncode}: {command}")

    # The user may have already seen the output in std out/err,
    # but logging it here also logs it to syslog (if configured).
    if logOutput:
        # Note that .getvalue() is not (always?) available on normal Popen stdout/stderr,
        # but it is available on our StringIO objects.
        # .getvalue() doesn't change the seek position.
        logging.info(f"stdout: {process.stdout.getvalue()}")
        logging.info(f"stderr: {process.stderr.getvalue()}")

    # Now that we've set stdout/err to StringIO objects,
    # we can return the Popen object as a MagicPopen object.
    
    return process

######################################################################################################


def combine_simulation(outDir: FilePath, batchConfig: dict, stepName: Optional[str] = None) -> None:
    """
    Combines the results of multiple simulations into a single output directory.

    Args:
        outDir (FilePath): The base output directory containing simulation subDirectories.
        batchConfig (dict): The batch configuration dictionary; input PDB files are listed from batchConfig["pathInfo"]["inputDir"].
        stepName (str | None): If given, only this step's outputs are combined from each chunk
                               (VacuumCM chunks also contain an energy minimisation step)
    """
    # Get all subDirectories in the output directory, in numeric order (CM_2 before CM_10)
    subDirs = sorted([d for d in os.listdir(outDir) if p.isdir(p.join(outDir, d)) and not d.startswith("00_")], key=natural_sort_key)
    pdbDir= batchConfig["pathInfo"]["inputDir"]
    pdbFiles = list_pdb_files(pdbDir) if pdbDir else []
    # Create a combined output directory
    for pdbFile in pdbFiles:

        protDir= p.join(outDir, p.basename(pdbFile).removesuffix(".pdb"), "00_combined_simulation")
        os.makedirs(protDir, exist_ok=True)
        trajectoryFiles = []
        with open (p.join(protDir, "vitals_report.csv"), "w") as vitalsReport:
            fieldNames= ['#"Step"','Time (ps)',"Potential Energy (kJ/mole)","Kinetic Energy (kJ/mole)","Total Energy (kJ/mole)","Temperature (K)","Box Volume (nm^3)","Density (g/mL)"]
            writer=DictWriter(vitalsReport, fieldnames=fieldNames)
            writer.writeheader()
            stepOffset=0
            timeOffset=0
            for subDir in subDirs:
                subDirPath = p.join(outDir, subDir)
                for root, dirs, files in os.walk(subDirPath):
                    ## walk step directories and files in numeric order too
                    dirs.sort(key=natural_sort_key)
                    for file in sorted(files, key=natural_sort_key):
                        if stepName is not None and stepName not in p.relpath(root, subDirPath).split(os.sep):
                            continue
                        if root.find(p.basename(pdbFile).removesuffix(".pdb")) != -1 and root.find("CM_") != -1:
                            sourceFile = p.join(root, file)
                            if file.endswith("trajectory.pdb"):
                                copyfile(sourceFile,   p.join(protDir, "trajectory.pdb"))
                            elif file.endswith(".dcd"):
                                trajectoryFiles.append(sourceFile)
                            elif file == "vitals_report.csv":
                                with open(sourceFile, "r", newline="") as inputCsv:
                                    reader = DictReader(inputCsv)

                                    lastStep = stepOffset
                                    lastTime = timeOffset
                                    for row in reader:
                                        row['#"Step"'] = str(
                                            int(row['#"Step"']) + stepOffset
                                        )
                                        row["Time (ps)"] = str(
                                            float(row["Time (ps)"]) + timeOffset
                                        )

                                        writer.writerow(row)
                                        lastStep = int(row['#"Step"'])
                                        lastTime = float(row["Time (ps)"])
                                    stepOffset = lastStep
                                    timeOffset = lastTime

        traj= pt.iterload(trajectoryFiles, top= p.join(protDir, "trajectory.pdb"))
        traj.save(p.join(protDir, "trajectory.dcd"), overwrite=True)

def combine_simulation_esi(outDir: FilePath, batchConfig: dict) -> None:
    """
    Combines the ESI_<n> cycles of one ESI operation, in cycle order, into
    <outDir>/<protein>/00_combined_simulation (trajectory.pdb, trajectory.dcd, vitals_report.csv).
    Later cycles have fewer atoms (waters removed); their missing atoms are written at 999 Å.
    NOTE: atoms are matched by position in the file, so only atoms before the first removed water
    (i.e. the protein) are guaranteed to be the same atom in every frame.

    Args:
        outDir (FilePath): The output directory of the ESI operation (contains ESI_1, ESI_2, ...).
        batchConfig (dict): Config whose inputDir holds the PDBs of the last cycle (gives the protein names).
    """
    # ESI cycle directories of this operation, in numeric order (ESI_2 before ESI_10)
    cycleDirs = [p.basename(d) for d in esi_cycle_dirs(outDir)]
    pdbDir= batchConfig["pathInfo"]["inputDir"] if batchConfig else None
    pdbFiles = list_pdb_files(pdbDir) if pdbDir and p.isdir(pdbDir) else []
    # Create a combined output directory
    for pdbFile in pdbFiles:
        protName= p.basename(pdbFile).removesuffix(".pdb")
        protDir= p.join(outDir, protName, "00_combined_simulation")
        os.makedirs(protDir, exist_ok=True)
        ## (topology, trajectory) pairs for every step of every cycle, in the order they were run
        segments = []
        with open (p.join(protDir, "vitals_report.csv"), "w") as vitalsReport:
            fieldNames= ['#"Step"','Time (ps)',"Potential Energy (kJ/mole)","Kinetic Energy (kJ/mole)","Total Energy (kJ/mole)","Temperature (K)","Box Volume (nm^3)","Density (g/mL)"]
            writer=DictWriter(vitalsReport, fieldnames=fieldNames)
            writer.writeheader()
            stepOffset=0
            timeOffset=0
            for cycleDir in cycleDirs:
                runDir = p.join(outDir, cycleDir, protName)
                if not p.isdir(runDir):
                    continue
                for stepName in sorted(os.listdir(runDir), key=natural_sort_key):
                    stepDir = p.join(runDir, stepName)
                    if not p.isdir(stepDir):
                        continue
                    topologyFile = p.join(stepDir, "trajectory.pdb")
                    trajectoryFile = p.join(stepDir, "trajectory.dcd")
                    if p.isfile(topologyFile) and p.isfile(trajectoryFile):
                        segments.append((topologyFile, trajectoryFile))
                    vitalsFile = p.join(stepDir, "vitals_report.csv")
                    if p.isfile(vitalsFile):
                        with open(vitalsFile, "r", newline="") as inputCsv:
                            reader = DictReader(inputCsv)

                            lastStep = stepOffset
                            lastTime = timeOffset
                            for row in reader:
                                row['#"Step"'] = str(
                                    int(row['#"Step"']) + stepOffset
                                )
                                row["Time (ps)"] = str(
                                    float(row["Time (ps)"]) + timeOffset
                                )

                                writer.writerow(row)
                                lastStep = int(row['#"Step"'])
                                lastTime = float(row["Time (ps)"])
                            stepOffset = lastStep
                            timeOffset = lastTime

        if not segments:
            print(f"\n-->{' '*4}No ESI trajectories found for {protName} in {outDir}, not combining them")
            continue

        ## the first segment (the full droplet) sets the topology of the combined trajectory
        copyfile(segments[0][0], p.join(protDir, "trajectory.pdb"))
        initialUniverse= mda.Universe(segments[0][0])
        masterUniverse= mda.Merge(initialUniverse.atoms)
        totalAtoms= initialUniverse.atoms.n_atoms
        with mda.Writer(p.join(protDir, "trajectory.dcd"), totalAtoms) as w:
            for topologyFile, trajectoryFile in segments:
                universe= mda.Universe(topologyFile, trajectoryFile)
                smallAtomCount= universe.atoms.n_atoms
                if smallAtomCount > totalAtoms:
                    print(f"\n-->{' '*4}{trajectoryFile} has more atoms than the first ESI cycle, leaving it out of the combined trajectory")
                    continue
                for ts in universe.trajectory:
                    framePosition= np.full((totalAtoms, 3), 999.0)
                    framePosition[:smallAtomCount, :] = universe.atoms.positions
                    masterUniverse.atoms.positions= framePosition
                    w.write(masterUniverse.atoms)

def combine_method_report(methodReport:str, outDir:str, operationConfig: dict) -> None:
    combinedReport= p.join(outDir, "Full_Methods_Report.md")
    operationName= operationConfig.get("OperationName", "Unknown Operation")
    operationType= str(operationConfig.get("type", "")).lower()
    if operationType == "solution":
        version= "SolutionWing"
    elif operationType == "vacuum" or operationType == "vacuumcm":
        version= "GasWing"
    elif operationType == "esi":
        version= "ESIWing"
    else:
        version= "Unknown Version"
    ## no methods.md is written when miscInfo writeMyMethodsSection is False (or the operation failed)
    if not p.isfile(methodReport):
        print(f"\n-->{' '*4}No methods report found at {methodReport}, leaving {operationName} out of {combinedReport}")
        return
    with open(combinedReport, "a") as combinedFile:
        combinedFile.write(f"# Methods Report for {operationName}\n\n")
        combinedFile.write(f"The following operation was run using the {version} version of drMD.\n\n")
        with open(methodReport, "r") as methodFile:
            combinedFile.write(methodFile.read())
            combinedFile.write("\n\n")


######################################################################################################
def run_combined_report(combinedDir: str, batchConfig: dict) -> None:
    reportScript = p.join(
        p.dirname(p.abspath(__file__)),
        "GasWing",
        "drCombinedReport.py",
    )

    run_drmd(
        [
            sys.executable,
            reportScript,
            combinedDir,
            "--config",
            batchConfig
        ]
    )
######################################################################################################

if __name__ == "__main__":
    main()