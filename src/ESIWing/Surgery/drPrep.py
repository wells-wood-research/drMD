## BASIC PYTHON LIBRARIES
import os
from os import path as p
import subprocess
import shlex
import string
from shutil import copy
import logging
import pandas as pd
import numpy as np

## drMD MODULES
from UtilitiesCloset import drFixer, drSplash, drListInitiator, drForcefield, drCharger, drMethodsWriter
from ExaminationRoom import drLogger

## PDB // DATAFRAME UTILS
from pdbUtils import pdbUtils

## CLEAN CODE
from typing import Optional, Dict, List, Tuple, Union, Any
from UtilitiesCloset.drCustomClasses import FilePath, DirectoryPath

#####################################################################################

def prep_protocol(config: dict) -> Tuple[str, str, str]:
    """
    Prepares the protocol for the simulation.

    Args:
        config (dict): The configuration dictionary containing the necessary information.

    Returns:
        Tuple[str, str, str]: A tuple containing the merged PDB file, input coordinates file, and Amber parameter files.

    This function prepares the protocol for the simulation by performing the following steps:
    1. Retrieves the output directory from the configuration dictionary.
    2. Creates the preparation directory if it doesn't exist.
    3. Checks if the preparation is already complete by checking for the presence of the necessary files.
    4. If the preparation is already complete, returns the relevant files.
    5. If the preparation is not complete, proceeds with the main preparation protocol.
    6. Splits the input PDB file into protein and ligand files.
    7. Prepares the ligand parameters and outputs the ligand PDB files.
    8. Prepares the protein structure.
    9. Combines the protein and ligand PDB files.
    10. Merges the protein PDB files.
    11. Makes Amber parameter files using TLEAP.
    12. Returns the merged PDB file, input coordinates file, and Amber parameter files.

    If the configuration dictionary does not contain ligand information, the function proceeds with the following steps:
    1. Prepares the protein structure.
    2. Merges the protein PDB files.
    3. Makes Amber parameter files using TLEAP.
    4. Returns the merged PDB file, input coordinates file, and Amber parameter files.

    Note:
        The function assumes that the necessary directories and files are present in the configuration dictionary.
    """

    ## read config for path info
    outDir: DirectoryPath = config["pathInfo"]["outputDir"]
    protName: str = config["proteinInfo"]["proteinName"]
    ## create a prep dir if it doesn't exist
    prepDir: DirectoryPath = p.join(outDir,"00_prep")
    os.makedirs(prepDir,exist_ok=True)

    set_up_logging(outDir, protName)


    skipPrep, prepFiles = choose_to_skip_prep(config=config,
                                               prepDir=prepDir,
                                                 protName=protName)
    
    
    if skipPrep:
        drLogger.log_info(f"Prep steps already complete for {protName}: Skipping ...",True)
        return prepFiles

    drMethodsWriter.add_protein_to_preparation_log(protName)
    ######### MAIN PREP PROTOCOL #########
    if "ligandInfo" in config:
        gasPdb, inputCoordFile, amberParamFile = ligand_prep_protocol(config=config,
                                                                      protName=protName,
                                                                        prepDir=prepDir)


    else:
        gasPdb, inputCoordFile, amberParamFile = no_ligand_prep_protocol(config=config,
                                                                          protName=protName,
                                                                            prepDir=prepDir)


    drLogger.log_info(f"Prep steps complete for {protName}!",True)
    drLogger.close_logging()

    return gasPdb, inputCoordFile, amberParamFile
#####################################################################################
def no_ligand_prep_protocol(config: dict, protName: str, prepDir: DirectoryPath) -> Tuple[FilePath, FilePath, FilePath]:
    ## SPLIT INPUT PDB INTO PROT AND IONS IF PRESENT
    inputPdb: FilePath = config["pathInfo"]["inputPdb"]
    drFixer.renumber_pdb_atom_serials(inputPdb)
    split_input_pdb(inputPdb =inputPdb,
                    config = config,
                    outDir=prepDir)
    ## PREPARE PROTEIN STRUCTURE

    protPdb: FilePath = prepare_protein_structure(config=config, outDir = prepDir, protName=protName)  
    nonCannonicalAminoAcidData = get_non_cannonical_amino_acid_data(protPdb = protPdb, config = config)

    protPrepDir = p.join(prepDir,"PROT")
    if p.isdir(p.join(prepDir, "IONS")):
        wholePrepDir: DirectoryPath = p.join(prepDir,"WHOLE")
        os.makedirs(wholePrepDir,exist_ok=True)
        allPdbs =  [protPdb, p.join(prepDir, "IONS", "IONS.pdb")]
        mergedPdb: FilePath = p.join(wholePrepDir,f"{protName}.pdb")
        pdbUtils.mergePdbs(pdbList=allPdbs, outFile = mergedPdb)
        mergedPdb: FilePath = drFixer.reset_atom_numbers(pdbFile = mergedPdb)
        protPdb = mergedPdb
        protPrepDir = p.join(prepDir,"WHOLE")
    
    if p.isdir(p.join(prepDir, "WATER")):
        removewater(p.join(prepDir, "WATER", "WATER.pdb"), get_esi_cutoff(config), [protPdb])
        wholePrepDir: DirectoryPath = p.join(prepDir,"WHOLE")
        os.makedirs(wholePrepDir,exist_ok=True)
        allPdbs =  [protPdb, p.join(prepDir, "WATER", "WATER.pdb")]
        mergedPdb: FilePath = p.join(wholePrepDir,f"{protName}.pdb")
        pdbUtils.mergePdbs(pdbList=allPdbs, outFile = mergedPdb)
        mergedPdb: FilePath = drFixer.reset_atom_numbers(pdbFile = mergedPdb)
        protPdb = mergedPdb
        protPrepDir = p.join(prepDir,"WHOLE")
    
    
    ## MERGE PROTEIN PDBS
    outName: str = config["pathInfo"]["outputName"]
    ## MAKE AMBER PARAMETER FILES WITH TLEAP
    drLogger.log_info(f"Solvating, Charge Balancing and Creating parameters for {protName}...")

    inputCoordFile, amberParamFile, gasPdb = make_amber_params(outDir = protPrepDir,
                                                    pdbFile= protPdb,
                                                outName= outName, 
                                                nonCannonicalAminoAcidData=nonCannonicalAminoAcidData,
                                                config = config)
    
    drFixer.renumber_pdb_atom_serials(gasPdb)
    gasPdb = drFixer.reset_chains_residues(protPdb, gasPdb, config)

    return gasPdb, inputCoordFile, amberParamFile


## same residue / atom names as SpecialistEquipment/drESI.py (strip_distant_waters)
WATER_RES_NAMES = {"HOH", "WAT", "TIP3", "T3P", "SOL"}
## ions are recognised by residue name, so that a ligand atom called CL, NA or K is not mistaken for one
ION_RES_NAMES = {"NA", "NA+", "CL", "CL-", "K", "K+"}
## atom names of the oxygen of a water molecule: the first atom of every water
WATER_OXYGEN_NAMES = {"O", "OW", "OH2"}

def get_esi_cutoff(config: dict) -> float:
    """Droplet water cutoff (Angstrom) from config["ESIInfo"]["cutoff"], defaulting to 100"""
    esiInfo = config.get("ESIInfo")
    cutoff = None
    if isinstance(esiInfo, dict):
        cutoff = esiInfo.get("cutoff", esiInfo.get("Cutoff"))
    elif esiInfo is not None:
        cutoff = esiInfo
    return float(cutoff) if cutoff is not None else 100.0

def removewater(waterPdb: FilePath, cutoff: float, referencePdbs: List[FilePath]) -> None:
    """
    Removes every water molecule whose closest atom is further than cutoff (Angstrom) from the nearest
    protein atom (any atom in referencePdbs that is not water or a free ion), as in drESI.strip_distant_waters.
    A water is kept or removed as a whole molecule.
    """
    from scipy.spatial import cKDTree
    referenceCoords = []
    for referencePdb in referencePdbs:
        refDf: pd.DataFrame = pdbUtils.pdb2df(referencePdb)
        isSolvent = (refDf["RES_NAME"].astype(str).str.strip().str.upper().isin(WATER_RES_NAMES)
                     | refDf["RES_NAME"].astype(str).str.strip().str.upper().isin(ION_RES_NAMES))
        referenceCoords.append(refDf.loc[~isSolvent, ["X", "Y", "Z"]].to_numpy(dtype=float))
    referenceCoords = np.concatenate(referenceCoords) if referenceCoords else np.empty((0, 3))
    if len(referenceCoords) == 0:
        raise RuntimeError(f"No protein atoms found to measure water distances from for {waterPdb}")
    proteinTree = cKDTree(referenceCoords)

    pdbDf: pd.DataFrame = pdbUtils.pdb2df(waterPdb)
    distances, _ = proteinTree.query(pdbDf[["X", "Y", "Z"]].to_numpy(dtype=float))
    pdbDf["_withinCutoff"] = distances <= cutoff
    ## a water is removed only if all of its atoms are outside the cutoff
    ## (waters are told apart by their oxygens: residue numbers repeat in PDB files of large droplets)
    waterIndex = pdbDf["ATOM_NAME"].astype(str).str.strip().str.upper().isin(WATER_OXYGEN_NAMES).cumsum()
    keepResidue = pdbDf.groupby(waterIndex, sort=False)["_withinCutoff"].transform("any")
    pdbDf = pdbDf[keepResidue].drop(columns="_withinCutoff")
    pdbUtils.df2pdb(pdbDf, waterPdb)

#####################################################################################
def ligand_prep_protocol(config: dict, protName: str, prepDir: DirectoryPath) -> Tuple[str, str, str, str]:
        ## SPLIT INPUT PDB INTO PROT AND ONE FILE PER LIGAND
        inputPdb: FilePath = config["pathInfo"]["inputPdb"]
        drFixer.renumber_pdb_atom_serials(inputPdb)
        split_input_pdb(inputPdb =inputPdb,
                        config = config,
                        outDir=prepDir)
        ## PREPARE LIGAND PARAMETERS, OUTPUT LIGAND PDBS
        drMethodsWriter.add_parameter_to_prep_log(protName, "ligands", config["ligandInfo"])
        ligandPdbs, ligandFileDict = prepare_ligand_parameters(config = config)
        ## PREPARE PROTEIN STRUCTURE

        protPdb = prepare_protein_structure(config=config, outDir = prepDir, protName=protName)
        
        ## GET NON-CANONICAL AMINO ACID DATA (IF PRESENT)
        nonCannonicalAminoAcidData = get_non_cannonical_amino_acid_data(protPdb = protPdb, config = config)
        ## RE-COMBINE PROTEIN AND LIGAND PDB FILES
        wholePrepDir: DirectoryPath = p.join(prepDir,"WHOLE")
        os.makedirs(wholePrepDir,exist_ok=True)
        allPdbs: List[FilePath] = [protPdb] + ligandPdbs
        if p.isdir(p.join(prepDir, "IONS")):
            allPdbs = allPdbs + [p.join(prepDir, "IONS", "IONS.pdb")]
        if p.isdir(p.join(prepDir, "WATER")):
            removewater(p.join(prepDir, "WATER", "WATER.pdb"), get_esi_cutoff(config), [protPdb] + ligandPdbs)
            allPdbs = allPdbs + [p.join(prepDir, "WATER", "WATER.pdb")]
        outName: str = config["pathInfo"]["outputName"]
        mergedPdb: FilePath = p.join(wholePrepDir,f"{protName}.pdb")
        pdbUtils.mergePdbs(pdbList=allPdbs, outFile = mergedPdb)
        ## RESET ATOM NUMBERS AFTER MERGING
        mergedPdb: FilePath = drFixer.reset_atom_numbers(pdbFile = mergedPdb)
        ## MAKE AMBER PARAMETER FILES WITH TLEAP
        inputCoordFile, amberParamFile, gasPdb  = make_amber_params(outDir = wholePrepDir,
                            ligandFileDict=ligandFileDict,
                            nonCannonicalAminoAcidData= nonCannonicalAminoAcidData,
                            pdbFile= mergedPdb,
                            config= config,
                            outName= outName)
        drFixer.renumber_pdb_atom_serials(mergedPdb)
        niceChainsPdb = drFixer.reset_chains_residues(mergedPdb, gasPdb, config)
        return niceChainsPdb, inputCoordFile, amberParamFile

#####################################################################################
def get_non_cannonical_amino_acid_data(protPdb: FilePath, config: dict) -> dict[dict]:
    """
    Looks for non-canonical amino acids in the protein PDB file
    Then gets params from the input directory
    (we have already checked that these are here during the PDB triage step) 

    Args:
        protPdb (str): The path to the protein PDB file.
        config (dict): The configuration dictionary containing the necessary information.

    Returns:
        nonCannonicalAminoAcidData (dict[dict]): parameters for non-canonical amino acids.
    """
    ## unpack config
    inputDir = config["pathInfo"]["inputDir"]
    ncaaResNames = config["miscInfo"].get("nonCanonicalResidueNames", None)
    if ncaaResNames is None:
        drLogger.log_info("No non-canonical amino acids found in the protein.")
        return {}

    nonCannonicalAminoAcidData = {}
    drMethodsWriter.add_parameter_to_prep_log(config["proteinInfo"]["proteinName"], "nonCanonicalResidueNames", ncaaResNames)

    for resName in ncaaResNames:
        mol2 = p.join(inputDir, f"{resName}.mol2")
        frcmod = p.join(inputDir, f"{resName}.frcmod")
        lib = p.join(inputDir, f"{resName}.lib")
        if p.exists(mol2) and p.exists(frcmod) and p.exists(lib):
            nonCannonicalAminoAcidData[resName] = {"mol2": mol2, "frcmod": frcmod, "lib": lib}
    drMethodsWriter.add_parameter_to_prep_log(config["proteinInfo"]["proteinName"], "nonCanonicalResidueData", nonCannonicalAminoAcidData)

    return nonCannonicalAminoAcidData

#####################################################################################   
def choose_to_skip_prep(config: dict, prepDir: DirectoryPath, protName: str) -> Tuple[bool, Optional[Tuple[FilePath, FilePath, FilePath]]]:
    """
    Check if the preparation is already complete and return the relevant files if it is.

    Args:
        config (dict): The configuration dictionary containing the necessary information.
        prepDir (str): The path to the preparation directory.
        protName (str): The name of the protein.

    Returns:
        Tuple[FilePath, FilePath, FilePath]: A tuple containing the paths to the merged PDB file, input coordinates file, and Amber parameter files.
    """
    ## init some false booleans for check later
    amberParamFile = False
    inputCoordFile = False
    pdbFile = False
    ## check if prmtop, inpcrd, and pdb files exist in prep dir

    ## (systems with ions but no ligand are also assembled in WHOLE)
    if "ligandInfo" in config or p.isdir(p.join(prepDir, "IONS")):
        completePrepDir = p.join(prepDir,"WHOLE")
    else:
        completePrepDir = p.join(prepDir,"PROT")

    if p.isdir(p.join(completePrepDir)):
        for file in os.listdir(completePrepDir):
            if p.splitext(file)[1] == ".prmtop":
                amberParamFile: FilePath = p.join(completePrepDir,file)
            elif p.splitext(file)[1] == ".inpcrd":
                inputCoordFile: FilePath = p.join(completePrepDir,file)
            if p.splitext(file)[1] == ".pdb" and file.endswith("_Gas.pdb"):
                pdbFile: FilePath = p.join(completePrepDir, file)

    ## return to drOperator if files already have been made
    if p.isfile(amberParamFile) and p.isfile(inputCoordFile) and p.isfile(pdbFile):
        return True, (pdbFile, inputCoordFile, amberParamFile)
    else:
        return False, None
#####################################################################################
def set_up_logging(outDir, protName):
    ## set up logging
    logDir = p.join(p.dirname(outDir), "00_drMD_logs")
    os.makedirs(logDir, exist_ok=True)
    prepLog: FilePath = p.join(logDir,f"{protName}_prep.log")
    drLogger.setup_logging(prepLog)
    drLogger.log_info(f"Running Prep protocol for {protName}...",True)
#####################################################################################
def find_ligand_charge(ligDf: pd.DataFrame,
                        ligName: str,
                          outDir: DirectoryPath,
                            pH: float) -> int:
    """
    This function uses propka to identify charges on a ligand.
    
    Args:
        ligDf (pd.DataFrame): Ligand DataFrame.
        ligName (str): Ligand name.
        outDir (str): Output directory.
        pH (float): pH value.
        
    Returns:
        int: Total charge of the ligand.
    """
    logDir = p.join(p.dirname(outDir), "00_drMD_logs")
    drLogger.setup_logging(p.join(logDir, "02_ligand_pka_predictions.log"))
    drLogger.log_info(f"Running propka to predict ligand charges for {ligName} at pH {str(pH)}...", True)
    # Change working directory to the output directory
    ## propka3 needs this
    os.chdir(outDir)
    
    # Fix atom names in the ligand dataframe
    ligDf: pd.DataFrame = drFixer.fix_atom_names(ligDf)
    # Remove hydrogen atoms and rename ATOM to HETATM
    ligDf: pd.DataFrame = ligDf[ligDf["ELEMENT"] != "H"]
    ligDf["ATOM"] = "HETATM"
    # Create a temporary pdb file from the ligand dataframe
    tmpPdb: FilePath = p.join(outDir, f"{ligName}.pdb")
    pdbUtils.df2pdb(ligDf, tmpPdb, chain=False)
    
    # Run propka to predict charges on the ligand
    proPkaCommand: str = f"propka3 {tmpPdb}"
    proPkaFile: FilePath = f"{ligName}.pka"
    run_with_log(proPkaCommand, "ligand PKA prediction with propka", proPkaFile, None)
    
    # Read the propka output to extract charge at the specified pH
    with open(proPkaFile, "r") as f:
        pkaPredictions: List[List[str]] = []
        extract = False
        for line in f:
            # Extract predictions from the propka output
            if line.startswith("SUMMARY OF THIS PREDICTION"):
                extract = True
            if extract and line.startswith("-"):
                break
            if extract and not line == "\n":
                pkaPredictions.append(line.split())
        pkaPredictions = pkaPredictions[2:]
        
        # Calculate total charge
        totalCharge = 0
        for pred in pkaPredictions:
            atomType: str = pred[-1][0]
            atomProb: float = float(pred[-2])
            if atomType == "O":
                if atomProb < pH:
                    totalCharge -= 1
            elif atomType == "N":
                if atomProb > pH:
                    totalCharge += 1

    # Clean up temporary files
    # [os.remove(p.join(outDir, file)) for file in os.listdir(outDir) if not p.splitext(file)[1] == ".yaml"]
    drLogger.close_logging()
    return totalCharge

#####################################################################################
def split_input_pdb(inputPdb: FilePath, config: Dict, outDir: DirectoryPath) -> None:
    """
    Split an input PDB file into separate PDB files for each ligand and a protein-only PDB file.

    Args:
        inputPdb (str): The path to the input PDB file.
        config (dict): The configuration dictionary containing information about the ligand.
        outDir (str): The output directory where the split PDB files will be saved.

    Returns:
        None
    """
    # Read whole pdb into a df
    pdbDf: pd.DataFrame = pdbUtils.pdb2df(inputPdb)
    # Write each ligand to a separate pdb file
    ligandInfo: List[dict] = config.get("ligandInfo", None)
    if not ligandInfo is None:
        for ligand in ligandInfo:
            ligandName: str = ligand["ligandName"]
            ligPrepDir: DirectoryPath = p.join(outDir, ligandName)
            os.makedirs(ligPrepDir, exist_ok=True)
            ligDf: pd.DataFrame = pdbDf[pdbDf["RES_NAME"] == ligandName]
            pdbUtils.df2pdb(ligDf, p.join(ligPrepDir, f"{ligandName}.pdb"), chain=False)
            pdbDf.drop(pdbDf[pdbDf["RES_NAME"] == ligandName].index, inplace=True)

    ## extract ions from pdb dataframe
    ionResidueNames = drListInitiator.get_ion_residue_names()

    ionDf = pdbDf[pdbDf["RES_NAME"].isin(ionResidueNames)]
    if len(ionDf) > 0:
        # Write ions to pdb file    
        ionDir = p.join(outDir, "IONS")
        os.makedirs(ionDir, exist_ok=True)
        pdbUtils.df2pdb(ionDf, p.join(ionDir, "IONS.pdb"))

    waterResidueNames = drListInitiator.get_solvent_residue_names()

    waterDf = pdbDf[pdbDf["RES_NAME"].isin(waterResidueNames)]
    if len(waterDf) > 0:
        # Write Waters to pdb file
        waterDf= waterDf[waterDf["ATOM_NAME"] == "O"]    
        waterDir = p.join(outDir, "WATER")
        os.makedirs(waterDir, exist_ok=True)
        pdbUtils.df2pdb(waterDf, p.join(waterDir, "WATER.pdb"))

    # Write protein only to pdb file
    protWaterDf = pdbDf[~pdbDf["RES_NAME"].isin(ionResidueNames)]
    protDf = protWaterDf[~protWaterDf["RES_NAME"].isin(waterResidueNames)]
    protPrepDir: DirectoryPath = p.join(outDir, "PROT")
    os.makedirs(protPrepDir, exist_ok=True)
    pdbUtils.df2pdb(protDf, p.join(protPrepDir, "PROT.pdb"))

#############################  PROTONATION & PDB CREATION ###############################


def ligand_protonation(
    ligand: Dict[str, Union[bool, int, str]],
    ligPrepDir: DirectoryPath,
    ligandName: str,
    ligandPdbs: List[FilePath],
    ligPdb: FilePath) -> Tuple[str, List[str]]:
    """
    Protonates a ligand if specified in the configuration, otherwise performs protonation using Open Babel and pdb4amber.

    Args:
        ligand (Dict[str, Union[bool, int, str]]): A dictionary containing information about the ligand.
                                                   The dictionary should contain the following keys:
                                                   - "protons": Whether to protonate the ligand (bool).
                                                   - "charge": The charge of the ligand (int).
                                                   - "ligandName": The name of the ligand (str).
        ligPrepDir (str): The directory where the ligand files are prepared (str).
        ligandName (str): The name of the ligand (str).
        ligandPdbs (List[str]): A list of ligand pdb files (List[str]).
        ligPdb (FilePath): The path to the ligand pdb file (FilePath).
    Returns:
        Tuple[str, List[str]]: A tuple containing the protonated ligand pdb file (str) and the updated list of ligand pdb files (List[str]).
    """

    # If the ligand is already protonated, return the ligand pdb file
    if ligand["protons"]:
        ligandPdbs.append(ligPdb)
        return ligPdb, ligandPdbs

    # If the ligand is not protonated, perform protonation using Open Babel and pdb4amber
    else:
        # # find pdb ligand pdb file
        ligPdbH: FilePath = p.join(ligPrepDir, f"{ligandName}_H.pdb")

        # Protonate the ligand using Open Babel
        obabelCommand: str = f"obabel {ligPdb} -O {ligPdbH} -h"
        run_with_log(obabelCommand, "Ligand protonation with openbabel", ligPdbH)

        ligandPdbs.append(ligPdbH)
        return ligPdbH, ligandPdbs

###############################  MOL2 CREATION #####################################
def ligand_mol2(
    ligand: Dict[str, Any],
    inputDir: DirectoryPath,
    ligandName: str,
    ligandParamDir: DirectoryPath,
    ligandPrepDir: DirectoryPath,
    ligPdb: FilePath,
    ligandFileDict: Dict[str, str]) -> Tuple[str, Dict[str, str]]:
    """
    Create a mol2 file for the ligand.

    This function looks for a mol2 file from the configuration, then in the ligParamDir.
    If not found, it creates a new mol2 file using antechamber.

    Args:
        ligand (Dict[str, Any]): Ligand information dictionary.
        inputDir (DirectoryPath): Path to the input directory.
        ligandName (str): Name of the ligand.
        ligandParamDir (DirectoryPath): Path to the ligand parameter directory.
        ligandPrepDir (DirectoryPath): Path to the ligand preparation directory.
        ligPdb (FilePath): Path to the ligand pdb file.
        ligandFileDict (Dict[str, str]): Dictionary containing ligand file information.

    Returns:
        Tuple[str, Dict[str, str]]: A tuple containing the path to the mol2 file and the updated lig_file_dict.
    """

    ligLib = False
    # Look for mol2 from config, then in ligParamDir, if not found, create new mol2
    if ligand.get("mol2"):  # Look in config
        drLogger.log_info(f"Using Charges from User Supplied Mol2 for {ligandName}...",True)

        ligMol2: FilePath = p.join(inputDir, f"{ligandName}.mol2")
        ligLib: FilePath = p.join(inputDir, f"{ligandName}.lib")

    elif p.isfile(p.join(ligandParamDir, f"{ligandName}.mol2")):  # Look in ligParamDir
        drLogger.log_info(f"Reusing Mol2 for {ligandName} to get charges...",True)
        ligMol2: FilePath = p.join(ligandParamDir, f"{ligandName}.mol2")
        
    else:  # Convert to mol2 with antechamber
        drLogger.log_info(f"Calculating partial charges for ligand {ligandName}...",True)

        charge: int = int(ligand["charge"])
        ligMol2: FilePath = p.join(ligandPrepDir, f"{ligandName}.mol2")
        # Create antechamber command
        antechamberCommand: str = (
            f"antechamber -i {ligPdb} -fi pdb -o {ligMol2} -fo mol2 -c bcc -s 2 -nc {charge}"
        )
        # Run antechamber and log the command
        antechamberOut = p.join(ligandPrepDir, "sqm.out")
        run_with_log(antechamberCommand, "Ligand charge calculation with antechamber", ligMol2, antechamberOut)
        # Copy to ligParamDir for future use
        copy(ligMol2, p.join(ligandParamDir, f"{ligandName}.mol2"))
    
    # Add mol2 path to lig_file_dict
    ligandFileDict.update({"mol2": ligMol2})
    if  ligLib:
        ligandFileDict.update({"lib": ligLib})

    return ligMol2, ligandFileDict
######################### TOPPAR CREATION ##########################################
def ligand_frcmod(ligand: dict,
                   inputDir: DirectoryPath,
                     ligandName: str,
                       ligParamDir: DirectoryPath,
                         ligPrepDir: DirectoryPath,
                           ligMol2: FilePath,
                             ligFileDict: dict) -> dict:
    """
    Create a frcmod file for a given ligand.

    Args:
        ligand (dict): A dictionary containing information about the ligand.
        inputDir (str): The path to the input directory.
        ligandName (str): The name of the ligand.
        ligParamDir (str): The path to the directory where the ligand parameter files are located.
        ligPrepDir (str): The path to the directory where the ligand preparation files are located.
        ligMol2 (str): The path to the ligand mol2 file.
        ligFileDict (dict): A dictionary containing information about the ligand files.

    Returns:
        dict: A dictionary containing information about the ligand files, including the path to the frcmod file.
    """

    # Look for frcmod from config, then in ligParamDir, if not found, create new frcmod
    if ligand.get("frcmod"):  # Look in config
        # Use the frcmod file from the config
        ligFrcmod: FilePath = p.join(inputDir, f"{ligandName}.frcmod")

    elif p.isfile(p.join(ligParamDir, f"{ligandName}.frcmod")):  # Look in ligParamDir
        # Use the existing frcmod file in ligParamDir
        ligFrcmod: FilePath = p.join(ligParamDir, f"{ligandName}.frcmod")

    else:  # Create new frcmod using parmchk2
        # Create a new frcmod file using parmchk2
        ligFrcmod: FilePath = p.join(ligPrepDir, f"{ligandName}.frcmod")
        parmchk2Command: str = f"parmchk2 -i {ligMol2} -f mol2 -o {ligFrcmod}"
        run_with_log(parmchk2Command, "Ligand parameter generation with parmchk2", ligFrcmod, None)
        copy(ligFrcmod, p.join(ligParamDir, f"{ligandName}.frcmod"))

    # Add frcmod path to ligFileDict
    ligFileDict.update({"frcmod": ligFrcmod})

    return ligFileDict
#####################################################################################
def prepare_ligand_parameters(config: Dict) -> Tuple[List[str], Dict[str, Dict[str, str]]]:
    """
    Prepares the ligand parameters for a given configuration file.

    Args:
        config (dict): The configuration file containing all information needed

    Returns:
        Tuple[List[str], Dict[str, Dict[str, str]]]: A tuple containing two elements:
            - ligandPdbs (List[str]): A list of ligand PDB files.
            - ligandFileDict (Dict[str, Dict[str, str]]): A dictionary containing the ligand file information.
    """
    # read inputs from config file
    outDir: DirectoryPath = config["pathInfo"]["outputDir"]
    ligandInfo: dict = config["ligandInfo"]
    inputDir: DirectoryPath = config["pathInfo"]["inputDir"]
    mainDir: DirectoryPath = p.dirname(config["pathInfo"]["outputDir"])
    # create a dir to save parameter files in (saves re-running on subsequent runs)
    ligParamDir: DirectoryPath = p.join(mainDir,"01_ligand_parameters")
    os.makedirs(ligParamDir,exist_ok=True)
    # initialise list to store pdb files and dict to store all infod
    ligandPdbs: List[FilePath] = []
    ligandFileDict: Dict = {}
    # for each ligand in config
    for ligand in ligandInfo:
        ## init an empty dict to store the ligand file paths
        ligFileDict: Dict = {}
        ## get ligand name
        ligandName: str = ligand["ligandName"]
        ## write to log
        drLogger.log_info(f"Preparing ligand {ligandName}...",True)
        # find files and directories
        ligPrepDir: DirectoryPath = p.join(outDir,"00_prep",ligandName)
        os.chdir(ligPrepDir)
        ## get ligand pdb location
        ligPdb: FilePath = p.join(ligPrepDir, f"{ligandName}.pdb")

        # Protonate the ligand
        drLogger.log_info(f"Protonating ligand {ligandName}...",True)
        ligPdb, ligandPdbs = ligand_protonation(ligand,ligPrepDir,ligandName,ligandPdbs, ligPdb)  

        # deal with atom names in ligand, make sure they are all unique
        ligPdb = ensure_ligand_atoms_are_unique(ligPdb)


        # Create mol2 file
        ligMol2, ligFileDict = ligand_mol2(ligand,inputDir,ligandName,ligParamDir,
                                          ligPrepDir,ligPdb,ligFileDict)
        
        # Create frcmod file
        drLogger.log_info(f"Creating parameter files for ligand {ligandName}...",True)
        ligFileDict = ligand_frcmod(ligand,inputDir,ligandName,ligParamDir,
                                    ligPrepDir,ligMol2,ligFileDict)

        ligandFileDict.update({ligandName:ligFileDict})
    return ligandPdbs, ligandFileDict

#####################################################################################
def ensure_ligand_atoms_are_unique(ligPdb: FilePath) -> FilePath:
    """
    Ensure that all atoms in each ligand residue have unique atom names.
    Names only need to be unique within a residue, so multiple copies of
    the same ligand keep their (template-matching) atom names.

    Args:
        ligPdb (str): Path to the input ligand PDB file.

    Returns:
        str: Path to the output PDB file with unique atom names.
    """
    # Read PDB file
    ligDf = pdbUtils.pdb2df(ligPdb)

    hasDuplicateNames: bool = ligDf.duplicated(subset=["CHAIN_ID", "RES_ID", "ATOM_NAME"]).any()

    if hasDuplicateNames:
        ligDf = rename_heteroatoms(ligDf)

    pdbUtils.df2pdb(ligDf, ligPdb)
    return ligPdb
#####################################################################################
def rename_heteroatoms(pdbDf: pd.DataFrame) -> pd.DataFrame:
    # Generate new names for hydrogens
    letters: List[str] = list(string.ascii_uppercase)
    numbers: List[str] = [str(i) for i in range(1,10)]
    newNameSuffixes: List[str] = [number+letter for letter in letters for number in numbers]

    # Rename hydrogens in the DataFrame
    count: int = 0
    for index, _ in pdbDf.iterrows():
        ## Use element column if available
        if len(pdbDf.loc[index,"ELEMENT"]) > 0:
            pdbDf.loc[index,"ATOM_NAME"] = pdbDf.loc[index,"ELEMENT"]  + newNameSuffixes[count]
        ## Use first letter of atom name if element is not available (will break for 2 letter element names)
        else:
             pdbDf.loc[index,"ATOM_NAME"] = pdbDf.loc[index,"ATOM_NAME"][0]  + newNameSuffixes[count]
        count += 1

    return pdbDf

#####################################################################################
#####################################################################################
def prepare_protein_structure(config: Dict, outDir: DirectoryPath, protName: str) -> FilePath:
    """
    Prepare the protein structure for simulations.

    This function prepares the protein structure by copying the input PDB file
    to the output directory if it doesn't exist.

    Args:
        config (Dict): The configuration dictionary.
        outDir (DirectoryPath): The output directory.
        protName (str): The protein name, used as the key for prep log entries.

    Returns:
       Union[os.PathLike, str]: The PATH to a PDB file.
    """
    # Find files and directories
    protPrepDir: DirectoryPath = p.join(outDir, "PROT")  # Directory to prepare the protein
    os.makedirs(protPrepDir, exist_ok=True)
    os.chdir(protPrepDir)
    protPdb: FilePath = p.join(protPrepDir, "PROT.pdb")  # Path to the protein PDB file
    # Check for PROT.pdb in protPrepDir (won't be there if noLigand)
    if not p.isfile(protPdb):
        # Copy the input PDB file to the output directory
        copy(config["pathInfo"]["inputPdb"], protPdb)
    ## read per-protein config file and return protein PDB if already protonated
    protPdb= sort_out_histidine_names(protPdb)
    protPdb =sort_out_charged_names(protPdb)
    drMethodsWriter.add_parameter_to_prep_log(protName, "chargeMethod", config["miscInfo"].get("chargeMethod", "simple"))
    ## None means keep the protein's native charge; 0 is a real (neutral) target
    ## in ESI, charge is the protein's own charge: ligand charges are not subtracted,
    ## and the droplet's net charge is set separately from the Rayleigh limit
    targetCharge= config["miscInfo"].get("charge")
    if targetCharge is not None:
        targetCharge= int(targetCharge)
    chargeMethod = str(config["miscInfo"].get("chargeMethod", "simple")).lower()
    chargeDetails: dict = {}
    if chargeMethod == "simple":
        protPqr= drCharger.simple_charger(protPdb, targetCharge, chargeDetails)
    elif chargeMethod == "dynamic":
        protPqr= drCharger.dynamic_charger(protPdb, targetCharge, chargeDetails)
    else:
        raise ValueError(f"Unknown chargeMethod {config['miscInfo']['chargeMethod']}: use simple or dynamic")

    ## fix the betafactor and occupancy cols to zero
    protPqr = pdbUtils.pdb2df(protPqr)
    ## log the charge the protein actually ends up with, as TLeap will build it
    drMethodsWriter.add_parameter_to_prep_log(protName, "charge", drCharger.get_tleap_charge(protPqr))
    drMethodsWriter.add_parameter_to_prep_log(protName, "chargeDetails", chargeDetails)
    log_charge_decisions(protName, config, targetCharge, chargeDetails)
    protPqr["OCCUPANCY"] = 0
    protPqr["BETAFACTOR"] = 0
    ## add the element column using the first letter of the ATOM_NAME 
    # (breaks for two-letter element symbols like "Cl", should be ok for proteins)
    protPqr["ELEMENT"] = protPqr["ATOM_NAME"].str[0]
    ## replace OT1 and OT2 with O and OXT

    ## write to pdb file
    protonatedPdb: FilePath = p.join(protPrepDir, "PROT_protonated.pdb")

    pdbUtils.df2pdb(protPqr, protonatedPdb)
    protonatedPdb = replace_c_terminal_oxygen_names(protonatedPdb)

    return protonatedPdb

def log_charge_decisions(protName: str, config: dict, targetCharge, chargeDetails: dict) -> None:
    """Records the charge choices made by the user and by drMD's charger in the methods log."""
    configCharge = config["miscInfo"].get("charge")
    if configCharge is None:
        drMethodsWriter.add_decision_to_log("prep", "No target charge was set, so the protein's native charge was kept.",
                                            madeBy="drMD", subject=protName)
    else:
        drMethodsWriter.add_decision_to_log("prep", f"A protein charge of {configCharge} was requested; "
                                            "the droplet's net charge was set separately to the Rayleigh limit.",
                                            madeBy="user", subject=protName)
    method = chargeDetails.get("method", str(config["miscInfo"].get("chargeMethod")))
    outcome = f"The {method} charge method gave a protein charge of {chargeDetails.get('finalCharge')}"
    pH = chargeDetails.get("pH")
    if pH == "default":
        outcome += " using PDB2PQR's default protonation states"
    elif pH is not None:
        outcome += f" using PROPKA protonation states at pH {pH}"
    drMethodsWriter.add_decision_to_log("prep", outcome + ".", madeBy="drMD", subject=protName)
    if chargeDetails.get("flippedResidues"):
        drMethodsWriter.add_decision_to_log(
            "prep", f"To reach the target charge exactly, these residues were also changed: "
                    f"{', '.join(chargeDetails['flippedResidues'])}.",
            madeBy="drMD", subject=protName)


def replace_c_terminal_oxygen_names(pdbFile: str) -> str:
    pdbDf = pdbUtils.pdb2df(pdbFile)
    dfsToConcat = []
    for chainId, chainDf in pdbDf.groupby("CHAIN_ID"):
        lastResIdInChain = max(chainDf["RES_ID"])
        chainDf.loc[(chainDf["RES_ID"] == lastResIdInChain) & (chainDf["ATOM_NAME"] == "OT1"), "ATOM_NAME"] = "O"
        chainDf.loc[(chainDf["RES_ID"] == lastResIdInChain) & (chainDf["ATOM_NAME"] == "OT2"), "ATOM_NAME"] = "OXT"
        dfsToConcat.append(chainDf)

    newDf = pd.concat(dfsToConcat, axis=0)
    pdbUtils.df2pdb(newDf, pdbFile)
    return pdbFile

#################################################################################
def sort_out_histidine_names(protPdb: str) -> str:
    """
    Rename histidine residues in a PDB file, according to presence of hydrogen names.
    """
    pdbDf = pdbUtils.pdb2df(protPdb)
    histidineNames = {"HIS", "HID", "HIE", "HIP"}

    # Filter for histidine residues
    histDf = pdbDf[pdbDf["RES_NAME"].isin(histidineNames)]

    for chainId, chainDf in histDf.groupby("CHAIN_ID"):
        for resId, resDf in chainDf.groupby("RES_ID"):
            resAtomNames = resDf["ATOM_NAME"].tolist()
            if "HD1" in resAtomNames and "HE2" in resAtomNames:
                # Rename to HIP (doubly protonated)
                pdbDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == resId), "RES_NAME"] = "HIP"
            elif "HD1" in resAtomNames:
                # Rename to HID (protonated at delta nitrogen)
                pdbDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == resId), "RES_NAME"] = "HID"
            elif "HE2" in resAtomNames:
                # Rename to HIE (protonated at epsilon nitrogen)
                pdbDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == resId), "RES_NAME"] = "HIE"
            else:
                # Default to HIS if no protonation pattern detected
                pdbDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == resId), "RES_NAME"] = "HIS"

    # Save the modified DataFrame back to a PDB file
    outputPdb = protPdb.replace(".pdb", "_newHis.pdb")
    pdbUtils.df2pdb(pdbDf, outputPdb)

    return outputPdb
#################################################################################
def sort_out_charged_names(protPdb: str) -> str:
    """ 
    Rename any protonated or deprotonated sites to the correct residue 
    """
    pdbDf = pdbUtils.pdb2df(protPdb)
    chargedResmnames= {"LYS", "LYN", "GLU", "GLH", "ASP", "ASH"}
    chargedDf= pdbDf[pdbDf["RES_NAME"].isin(chargedResmnames)]
    for chainId, chainDf in chargedDf.groupby("CHAIN_ID"):
        for resId, resDf in chainDf.groupby("RES_ID"):
            resAtomNames= resDf["ATOM_NAME"].tolist()
            ## without hydrogens the protonation state can't be read from the atoms, so keep the
            ## residue name as given (otherwise every LYS would become LYN and stay locked neutral)
            if not any(str(atomName).lstrip("0123456789").startswith("H") for atomName in resAtomNames):
                continue
            resNames= resDf["RES_NAME"].tolist()
            currentResName = resNames[0] if resNames else None
            
            # Lysine: LYS (protonated) vs LYN (deprotonated)
            if currentResName in ["LYS", "LYN"]:
                if "HZ3" in resAtomNames:
                    pdbDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == resId), "RES_NAME"] = "LYS"
                else:
                    pdbDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == resId), "RES_NAME"] = "LYN"
            
            # Glutamate: GLU (deprotonated) vs GLH (protonated)
            if currentResName in ["GLU", "GLH"]:
                if "HE2" in resAtomNames:
                    pdbDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == resId), "RES_NAME"] = "GLH"
                else:
                    pdbDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == resId), "RES_NAME"] = "GLU"
            
            # Aspartate: ASP (deprotonated) vs ASH (protonated)
            if currentResName in ["ASP", "ASH"]:
                if "HD2" in resAtomNames:
                    pdbDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == resId), "RES_NAME"] = "ASH"
                else:
                    pdbDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == resId), "RES_NAME"] = "ASP"
    
    outputPdb = protPdb.replace(".pdb", "_RENAMED.pdb")
    pdbUtils.df2pdb(pdbDf, outputPdb)

    return outputPdb
#################################################################################
def detect_disulphides(pdbFile: FilePath) -> List[str]:
    """
    Detect disulphides in a PDB file.
    """
    pdbDf: pd.DataFrame = pdbUtils.pdb2df(pdbFile)
    cysteineDf: pd.DataFrame = pdbDf[pdbDf["RES_NAME"].isin(["CYX", "CYS"])]

    sgDf: pd.DataFrame = cysteineDf[cysteineDf["ATOM_NAME"] == "SG"]

    sgCoords: np.array = sgDf[["X", "Y", "Z"]].values

    distanceMatrixDf = pd.DataFrame(np.sqrt(np.sum((sgCoords[:, np.newaxis, :] - sgCoords[np.newaxis, :, :])**2, axis=-1)),
                                   index=sgDf["RES_ID"].values, columns=sgDf["RES_ID"].values)
    
    disulphidesDf = distanceMatrixDf.applymap(
        lambda x: x < 3.0 and x != 0
    )


    disulphidePairs = [
        (row, col)
        for (row, col), value in disulphidesDf.stack().items()
        if value
    ]
    uniqueDisulphidePairs = {tuple(sorted(pair)) for pair in disulphidePairs}

    return uniqueDisulphidePairs

    
#####################################################################################
def make_amber_params(
    outDir: DirectoryPath,
    pdbFile: FilePath,
    outName: str,
    config : Dict,
    ligandFileDict: Optional = None,
    nonCannonicalAminoAcidData: Optional= None
) -> Tuple[FilePath, FilePath, FilePath]:
    """
    Prepare the protein structure for simulations using Amber.

    Args:
        outDir (DirectoryPath): The output directory.
        pdbFile (FilePath): The path to the input PDB file.
        outName (str): The name of the prepared protein.
        config (Dict): The configuration dictionary; miscInfo forcefield sets the protein and water force fields.
        ligandFileDict (Optional[Dict[str, Dict[str, str]]]): A dictionary containing the paths to
            the mol2 and frcmod files for each ligand. Defaults to None.
        nonCannonicalAminoAcidData (Optional[Dict[str, Dict[str, str]]]): A dictionary containing the paths to
            the mol2, frcmod and lib files for each non-canonical amino acid. Defaults to None.

    Returns:
        Tuple[FilePath, FilePath, FilePath]: The paths to the input coordinate file and the Amber
            parameter files and a pdb file
    """

    drLogger.log_info(f"Preparing parameters for system: {outName}...",True)
    # Change the working directory to the output directory
    os.chdir(outDir)

    ## find disulphides (renumbering first, to cope with disulphides between different chains)
    pdbFile, disulphideAtomPairs = prepare_disulphides(outDir, pdbFile, outName)

    add_ter_at_end(pdbFile)

    pdbFile = make_tleap_compatible_pdb(pdbFile)

    ## Specify force fields based on user input
    forcefieldDict = get_forcefield_dict(config)
    proteinff = forcefieldDict["protein"]
    waterff = forcefieldDict["water"]
    ion1ff = forcefieldDict["ion1"]
    ion2ff = forcefieldDict["ion2"]

    tleapInput, gasPdb = write_tleap_input(outDir, pdbFile, outName, forcefieldDict,
                                           disulphideAtomPairs, ligandFileDict, nonCannonicalAminoAcidData)

    amberParamFile: FilePath = run_tleap(outDir, outName, tleapInput)

    drMethodsWriter.add_parameter_to_prep_log(outName, "forceFields", {
        "protein": proteinff.split('.')[-1],
        "water": waterff.split('.')[-1],
        "ion1": ion1ff.split('.')[-1],
        "ion2": ion2ff.split('.')[-1],
        "general": "gaff2"
    })

    log_ion_counts(outName, gasPdb)

    fix_dihedral_periodicity(outName)

    log_droplet_geometry(outName, pdbFile)

    # Reset chain and residue IDs in Amber PDB file
    gasPdb: FilePath = p.join(outDir, gasPdb)
    inputCoordFile: FilePath = p.join(outDir, f"{outName}.inpcrd")
    return inputCoordFile, amberParamFile, gasPdb
#####################################################################################
def prepare_disulphides(outDir: DirectoryPath, pdbFile: FilePath, outName: str) -> Tuple[FilePath, List[Tuple[int, int]]]:
    """
    Detect disulphides; if any are found, write an Amber-renumbered PDB with CYX residues
    (and no HG atoms on bonded cysteines) and log the pairs.

    Returns:
        Tuple[FilePath, List[Tuple[int, int]]]: The PDB file to load in TLEAP and the disulphide residue pairs
    """
    disulphideAtomPairs: List[Tuple[int, int]] = detect_disulphides(pdbFile)

    ## to cope with disulphides between different chains, we need to first renumber the residues
    ## then redetect the disulphides
    if len(disulphideAtomPairs) > 0:
        amberNumberedPdb: FilePath = p.join(outDir, "PROT_renumbered.pdb") 
        make_amber_renumbered_pdb(pdbFile, amberNumberedPdb)
        disulphideAtomPairs: List[Tuple[int, int]] = detect_disulphides(amberNumberedPdb)
        change_cys_to_cyx(amberNumberedPdb, disulphideAtomPairs)
        remove_hydrogens_for_disulfides(amberNumberedPdb, disulphideAtomPairs)
        cleanPairs= [list(pair) for pair in disulphideAtomPairs]
        drMethodsWriter.add_parameter_to_prep_log(outName, "disulphides", cleanPairs)
        pdbFile = amberNumberedPdb

    return pdbFile, disulphideAtomPairs
#####################################################################################
def get_forcefield_dict(config: Dict) -> dict:
    """
    Look up the force field files for the protein and water models given in config["miscInfo"]["forcefield"].
    """
    systemFF: dict = config["miscInfo"]["forcefield"]
    forcefieldDict= drForcefield.get_forcefield(systemFF['protein'], systemFF["water"])
    return forcefieldDict
#####################################################################################
def write_tleap_input(outDir: DirectoryPath, pdbFile: FilePath, outName: str, forcefieldDict: dict,
                      disulphideAtomPairs: List[Tuple[int, int]], ligandFileDict: Optional,
                      nonCannonicalAminoAcidData: Optional) -> Tuple[FilePath, str]:
    """
    Write the TLEAP input file (no solvation: droplet waters, if any, are already in pdbFile).

    Returns:
        Tuple[FilePath, str]: The TLEAP input file and the name of the gas-phase PDB TLEAP will save (relative to outDir)
    """
    tleapInput: str = p.join(outDir, "TLEAP.in")
    with open(tleapInput, "w") as f:
        # Load Amber force fields 
        f.write(f"source {forcefieldDict['protein']}\n")
        f.write(f"source {forcefieldDict['water']}\n")
        f.write("source leaprc.gaff2\n")

        # Load Amber force fields for ions
        f.write(f"loadamberparams {forcefieldDict['ion1']}\n")
        f.write(f"loadamberparams {forcefieldDict['ion2']}\n")

        write_extra_residue_params(f, ligandFileDict, nonCannonicalAminoAcidData)

        # Load the protein structure
        f.write(f"mol = loadpdb {pdbFile}\n")

        ## make disulphide bonds
        for disulphideAtomPair in disulphideAtomPairs:
            f.write(f"bond mol.{disulphideAtomPair[0]}.SG mol.{disulphideAtomPair[1]}.SG\n")

        # Save the Gas protein structure and parameter files
        gasPdb: str = f"{outName}_Gas.pdb"
        f.write(f"savepdb mol {gasPdb}\n")
        prmTop: FilePath = p.join(outDir, f"{outName}.prmtop")
        inputCoordFile: FilePath = p.join(outDir, f"{outName}.inpcrd")
        f.write(f"saveamberparm mol {prmTop} {inputCoordFile}\n")
        f.write("quit\n")

    return tleapInput, gasPdb
#####################################################################################
def write_extra_residue_params(f, ligandFileDict: Optional, nonCannonicalAminoAcidData: Optional) -> None:
    """
    Write the TLEAP lines that load mol2 / frcmod / lib files for ligands and non-canonical amino acids
    (only for files that exist).
    """
    # Load molecular mechanics parameters for ligand
    if ligandFileDict:
        for ligandName, ligandInfo in ligandFileDict.items():
            ligMol2: FilePath = ligandInfo["mol2"]
            ligFrcmod: FilePath = ligandInfo["frcmod"]
            ligLib: FilePath = ligandInfo.get("lib",False)
            if p.isfile(ligMol2):
                f.write(f"{ligandName} = loadmol2 {ligMol2}\n")
            if p.isfile(ligFrcmod):
                f.write(f"loadamberparams {ligFrcmod}\n")
            if p.isfile(ligLib):
                f.write(f"loadoff {ligLib}\n")

    for ncaaName, ncaaData in (nonCannonicalAminoAcidData or {}).items():
        ncaaMol2: FilePath = ncaaData["mol2"]
        ncaaFrcmod: FilePath = ncaaData["frcmod"]
        ncaaLib: FilePath = ncaaData["lib"]
        if p.isfile(ncaaMol2):
            f.write(f"ncaa = loadmol2 {ncaaMol2}\n")
        if p.isfile(ncaaFrcmod):
            f.write(f"loadamberparams {ncaaFrcmod}\n")
        if p.isfile(ncaaLib):
            f.write(f"loadoff {ncaaLib}\n")
#####################################################################################
def run_tleap(outDir: DirectoryPath, outName: str, tleapInput: FilePath) -> FilePath:
    """
    Run TLEAP on the input file, writing TLEAP.out, and check the prmtop was made.

    Returns:
        FilePath: The Amber parameter (prmtop) file
    """
    tleapOutput: FilePath = p.join(outDir, "TLEAP.out")
    amberParamFile: FilePath = p.join(outDir, f"{outName}.prmtop")
    tleapCommand: str = f"tleap -f {tleapInput} > {tleapOutput}"
    leapLog: FilePath = p.join(outDir, "leap.log")
    run_with_log(tleapCommand, "System Parameterisation with TLEAP", amberParamFile, leapLog)
    return amberParamFile
#####################################################################################
def log_ion_counts(outName: str, pdbFile: FilePath) -> None:
    """
    Count the Cl- and Na+ lines in the TLEAP PDB and add them to the prep log.
    """
    anionCont: int = 0
    cationCont: int = 0
    with open(pdbFile, "r") as f:
        for line in f:
            if line.find("Cl-") != -1:
                anionCont += 1
            if line.find("Na+") != -1:
                cationCont += 1

    drMethodsWriter.add_parameter_to_prep_log(outName, "ionCounts", {
        "anions": anionCont,
        "cations": cationCont
    })
#####################################################################################
def fix_dihedral_periodicity(outName: str) -> None:
    """
    Rewrite {outName}.prmtop (in the working directory) with ParmEd so every dihedral has a
    positive periodicity, as OpenMM requires, and log how many were changed (logged before saving).
    """
    # Execute ParmEd to fix dihedral periodicity
    import parmed as pmd
    # Load the AMBER topology
    amber = pmd.load_file(f"{outName}.prmtop")
    
    # Counter for tracking changes
    changedCount = 0
    
    # Iterate through all dihedrals (torsions) in the system
    for dihedral in amber.dihedrals:
        # OpenMM 7.7+ requires periodicity > 0
        if dihedral.type.per <= 0:
            # Fix: Use absolute value for negative flags, 
            # or set 0 to 1 (with a 0 force constant if needed)
            oldVal = dihedral.type.per
            dihedral.type.per = abs(oldVal) if oldVal != 0 else 1
            changedCount += 1
            
    drMethodsWriter.add_parameter_to_prep_log(outName, "alteredDihedrals", changedCount)
    # Save the corrected file
    amber.save(f"{outName}.prmtop", overwrite=True)
    if changedCount >= 1:
        print(f"--> Detected non-positive dihedral periodicity, fixing periodicity for openMM simulation.\n-->Fixed {changedCount} torsions. Saved to {outName}.prmtop")
#####################################################################################
def log_droplet_geometry(outName: str, pdbFile: FilePath) -> None:
    """
    Add the droplet radius (nm, furthest atom from the centre) and centre of pdbFile to the prep log.
    """
    gaspdbDf= pdbUtils.pdb2df(pdbFile)
    coordinates= gaspdbDf[["X","Y","Z"]].to_numpy()
    ## same centre / distance formula as drESI.define_droplet; pdbFile already contains the droplet waters,
    ## so the furthest atom from the centre is the droplet edge (no extra 55 Angstrom water layer is added here)
    dropletCenter= np.mean(coordinates, axis=0)
    vectors= np.linalg.norm(coordinates - dropletCenter, axis=1)
    radius= float(np.max(vectors))/10
    drMethodsWriter.add_parameter_to_prep_log(outName, "systemRadius", round(radius, 1))
    drMethodsWriter.add_parameter_to_prep_log(outName, "systemCenter", f"({dropletCenter[0]}, {dropletCenter[1]}, {dropletCenter[2]})")
#####################################################################################

def make_amber_renumbered_pdb(inPdb, outPdb):
    inDf = pdbUtils.pdb2df(inPdb)

    outDf = inDf.copy()
    uniqueResidues = []
    seenResidues = set()
    for index, row in inDf.iterrows():
        resTuple = (row["CHAIN_ID"], row["RES_ID"])
        if resTuple not in seenResidues:
            uniqueResidues.append(resTuple)
            seenResidues.add(resTuple)

    newResIdCounter = 0
    for chainId, originalResId in uniqueResidues:
        newResIdCounter += 1
        outDf.loc[(inDf["CHAIN_ID"] == chainId) & (inDf["RES_ID"] == originalResId), "RES_ID"] = newResIdCounter
    

    pdbUtils.df2pdb(outDf, outPdb)


def make_tleap_compatible_pdb(pdbFile: FilePath) -> FilePath:
    """
    Writes a copy of pdbFile (<name>_tleap.pdb) with its identifiers within the fixed-width range
    supported by TLEAP, preserving TER records, and returns the path of the copy.
    """
    with open(pdbFile, "r") as f:
        lines = f.readlines()

    chainIds = list(string.ascii_uppercase + string.digits)
    nextResidueOrder = 0
    currentResidueKey = None
    currentAtomNames = set()
    currentNormalizedResidue = None
    nextAtomId = 1
    normalizedLines = []

    for line in lines:
        if line.startswith("TER"):
            normalizedLines.append("TER\n")
            continue
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            normalizedLines.append(line)
            continue

        chainId = line[21:22].strip() or "A"
        resIdRaw = line[22:26].strip() or "1"
        resName = line[17:20].strip()
        atomName = line[12:16].strip()
        try:
            residueKey = (chainId, int(resIdRaw), resName)
        except ValueError:
            residueKey = (chainId, resIdRaw, resName)

        startsNewResidue = (
            residueKey != currentResidueKey
            or atomName in currentAtomNames
        )
        if startsNewResidue:
            chainIndex, residueIndex = divmod(nextResidueOrder, 9999)
            if chainIndex >= len(chainIds):
                raise ValueError("PDB contains too many residues for TLEAP-compatible chain IDs")
            currentNormalizedResidue = (chainIds[chainIndex], residueIndex + 1)
            nextResidueOrder += 1
            currentResidueKey = residueKey
            currentAtomNames = set()

        currentAtomNames.add(atomName)
        normChain, normResId = currentNormalizedResidue
        atomId = ((nextAtomId - 1) % 99999) + 1
        nextAtomId += 1

        recordType = line[0:6].strip() or "ATOM"
        newLine = (
            f"{recordType:<6}{atomId:>5d} {atomName:<4} {resName:<3} {normChain}{normResId:>4d}"
            f"{line[26:30]}{line[30:38]}{line[38:46]}{line[46:54]}{line[54:60]}{line[60:66]}"
            f"{line[66:76]}{line[76:78]:>2}"
        )
        normalizedLines.append(newLine.rstrip() + "\n")

    ## write a copy: pdbFile keeps the original chain and residue ids, which are restored onto the outputs
    tleapPdb: FilePath = f"{p.splitext(pdbFile)[0]}_tleap.pdb"
    with open(tleapPdb, "w") as f:
        f.writelines(normalizedLines)
    return tleapPdb


def remove_hydrogens_for_disulfides(inPdb, disulphideAtomPairs):
    """
    Deletes HG atoms in Cys residues that form disulphide bonds
    """
    inDf = pdbUtils.pdb2df(inPdb)

    for disulphideAtomPair in disulphideAtomPairs:
        inDf = inDf[~((inDf["RES_ID"] == disulphideAtomPair[0]) & (inDf["ATOM_NAME"] == "HG"))]
        inDf = inDf[~((inDf["RES_ID"] == disulphideAtomPair[1]) & (inDf["ATOM_NAME"] == "HG"))]

    inDf["ATOM_ID"] = range(1, len(inDf) + 1)

    pdbUtils.df2pdb(inDf, inPdb)


def change_cys_to_cyx(inPdb, disulphideAtomPairs):
    """
    Changes Cys residues that form disulphide bonds to CYX"""
    inDf = pdbUtils.pdb2df(inPdb)


    for disulphideAtomPair in disulphideAtomPairs:
        inDf.loc[(inDf["RES_ID"] == disulphideAtomPair[0]), "RES_NAME"] = "CYX"
        inDf.loc[(inDf["RES_ID"] == disulphideAtomPair[1]), "RES_NAME"] = "CYX"

    pdbUtils.df2pdb(inDf, inPdb)
#####################################################################################
class PrepFailedError(RuntimeError):
    """One protein's preparation failed: an ordinary exception, so the rest of the batch carries on"""
    pass
#####################################################################################
def run_with_log(
    command: str,
    stepName: str,
    expectedOutput: Optional[str] = None,
    debugFileToCheck: Optional[str] = None
) -> None:
    """
    Execute a command and log its output.

    Args:
        command (str): The command to execute.
        stepName (str): The name of the step, used in log and error messages.
        expectedOutput (Optional[str], optional): The path to the expected output file. Defaults to None.
        debugFileToCheck (Optional[str], optional): A file for the user to check if the command fails. Defaults to None.

    Returns:
        None
    """
    ## log preparation step
    drLogger.log_info(f"Running: {stepName}")

    ## split command into list
    redirectFile = None
    if isinstance(command, str):
        command = shlex.split(command)
        if ">" in command:
            redirectIndex = command.index(">")
            if redirectIndex + 1 >= len(command):
                raise ValueError(f"Missing output path for command redirection: {command}")
            redirectFile = command[redirectIndex + 1]
            command = command[:redirectIndex]

    try: 
        # Execute the command and capture its output
        result: subprocess.CompletedProcess[str] = subprocess.run(
            command,
            capture_output=True,
            check=True,
            text=True, 
            env = os.environ
        )
    except Exception as errorMessage:
        ## print_prep_failed ends with exit(1); its SystemExit would bypass "except Exception" in drMD.py
        ## and kill the whole batch, so raise a normal exception for this protein instead
        try:
            drSplash.print_prep_failed(errorMessage, stepName, debugFileToCheck)
        except SystemExit:
            pass
        raise PrepFailedError(f"{stepName} failed: {errorMessage}") from errorMessage

    if redirectFile is not None:
        with open(redirectFile, "w") as output:
            output.write(result.stdout or "")
            output.write(result.stderr or "")


    # Log the command output
    if result.stdout:
        drLogger.log_info(f"Command output:\n{result.stdout}")
    if result.stderr:
        logging.error(f"Command error output:\n{result.stderr}")

    
    # Check if the expected output file exists
    if expectedOutput is None or p.isfile(expectedOutput):
        drLogger.log_info(f"{stepName} Completed Successfully")
        return
    else:
        raise FileNotFoundError(f"Expected output:\n{' '*4}{expectedOutput}\n{' '*4}{' '*4} not found for {stepName}.")


#####################################################################################
def add_ter_at_end(pdbFile: str) -> str:
    drLogger.log_info("Adding the terminal tags at the end of the protein")
    residueNames = drListInitiator.get_amino_acid_residue_names()
    with open(pdbFile, "r") as pdbStr:
        pdbAtoms = pdbStr.readlines()

    firstNonProteinIndex = None
    lastProteinIndex = None
    for index, row in enumerate(pdbAtoms):
        stripped = row.strip()
        if not row.startswith(("ATOM", "HETATM")):
            if stripped == "TER":
                continue
            continue
        residueName = row[17:20].strip()
        if residueName in residueNames:
            lastProteinIndex = index
        elif firstNonProteinIndex is None:
            firstNonProteinIndex = index

    if firstNonProteinIndex is not None:
        if pdbAtoms[firstNonProteinIndex - 1].strip() != "TER":
            pdbAtoms.insert(firstNonProteinIndex, "TER\n")
    elif lastProteinIndex is not None and pdbAtoms[lastProteinIndex].strip() != "TER":
        pdbAtoms.insert(lastProteinIndex + 1, "TER\n")

    with open(pdbFile, "w") as f:
        f.writelines(pdbAtoms)

    drLogger.log_info("Terminal tags added successfully")
    return pdbFile

