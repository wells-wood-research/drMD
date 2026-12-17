## BASIC PYTHON LIBRARIES
import os
from os import path as p
import pandas as pd
import yaml

## drMD LIBRARIES
from Surgery import drPrep
from UtilitiesCloset import drFixer, drListInitiator
from ExaminationRoom import drLogger

## PDB // DATAFRAME UTILS
from pdbUtils import pdbUtils

## CLEAN CODE
from typing import Optional, Dict, List
from UtilitiesCloset.drCustomClasses import FilePath, DirectoryPath
######################################################################################
def make_per_protein_config(
    pdbFile: FilePath,
    batchConfig: dict,
) -> Optional[FilePath]:
    """
    This function writes a config.yaml file for each MD simulation

    Args:
        pdbFile (FilePath): Path to the input PDB file; its basename sets the protein name
        batchConfig (dict): Batch configuration dictionary

    Returns:
        FilePath: Path to the written per-protein config YAML (None if pdbFile is not a .pdb file)
    """    

    # Skip if not a PDB file
    fileData: List[str] = p.splitext(pdbFile)
    if fileData[1] != ".pdb":
        return None
    
    ## read info from batchConfig
    outDir: DirectoryPath = batchConfig["pathInfo"]["outputDir"]
    yamlDir: DirectoryPath = p.join(outDir, "00_configs")


    # Get filename of pdb file and use that to make a run directory
    protName: str = p.splitext(p.basename(pdbFile))[0]
    runDir: DirectoryPath = p.join(outDir, protName)
    os.makedirs(runDir, exist_ok=True)

    ## if config file has already been made, back it up, then make a new one
    configYaml: FilePath = p.join(yamlDir, f"{protName}_config.yaml")
    if p.exists(configYaml):
        drLogger.log_info("WARNING: config file already exists, backing up existing config file", True)
        backupConfig: FilePath = p.join(yamlDir, f"{protName}_config.yaml.bak")
        os.rename(configYaml, backupConfig)


    ## repair malformed fixed-width lines before pandas parses the PDB
    drFixer.repair_pdb_file(pdbFile)
    pdbDf: pd.DataFrame = pdbUtils.pdb2df(pdbFile)
    ## generate information on the protein portion of the pdb file
    proteinInfo: dict = make_protein_info(pdbDf, protName)
    ## generate information on the ligand in the pdb file
    inputDir: DirectoryPath = p.dirname(pdbFile)

    ligandInfo: dict = make_ligand_info(pdbDf, inputDir, yamlDir, batchConfig)
    # construct pathInfo
    pathInfo: dict = {
        "inputDir": inputDir,
        "inputPdb": pdbFile,
        "outputDir": runDir,
        "outputName": protName
    }

    runConfig: Dict[Dict] = {
        "pathInfo": pathInfo,
        "hardwareInfo": batchConfig["hardwareInfo"],
        "proteinInfo": proteinInfo,
        "simulationInfo": batchConfig["simulationInfo"],
        "miscInfo": batchConfig["miscInfo"],
        "aftercareInfo": batchConfig.get("aftercareInfo", {}),

    }

    if bool(ligandInfo):
        runConfig["ligandInfo"] = ligandInfo
    # Write config to YAML
    configYaml: FilePath = p.join(yamlDir, f"{protName}_config.yaml")
    with open(configYaml, "w") as f:
        yaml.dump(runConfig, f, default_flow_style=False)

    return configYaml
######################################################################################
def detect_protons(pdbDf: pd.DataFrame) -> bool:

    def ele_from_atom_name(atomName: str) -> str:
        if any(letter.islower() for letter in atomName):
            return atomName[:2]
        else:
            return atomName[0]

    eleCounts: pd.Series = pdbDf["ATOM_NAME"].apply(ele_from_atom_name).value_counts()
    if "H" in eleCounts:
        return True
    else:
        return False


######################################################################################
def make_protein_info(
    pdbDf: pd.DataFrame,
    protName: str,
) -> Dict:
    """
    Writes the proteinInfo section of the config dict
    looks to see if the protein has hydrogens
    Args:
        pdbDf (pd.DataFrame): DataFrame containing PDB information
        protName (str): Name of the protein

    Returns:
        Dict: The proteinInfo dictionary (proteinName and protons)
    """
    
    ## GET PROTEIN AND ION ATOMS IN INPUT GEOMETRY
    aminoAcidNames: set = drListInitiator.get_amino_acid_residue_names()
    ionNames: set = drListInitiator.get_ion_residue_names()

    protDf: pd.DataFrame = pdbDf[pdbDf["RES_NAME"].isin(aminoAcidNames) |
                   pdbDf["ATOM_NAME"].str.upper().isin(ionNames)]
    
    ## CHECK TO SEE IF PROTEIN HAS HYDROGENS
    isProteinProtonated: bool = detect_protons(protDf)
    ## CREATE proteinInfo
    proteinInfo: dict = {"proteinName":  protName,
                    "protons": isProteinProtonated}   
    
    
    return proteinInfo

def extract_charge_from_mol2(mol2File: FilePath) -> int:
    partialCharges = []
    readingAtoms = False
    with open(mol2File, "r") as f:
        for line in f:
            if line.startswith("@<TRIPOS>ATOM"):
                readingAtoms = True
            if readingAtoms and line.startswith("@<TRIPOS>BOND"):
                break
            if readingAtoms:
                data = line.split()
                if len(data) >= 9:
                    partialCharge = float(data[8])
                    partialCharges.append(partialCharge)
    netCharge = int(round(sum(partialCharges),0))
    return netCharge
######################################################################################
def make_ligand_info(
    pdbDf: pd.DataFrame,
    pdbDir: str,
    yamlDir: str,
    batchConfig: dict,
    ) -> Optional[Dict]:
    """
    Writes the ligandInfo section of the config dict
    Args:
        pdbDf (pd.DataFrame): DataFrame containing PDB information
        pdbDir (str): Path to the directory containing PDB files
        yamlDir (str): Config directory, used as the working directory for propka ligand charge prediction when no mol2 is supplied
        batchConfig (dict): Batch configuration dictionary

    Returns:
        Optional[List[dict]]: A list of ligandInfo dicts (ligandName, protons, mol2, frcmod, charge), or None if there are no ligands
    """
    

    ## 
    ## to allow for multiple ligand to be specified in the config,
    ## but not all of them to appear in the PDB  we hash this bit out! 

    # if "ligandInfo" in batchConfig:    
    #     ligandInfo = batchConfig["ligandInfo"]
    #     return ligandInfo
    ## GET LIGAND ATOMS IN INPUT GEOMETRY 
    ## GET PROTEIN AND ION ATOMS IN INPUT GEOMETRY
    aminoAcidNames: set = drListInitiator.get_amino_acid_residue_names()
    ionNames: set = drListInitiator.get_ion_residue_names()
    ## GET NAMES OF NON-CANONICAL RESIDUES (or empty if not supplied)
    ncaaNames: list = batchConfig["miscInfo"].get("nonCanonicalResidueNames", [])
    waterNames: list = drListInitiator.get_solvent_residue_names()

    ligandDf: pd.DataFrame = pdbDf[~pdbDf["RES_NAME"].isin(aminoAcidNames) &
                                    ~pdbDf["RES_NAME"].isin(ionNames) &
                                    ~pdbDf["RES_NAME"].isin(ncaaNames)&
                                    ~pdbDf["RES_NAME"].isin(waterNames)
                                    ]

    ## GET NAMES OF LIGANDS
    ligNames: list = ligandDf["RES_NAME"].unique().tolist()

    ## SKIP IF NOT LIGAND
    if len(ligNames) == 0:
        return None

    ## CREATE ligandInfo AUTOMATICALLY (WORKS FOR SIMPLE LIGANDS)
    else:
        ligandInfo: list = []
        for ligName in ligNames:
            thisLigandDf: pd.DataFrame = ligandDf[ligandDf["RES_NAME"] == ligName]
            # detect protons in ligand
            isLigandProtonated: bool = False
            isLigandProtonated = detect_protons(thisLigandDf)
            # check for mol2 file in input pdb directory
            ligMol2: FilePath = p.join(pdbDir, f"{ligName}.mol2")
            isLigandMol2: bool = False
            if p.isfile(ligMol2):
                isLigandMol2 = True
            # check for frcmod file in input pdb directory
            ligFrcmod: FilePath = p.join(pdbDir, f"{ligName}.frcmod")
            isLigandFrcmod: bool = False
            if p.isfile(ligFrcmod):
                isLigandFrcmod = True  
            # deal with charge
            if isLigandMol2:
                charge: int = extract_charge_from_mol2(ligMol2)

            else:
                charge: int = drPrep.find_ligand_charge(thisLigandDf, ligName, yamlDir, pH=7.4)
            # write to temporary dict, then to ligandInfo for config
            tmpDict: dict = {"ligandName": ligName,
                       "protons": isLigandProtonated,
                       "mol2": isLigandMol2,
                       "frcmod": isLigandFrcmod,
                       "charge": charge}
            ligandInfo.append(tmpDict)

        return ligandInfo
    
######################################################################################

