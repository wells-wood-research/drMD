## BASIC PYTHON LIBRARIES
import os
from os import path as p
import pandas as pd
from collections import Counter

## drMD LIBRARIES
from ExaminationRoom import drLogger
from UtilitiesCloset import drSplash, drListInitiator, drFixer
from pdbUtils import pdbUtils

## residue names of the free ions of an ESI droplet (the ions drMD adds), ignored by the triage checks
DROPLET_ION_RES_NAMES = {"NA", "NA+", "CL", "CL-", "K", "K+"}

## PDB // DATAFRAME UTILS

##  CLEAN CODE
from typing import List, Set
from UtilitiesCloset.drCustomClasses import FilePath, DirectoryPath

"""
        PDB FILES MUST OBEY THE FOLLOWING RULES

## NO MISSING ATOMS

1. Protein chains must be unbroken
2. Amino-acid residues must have all their required atoms

## NO DUPLICATE ATOMS
3. No residues can have duplicate atoms (i.e. same ATOM_NAME field)

## OBEY RULES REGARDING CHAIN IDENTIFIERS
4. All atoms must have CHAIN_ID field
5. Each protein chain must have a unique CHAIN_ID
6. Each ligand chain must have a unique CHAIN_ID

## BE COMPATIBLE WITH AMBER PARAMETERS
7. No organometallic ligands (antechamber and tleap don't like them)
8. No non-canonical amino acids (working on this now!)
9. Ions must use the correct ATOM_NAME and RES_NAME field to be compatible with AMBER  

"""


#################################################################################################
def pdb_triage(pdbDir: DirectoryPath, config: dict) -> None:
    """
    This function iterates through all PDB files in a directory, checks for common problems,
    and logging.infos the results to the terminal.

    Args:
        pdbDir (DirectoryPath): The directory containing the PDB files.
        config (dict): The config dictionary; pathInfo outputDir sets where the triage log is written.

    Returns:
        None
    """
    ## set up logging paths
    outDir: DirectoryPath = config["pathInfo"]["outputDir"]
    logDir: DirectoryPath = p.join(outDir, "00_drMD_logs")
    os.makedirs(logDir, exist_ok=True)
    pdbTriageLog: FilePath = p.join(logDir, "01_pdbTriage.log")
    ## set up logging
    drLogger.setup_logging(pdbTriageLog)


    ## get list of pdb files
    pdbNames = [p.splitext(file)[0] for file in os.listdir(pdbDir) if file.endswith(".pdb")]
    inputPdbs = [p.join(pdbDir, file) for file in os.listdir(pdbDir) if file.endswith(".pdb")]
    for inputPdb in inputPdbs:
        drFixer.renumber_pdb_atom_serials(inputPdb)
    ## convert to dataframes of the solute only: an ESI input may be a droplet from an earlier cycle,
    ## and its water and free ions are not what the checks are about (and would make them very slow)
    pdbDfs = [remove_droplet_solvent(pdbUtils.pdb2df(pdbFile)) for pdbFile in inputPdbs]

    pdbDisorders = {}
    ## check for pdb files with problems
    pdbDisorders["01_broken_protein_chains"] = check_for_broken_chains(pdbDfs, pdbNames)
    pdbDisorders["02_residues_missing_atoms"] = check_for_missing_sidechains(pdbDfs, pdbNames)
    pdbDisorders["03_residues_with_duplicate_atoms"] = check_for_duplicate_atoms(pdbDfs, pdbNames)
    pdbDisorders["04_atoms_with_no_chain_id"] = check_for_missing_chain_ids(pdbDfs, pdbNames)
    pdbDisorders["05_protein_chains_unique_chain_ids"] = check_for_termini_in_chain_middles(pdbDfs, pdbNames)
    pdbDisorders["06_ligands_and_protein_sharing_chain_ids"] = check_for_shared_chains(pdbDfs, pdbNames)
    pdbDisorders["07_organometallic_ligands"] = check_for_organometallic_ligand(pdbDfs, pdbNames)
    pdbDisorders["08_non-canonical_amino_acids"] = check_for_non_canonical_amino_acids(pdbDfs, pdbNames, pdbDir)
    pdbDisorders["09_ions_with_incorrect_names"] = check_for_ions_with_incorrect_names(pdbDfs, pdbNames)

    if any([len(problemPdbs) > 0 for problemPdbs in pdbDisorders.values()]):
        drSplash.print_pdb_error(pdbDisorders)


    ## deactivate logging
    drLogger.close_logging()
#################################################################################################
def remove_droplet_solvent(pdbDf: pd.DataFrame) -> pd.DataFrame:
    """
    Removes the water and the free ions (Na+, Cl-, K+) of an ESI droplet from a pdb dataframe,
    leaving the protein, its ligands and any other ions for the triage checks.

    Args:
        pdbDf (pd.DataFrame): The pdb dataframe of an input PDB file.

    Returns:
        soluteDf (pd.DataFrame): The dataframe without droplet water and free ions.
    """
    resNames = pdbDf["RES_NAME"].astype(str).str.strip().str.upper()
    waterResNames = {resName.upper() for resName in drListInitiator.get_solvent_residue_names()}
    isSolvent = resNames.isin(waterResNames) | resNames.isin(DROPLET_ION_RES_NAMES)
    return pdbDf[~isSolvent].reset_index(drop=True)
#################################################################################################
def check_for_ions_with_incorrect_names(pdbDfs: List[pd.DataFrame], pdbNames: List[str]) -> List[str]:
    ionResidueNames = drListInitiator.get_ion_residue_names()
    problemPdbs = []
    for pdbDf, pdbName in zip(pdbDfs, pdbNames):
        for chainId, chainDf in pdbDf.groupby("CHAIN_ID"):
            for resId, resDf in chainDf.groupby("RES_ID"):
                ## skip non-ion residues
                if not len(resDf) == 1:
                    continue
                resName = resDf["RES_NAME"].values[0]
                if not resName in ionResidueNames:
                    problemPdbs.append(pdbName)
                    break
                break
    return list(dict.fromkeys(problemPdbs))
#################################################################################################
def  check_for_missing_chain_ids(pdbDfs: List[pd.DataFrame], pdbNames: List[str]) -> List[str]:
    problemPdbs = []
    for pdbDf, pdbName in zip(pdbDfs, pdbNames):
        chainIds = pdbDf['CHAIN_ID'].to_list()
        if "" in chainIds:
            problemPdbs.append(pdbName)
        elif None in chainIds:
            problemPdbs.append(pdbName)

    return list(dict.fromkeys(problemPdbs))


#################################################################################################
def check_for_shared_chains(pdbDfs: List[pd.DataFrame], pdbNames: List[str]) -> List[str]:
    """
    Check to see if ligand and proteins are in the same chain

    Args:   
        pdbDfs (List[pd.DataFrame]): The pdb dataframes, one per input PDB file.
        pdbNames (List[str]): The names of the PDB files, in the same order as pdbDfs.

    Returns:
        problemPdbs (List[str]): The names of PDB files where ligand and protein residues share a chain
    """
    aminoAcidResNames = drListInitiator.get_amino_acid_residue_names()
    problemPdbs = []
    for pdbDf, pdbName in zip(pdbDfs, pdbNames):
        for chainId, chainDf in pdbDf.groupby("CHAIN_ID"):
            chainProteinResidues = chainDf[chainDf["RES_NAME"].isin(aminoAcidResNames)].RES_ID.tolist()
            chainLigandResidues = chainDf[~chainDf["RES_NAME"].isin(aminoAcidResNames)].RES_ID.tolist()
            if len(chainProteinResidues) > 0 and len(chainLigandResidues) > 0:
                problemPdbs.append(pdbName)
   
    return list(dict.fromkeys(problemPdbs))


#################################################################################################
def check_for_organometallic_ligand(pdbDfs: List[pd.DataFrame], pdbNames: List[str]) -> List[str]:
    """
    Check for organometallic ligand in a pdb dataframe.

    Args:
        pdbDfs (List[pd.DataFrame]): The pdb dataframes, one per input PDB file.
        pdbNames (List[str]): The names of the PDB files, in the same order as pdbDfs.

    Returns:
        List[str]: The names of PDB files containing a ligand with non-organic elements.
    """
    # Initialize lists
    aminoAcidResNames = drListInitiator.get_amino_acid_residue_names()
    waterResNames = drListInitiator.get_solvent_residue_names()
    organicElements = {"C", "N", "H", "O", "S", "P", "F", "CL",
                        "BR", "I", "SE", "B", "SI"}

    # Dictionary to store residue IDs and number of non-organic atoms
    problemPdbs = []
    for pdbDf, pdbName in zip(pdbDfs, pdbNames):
        # Loop through chains and residues in the pdb dataframe
        for chainId, chainDf in pdbDf.groupby("CHAIN_ID"):
            for resId, resDf in chainDf.groupby("RES_ID"):
                ## skip single-atom ions
                if len(resDf) == 1:
                    continue


                # Skip if amino acid residue
                resName: str = resDf["RES_NAME"].iloc[0]
                if resName in aminoAcidResNames:
                    continue
                elif resName in waterResNames:
                    continue
                try: 
                    resElements: Set[str] = set(resDf["ELEMENT"])
                except:
                    continue

                # If there are non-organic atoms, add the residue ID and atom count to the dictionary
                inorganicElements = [ele for ele in resElements if ele.upper() not in organicElements]
                
                if len(inorganicElements) > 0:
                    problemPdbs.append(pdbName)

    return list(dict.fromkeys(problemPdbs))


#################################################################################################
def check_for_non_canonical_amino_acids(pdbDfs: List[pd.DataFrame], pdbNames: List[str], inputDir: DirectoryPath) -> List[str]:
    """
    Check for non-canonical amino acids in the pdb dataframe.

    Args:
        pdbDfs (List[pd.DataFrame]): The pdb dataframes, one per input PDB file.
        pdbNames (List[str]): The names of the PDB files, in the same order as pdbDfs.
        inputDir (DirectoryPath): The directory path where the frcmod and mol2 files are located.

    Returns:
        List[str]: The names of PDB files containing non-canonical amino acids without parameter files.
    """
    # Initialize lists
    aminoAcidResNames = drListInitiator.get_amino_acid_residue_names()
    waterResNames= drListInitiator.get_solvent_residue_names()
    backboneAtoms: set  = {"N", "CA", "C", "O"}
    problemPdbs: List = []
    # Dictionary to store residue IDs and messages
    for pdbDf, pdbName in zip(pdbDfs, pdbNames):
        # Loop through chains and residues in the pdb dataframe
        for chainId, chainDf in pdbDf.groupby("CHAIN_ID"):
            for resId, resDf in chainDf.groupby("RES_ID"):
                resName: str = resDf["RES_NAME"].iloc[0]
                # Skip if canonical amino acid residue, water,
                if resName in aminoAcidResNames or resName in waterResNames:
                    continue
                # Skip residues with no backbone residues (i.e. ligand)
                if  not  backboneAtoms.issubset(resDf["ATOM_NAME"].unique()):
                    continue
                if look_for_ncaa_params(resName, inputDir):
                    continue
                problemPdbs.append(pdbName)

    # Return boolean indicating if non-canonical amino acids were found and the dictionary
    return list(dict.fromkeys(problemPdbs))

#################################################################################################
def look_for_ncaa_params(resName, inputDir):
    """
    Looks for AMBER parameters for a non-canonical amino acid [MOL2, FRCMOD, LIB]

    Args:
        resName (str): Residue name
        inputDir (DirectoryPath): Path to the input directory

    Returns:
        bool: True if parameters are found
    
    """
    frcmod = p.join(inputDir, f"{resName}.frcmod")
    mol2 = p.join(inputDir, f"{resName}.mol2")
    lib = p.join(inputDir, f"{resName}.lib")
    return p.exists(frcmod) and p.exists(mol2) and p.exists(lib)
#################################################################################################
def check_for_missing_sidechains(pdbDfs: List[pd.DataFrame], pdbNames: List[str]) -> List[str]:
    """
    Checks if a pdb dataframe contains missing sidechains.
    
    Args:
        pdbDfs (List[pd.DataFrame]): The pdb dataframes, one per input PDB file.
        pdbNames (List[str]): The names of the PDB files, in the same order as pdbDfs.
        
    Returns:
        List[str]: The names of PDB files containing residues with missing sidechain atoms.
    """
    ## initialise a set of backbone atom names and terminal oxygen name
    backboneAtoms: set = {"N", "C", "O", "CA", "OXT"}
    ## get amino acid names and dictionary containing heavy atom counts for each residue
    aminoAcidResNames = drListInitiator.get_amino_acid_residue_names()
    heavySideChainAtomCounts = drListInitiator.get_residue_heavy_atom_counts()

    problemPdbs: List = []
    for pdbDf, pdbName in zip(pdbDfs, pdbNames):
        ## get only the protein part of the pdb dataframe
        protDf = pdbDf[pdbDf["RES_NAME"].isin(aminoAcidResNames)]
        ## initialise an empty dict to store missing sidechains
        ## loop through chains and residues
        for chainId, chainDf in protDf.groupby("CHAIN_ID"):
            for resId, resDf in chainDf.groupby("RES_ID"):
                ## get residue name of this residue
                resName: str = resDf["RES_NAME"].iloc[0]
                correctHeavyAtomCount = heavySideChainAtomCounts.get(resName, None)
                if correctHeavyAtomCount is None:
                    continue
                ## get atom names of this residue
                resAtomNames: List[str] = resDf["ATOM_NAME"].tolist()
                ## exclude hydrogen atoms
                heavyAtomNames: List[str] = [atom for atom in resAtomNames if not atom.startswith("H")]
                ## exclude backbone atoms (capping groups have no backbone, so their counts cover all heavy atoms)
                if resName in {"ACE", "NME", "NHE"}:
                    sideChainAtoms: List[str] = list(set(heavyAtomNames))
                else:
                    sideChainAtoms: List[str] = list(set([atom for atom in heavyAtomNames if atom not in backboneAtoms ]))
                ## check if number of heavy sidechain atoms matches expected value
                if  len(sideChainAtoms) != correctHeavyAtomCount:
                    problemPdbs.append(pdbName)
    return list(dict.fromkeys(problemPdbs))


#################################################################################################
def check_for_broken_chains(pdbDfs: List[pd.DataFrame], pdbNames: List[str]) -> List[str]:
    """
    Check for broken chains in the protein dataframe.
    
    Args:
        pdbDfs (List[pd.DataFrame]): The pdb dataframes, one per input PDB file.
        pdbNames (List[str]): The names of the PDB files, in the same order as pdbDfs.

    Returns:
        List[str]: The names of PDB files containing protein chains with non-consecutive residue numbering.
    """
    aminoAcidResNames = drListInitiator.get_amino_acid_residue_names()
    problemPdbs: List = []
    for pdbDf, pdbName in zip(pdbDfs, pdbNames):
        # Filter only the protein part of the dataframe
        protDf: pd.DataFrame = pdbDf[pdbDf["RES_NAME"].isin(aminoAcidResNames)]
        ## loop through chains
        for chainId, chainDf in protDf.groupby("CHAIN_ID"):
            ## get residue IDs
            resIds = chainDf["RES_ID"].unique().tolist()
            # Look for non-consecutive residue numbering
            isConsecutive, nonConsecutiveResidues = are_consecutive(resIds)
            ## update dict if needed
            if not isConsecutive:
                problemPdbs.append(pdbName)
    return list(dict.fromkeys(problemPdbs))
#################################################################################################
def check_for_termini_in_chain_middles(pdbDfs: List[pd.DataFrame], pdbNames: List[str]) -> List[str]:
    aminoAcidResNames = drListInitiator.get_amino_acid_residue_names()
    problemPdbs: List = []
    for pdbDf, pdbName in zip(pdbDfs, pdbNames):
        # Filter only the protein part of the dataframe
        protDf: pd.DataFrame = pdbDf[pdbDf["RES_NAME"].isin(aminoAcidResNames)]
        ## loop through chains
        for chainId, chainDf in protDf.groupby("CHAIN_ID"):
        # Look for termini in the middle of chains
            lastResIdInChain = chainDf["RES_ID"].to_list()[-1]
            residuesWithTerminalOxygenDf = chainDf[chainDf["ATOM_NAME"] == "OXT"]
            middleWithTerminalOxygenDf = residuesWithTerminalOxygenDf[residuesWithTerminalOxygenDf["RES_ID"] != lastResIdInChain]
            if len(middleWithTerminalOxygenDf) > 0:
                problemPdbs.append(pdbName)

    return list(dict.fromkeys(problemPdbs))
#################################################################################################

def are_consecutive(intList: List[int]) -> bool:
    """
    Check if the numbers in the input list are consecutive.
    
    Args:
        intList (List[int]): List of integers to check for consecutiveness.
    
    Returns:
        Tuple[bool, Optional[List[str]]: A tuple containing a boolean indicating if the numbers are consecutive,
        and a list of non-consecutive number pairs.
    """
    if not intList:
        return False  # An empty list is not considered to have consecutive numbers
    
    sortedList: List[int] = sorted(intList)
    nonConsecutives: List = []
    for i in range(len(sortedList) - 1):
        if sortedList[i + 1] - sortedList[i] != 1:
            nonConsecutives.append(f"{sortedList[i]} and {sortedList[i + 1]}")
            return False, nonConsecutives
    
    return True, None
#################################################################################################
def check_for_duplicate_atoms(pdbDfs: List[pd.DataFrame], pdbNames: List[str]) ->List[str]:
    """
    Checks for multiple conformers in a pdb dataframe.

    Args:
        pdbDfs (List[pd.DataFrame]): The pdb dataframes, one per input PDB file.
        pdbNames (List[str]): The names of the PDB files, in the same order as pdbDfs.

    Returns:
        List[str]: The names of PDB files containing amino acid residues with duplicated atom names.
    """
    # Initialize lists
    aminoAcidResNames = drListInitiator.get_amino_acid_residue_names()
    
    problemPdbs: List = []
    for pdbDf, pdbName in zip(pdbDfs, pdbNames):
        # Loop through chains and residues in the pdb dataframe
        for chainId, chainDf in pdbDf.groupby("CHAIN_ID"):
            for resId, resDf in chainDf.groupby("RES_ID"):
                # Get residue name of this residue
                resName: str = resDf["RES_NAME"].tolist()[0]
                
                # Skip if amino acid residue
                if not resName in aminoAcidResNames:
                    continue
                
                # Get atom names of this residue
                resAtomNames: list = resDf["ATOM_NAME"].tolist()
                
                # Count the number of occurrences of each atom name
                counter: Counter = Counter(resAtomNames)
                
                # Find duplicated atoms
                duplicatedAtoms: List[str] = [atomName for atomName in resAtomNames if counter[atomName] > 1]
                
                # If there are duplicated atoms, add the residue ID and duplicated atoms to the dictionary
                if len(duplicatedAtoms) > 0:
                    problemPdbs.append(pdbName)
    return list(dict.fromkeys(problemPdbs))

#################################################################################

#################################################################################

