## BASIC PYTHON LIBRARIES
import os
from os import path as p
import pandas as pd

## drMD LIBRARIES
from UtilitiesCloset import drListInitiator

## PDB // DATAFRAME UTILS
from pdbUtils import pdbUtils

##  CLEAN CODE
from typing import Dict, Callable, List
from UtilitiesCloset.drCustomClasses import FilePath, DirectoryPath

##################################################################################################
def reset_atom_numbers(pdbFile: str) -> str:
    """
    Resets the atom numbers in a PDB file.

    Parameters:
        pdbFile (str): Path to the PDB file.

    Returns:
        str: Path to the modified PDB file.
    """

    pdbDf = pdbUtils.pdb2df(pdbFile)
    pdbDf["ATOM_ID"] = range(1, len(pdbDf) + 1)

    pdbUtils.df2pdb(pdbDf, pdbFile)

    return pdbFile



def reset_chains(refPdb: FilePath, inputPdb: FilePath, ligandNames = []) -> FilePath:

    refDf = pdbUtils.pdb2df(refPdb)
    inputDf = pdbUtils.pdb2df(inputPdb)

    refLigDf = refDf[refDf["RES_NAME"].isin(ligandNames)]

    inputLigDf = inputDf[inputDf["RES_NAME"].isin(ligandNames)]




    ligChainMap: dict = {}
    for chainId, chainDf in refLigDf.groupby("CHAIN_ID"):
        for resId, resDf in chainDf.groupby("RES_ID"):
            ligChainMap[resId] = chainId

    for chainId, chainDf in refLigDf.groupby("CHAIN_ID"):
        for resId, resDf in chainDf.groupby("RES_ID"):
            pass
##################################################################################################


def reset_chains_residues(templatePdb: FilePath, inputPdb: FilePath, config: dict) -> FilePath:
    """
    New implementation of reset_chain_residues function
    resets the chain and resid columns of a PDB file using a template
    Crawls though CA atoms to find the chain and resid for proteins
    Uses "NOT A PROT or COUNTER-ION" logic to fnd ligand chain and resid

    Overwrites inputPdb with fixed residues

    Args:
        templatePdb (FilePath): Path to the template PDB file.
        inputPdb (FilePath): Path to the input PDB file.

    Returns:
        inputPdb (FilePath): Path to the modified PDB file.
    """

    ## unpack config to get ncaa and ligand names (if any)
    ncaaNames = config["miscInfo"].get("nonCanonicalResidueNames", [])
    ligandInfo = config.get("ligandInfo", None)
    if not ligandInfo is None:
        ligandNames = [ligand["ligandName"] for ligand in ligandInfo]
    else:
        ligandNames = []

    ## load pdb files into dataframes
    templateDf: pd.DataFrame = pdbUtils.pdb2df(templatePdb)
    inputDf: pd.DataFrame = pdbUtils.pdb2df(inputPdb)

    ## reset chains and residues for protein residues
    protFixedDf: pd.DataFrame = reset_chain_residues_protein(templateDf, inputDf, ncaaNames)

    # reset chains and residues for non-protein non-counter-ion residues
    ligFixedDf: pd.DataFrame = reset_chain_residues_ligands(templateDf, protFixedDf, ligandNames)

    waterIonsFixedDf: pd.DataFrame = reset_water_ions(ligFixedDf)

    ## overwrite original pdb file with fixed residues and chains
    pdbUtils.df2pdb(waterIonsFixedDf, inputPdb)
    return inputPdb
##################################################################################################
def reset_water_ions(inputDf: pd.DataFrame) -> pd.DataFrame:
    """
    Sets the CHAIN_ID for counter-ions and water to be different to that of the rest of the system
    """
    ## init sets for matching
    counterIons: set = {"Na+", "Cl-", "K+"}
    water: set = {"HOH", "WAT"}
    lipids: set = drListInitiator.get_lipid_residue_names()

    ## create dataframes for water and counter-ions
    nonWaterIonsDf = inputDf[(~inputDf["RES_NAME"].isin(counterIons)) &
                             (~inputDf["RES_NAME"].isin(water)) &
                             (~inputDf["RES_NAME"].isin(lipids))]
    
    maxChain = str(nonWaterIonsDf["CHAIN_ID"].max()).strip()

    if maxChain in ["X", "Y", "Z"] or len(maxChain) != 1:
        ionChain = " "
        waterChain = " "
        lipidChain = " "
    else:
        ionChain = chr(ord(maxChain) + 1)
        waterChain = chr(ord(maxChain) + 2)
        lipidChain = chr(ord(maxChain) + 3)
    ## set CHAIN_ID for counter-ions and water to be different to that of the rest of the system
    outputDf = inputDf.copy()
    outputDf.loc[outputDf["RES_NAME"].isin(counterIons), "CHAIN_ID"] = ionChain
    outputDf.loc[outputDf["RES_NAME"].isin(water), "CHAIN_ID"] = waterChain
    outputDf.loc[outputDf["RES_NAME"].isin(lipids), "CHAIN_ID"] = lipidChain

    return outputDf
##################################################################################################
def reset_chain_residues_ligands(templateDf: pd.DataFrame, inputDf: pd.DataFrame, ligandNames: list) -> pd.DataFrame:
    """
    Finds ligands in both template and input dataframes using "NOT A PROT or COUNTER-ION" logic
    Resets chain and resid columns for ligands

    Args:
        templateDf (pd.DataFrame): Dataframe of template PDB file.
        inputDf (pd.DataFrame): Dataframe of input PDB file.

    Returns:
       inputDf (pd.DataFrame): Updated dataframe with fixed chain and resid
    
    """

    ## create dataframes for ligands
    templateLigandsDf = templateDf[templateDf["RES_NAME"].isin(ligandNames)]
    
    inputLigandsDf = inputDf[inputDf["RES_NAME"].isin(ligandNames)]
    outputDf = inputDf.copy()

    for ligandName in ligandNames:
        inputResidues = inputLigandsDf[inputLigandsDf["RES_NAME"] == ligandName]
        templateResidues = templateLigandsDf[templateLigandsDf["RES_NAME"] == ligandName]

        inputRecords = list(inputResidues[["CHAIN_ID", "RES_ID"]].drop_duplicates().itertuples(index=False, name=None))
        templateRecords = list(templateResidues[["CHAIN_ID", "RES_ID"]].drop_duplicates().itertuples(index=False, name=None))
        if len(inputRecords) != len(templateRecords):
            raise ValueError(
                f"Cannot map ligand {ligandName}: found {len(inputRecords)} input copies "
                f"and {len(templateRecords)} template copies."
            )
        if len(inputRecords) > 1:
            raise ValueError(
                f"Cannot map ligand {ligandName} unambiguously: multiple copies are present."
            )

        for (inputChain, inputRes), (templateChain, templateRes) in zip(inputRecords, templateRecords):
            mask = (
                (outputDf["RES_NAME"] == ligandName)
                & (outputDf["CHAIN_ID"] == inputChain)
                & (outputDf["RES_ID"] == inputRes)
            )
            outputDf.loc[mask, "CHAIN_ID"] = templateChain
            outputDf.loc[mask, "RES_ID"] = templateRes

    return outputDf

def _account_for_no_CA_ncaas(pdbDf: pd.DataFrame, ncaaNames: list[str]) -> pd.DataFrame:

    ncaaRefDfs = []
    ## account for non-canonical amino acids with no CA
    for chainId, chainDf in pdbDf.groupby("CHAIN_ID"):
        for resId, resDf in chainDf.groupby("RES_ID"):
            if resDf["RES_NAME"].iloc[0] in ncaaNames:
                resAtomNames = resDf["ATOM_NAME"].tolist()
                if "CA" not in resAtomNames:
                    referenceAtom = resAtomNames[0]
                    ncaaRefDfs.append(resDf[resDf["ATOM_NAME"] == referenceAtom])
    ## every ncAA present has a CA atom (e.g. AIB): nothing extra to add
    if len(ncaaRefDfs) == 0:
        return pdbDf.iloc[0:0]
    return pd.concat(ncaaRefDfs)
##################################################################################################
def reset_chain_residues_protein(templateDf: pd.DataFrame, inputDf: pd.DataFrame, ncaaNames: list[str]) -> pd.DataFrame:
    """
    Resets chain and resid columns for protein residues

    Args:
        templateDf (pd.DataFrame): Dataframe of template PDB file.
        inputDf (pd.DataFrame): Dataframe of input PDB file.

    Returns:
       inputDf (pd.DataFrame): Updated dataframe with fixed chain and resid
    
    """
    aminoAcids = drListInitiator.get_amino_acid_residue_names()
    ## include non-canonical amino acids
    aminoAcids = list(aminoAcids) + ncaaNames

    ## create dataframes for CA atoms in both template and input dfs
    templateCaDf = templateDf[(templateDf["ATOM_NAME"] == "CA") &
                            (templateDf["RES_NAME"].isin(aminoAcids))]
    inputCaDf = inputDf[(inputDf["ATOM_NAME"] == "CA") &
                        (inputDf["RES_NAME"].isin(aminoAcids))]
    
    if len(ncaaNames) > 0:
        ncaaTemplateRefDf = _account_for_no_CA_ncaas(templateDf, ncaaNames)
        ncaaInputRefDf = _account_for_no_CA_ncaas(inputDf, ncaaNames)
        templateCaDf = pd.concat([templateCaDf, ncaaTemplateRefDf])
        inputCaDf = pd.concat([inputCaDf, ncaaInputRefDf])

    outputDf = inputDf.copy()
    ## loop over CA atoms for both template and input dfs
    for templateCa, inputCa in zip(templateCaDf.iterrows(), inputCaDf.iterrows()):
        ## extract chain and resid for both template and input dfs
        inputResidueId = inputCa[1]["RES_ID"]
        inputChainId = inputCa[1]["CHAIN_ID"]
        inputResidueName = inputCa[1]["RES_NAME"]
        targetResidueId = templateCa[1]["RES_ID"]
        targetChainId = templateCa[1]["CHAIN_ID"]
        ## reset chain and resid in inputDf
        mask = (
            (outputDf["CHAIN_ID"] == inputChainId)
            & (outputDf["RES_ID"] == inputResidueId)
            & (outputDf["RES_NAME"] == inputResidueName)
        )
        outputDf.loc[mask, "CHAIN_ID"] = targetChainId
        outputDf.loc[mask, "RES_ID"] = targetResidueId
    return outputDf

# ##################################################################################################
def fix_atom_names(df): 
    # deal with unwanted apostrophies (prime)
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'].str.replace("'", "")
    # deal with numbers at the beginning of atom names
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'].replace(r'^(\d+)(.+)$', r'\2\1', regex=True)
    # deal with "A" at the start of atom name
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'].apply(lambda x: x.lstrip('A') if x.startswith('A') else x)

    ## ensure unique names
    count_series = df.groupby('ATOM_NAME').cumcount()
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'] + "_" +count_series.astype(str)
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'].str.replace("_0", "")
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'].str.replace("_", "")

    return df 

##################################################################################################

if __name__ == "__main__":
    goodPdb = "/home/esp/scriptDevelopment/drMD/03_test_outputs/A0A0D2XFD3_TPA_1/00_prep/WHOLE/A0A0D2XFD3_TPA_1.pdb"
    badPdb = "/home/esp/scriptDevelopment/drMD/03_test_outputs/A0A0D2XFD3_TPA_1/00_prep/WHOLE/A0A0D2XFD3_TPA_1_solvated.pdb"
    reset_chains_residues(goodPdb, badPdb)
