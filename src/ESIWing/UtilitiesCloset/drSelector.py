## BASIC PYTHON LIBRARIES
import pandas as pd
from typing import List
import numpy as np

## drMD LIBRARIES
from UtilitiesCloset import drListInitiator

## PDB // DATAFRAME UTILS
from pdbUtils import pdbUtils

##  CLEAN CODE
from typing import Dict
from UtilitiesCloset.drCustomClasses import FilePath

#######################################################################
def get_atom_indexes(selection: Dict, pdbFile: FilePath) -> List[int]:
    """
    This function takes a selection dictionary and a PDB file as input,
    and returns a list of atom indexes that correspond to the selection.

    Args:
        selection (Dict): A dictionary containing the selection type and input.
        pdbFile (FilePath): The path to the PDB file.

    Returns:
        atomIndexes (List[int]): A list of atom indexes that correspond to the selection.
    """
    # Read PDB file into a DataFrame
    pdbDf: pd.DataFrame = pdbUtils.pdb2df(pdbFile)

    # Initialize lists of amino acid residue names, backbone atom names,
    # solvent residue names, and ion residue names
    aminoAcidResNames = drListInitiator.get_amino_acid_residue_names()
    backboneAtomNames = drListInitiator.get_backbone_atom_names()
    solventResNames = drListInitiator.get_solvent_residue_names()
    ionResidueNames = drListInitiator.get_ion_residue_names()

    # Initialize list of atom indexes
    atomIndexes: List[int] = []
    # Check selection type and find required atom indexes
    if selection["keyword"] == "all":
        # Find indexes for all atoms
        atomIndexes = pdbDf.index.tolist()
    elif selection["keyword"] == "backbone":
        # Find indexes for all backbone atoms
        backboneDf: pd.DataFrame = pdbDf[pdbDf["ATOM_NAME"].isin(backboneAtomNames) &
                                          pdbDf["RES_NAME"].isin(aminoAcidResNames)]
        atomIndexes: List[int] = backboneDf.index.tolist()
    elif selection["keyword"] == "protein":
        # Find indexes for all protein atoms
        proteinDf: pd.DataFrame = pdbDf[pdbDf["RES_NAME"].isin(aminoAcidResNames)]
        atomIndexes: List[int] = proteinDf.index.tolist()
    elif selection["keyword"] == "water":
        # Find indexes for water molecules
        waterDf: pd.DataFrame = pdbDf[pdbDf["RES_NAME"].isin(solventResNames)]
        atomIndexes: List[int] = waterDf.index.tolist()
    elif selection["keyword"] == "ions":
        # Find indexes for ions
        ionDf: pd.DataFrame = pdbDf[pdbDf["RES_NAME"].isin(ionResidueNames) &
                                    ~pdbDf["RES_NAME"].isin(aminoAcidResNames)]

        atomIndexes: List[int] = ionDf.index.tolist()
    elif selection["keyword"] == "ligand":
        # Find indexes for all ligand / organics / oddball molecules
        ligandDf: pd.DataFrame = pdbDf[~pdbDf["RES_NAME"].isin(aminoAcidResNames) &
                                        ~pdbDf["RES_NAME"].isin(solventResNames) & 
                                        ~pdbDf["RES_NAME"].isin(ionResidueNames)]
        atomIndexes: List[int] =  ligandDf.index.tolist()
    elif selection["keyword"] == "custom":
        # Find indexes for whole residue selections
        customSelections: List[Dict] = selection["customSelection"]
        ## check for "all" selections in selectionSytax
        for selection in customSelections:
            ## init empty list to store conditions
            selectionConditions: list  = []
            ## for each selection key...
            for selctionKey in ["CHAIN_ID", "RES_NAME", "RES_ID", "ATOM_NAME"]:
                ## wildcard inputs ("_" or "all") create no condition
                if is_wildcard(selection[selctionKey]):
                    continue
                ## use list inputs to create a .isin() condition
                if isinstance(selection[selctionKey], list):
                    selectionConditions.append(pdbDf[selctionKey].isin(selection[selctionKey]))
                ## use single input to create a == condition
                elif isinstance(selection[selctionKey], (str,int)):
                    selectionConditions.append(pdbDf[selctionKey] == selection[selctionKey])
                    
            ## no conditions (every field is a wildcard) means select all atoms
            if len(selectionConditions) == 0:
                selectionDf = pdbDf
            else:
                selectionConditionsCombined = np.logical_and.reduce(selectionConditions)
                selectionDf = pdbDf[selectionConditionsCombined]
            ## add to atomIndexes list
            atomIndexes += selectionDf.index.tolist()
    return atomIndexes

#######################################################################
def is_wildcard(value) -> bool:
    """
    Returns True if a custom selection field is a wildcard ("_" or, for backwards compatibility, "all")
    """
    return isinstance(value, str) and value in ("_", "all")

#######################################################################
def slice_pdb_file(trajectorySelection: Dict, inputPdb: FilePath, outputPdb: FilePath) -> FilePath:
    """
    This function takes a selection dictionary and a PDB file as input,
    And returns a sliced PDB file based on the selection
    """
    atomIndexes: list = []
    for selection in trajectorySelection:
        atomIndexes.extend(get_atom_indexes(selection["selection"], inputPdb))
    inputDf: pd.DataFrame = pdbUtils.pdb2df(inputPdb)

    outputDf: pd.DataFrame = inputDf.iloc[atomIndexes]

    write_pdb_df(outputDf, outputPdb)

    return outputPdb


#######################################################################
#######################################################################
def format_pdb_coord(value: float, width: int = 8) -> str:
    """
    Formats a coordinate to fit the 8-character PDB column,
    dropping decimal places if needed (e.g. -1023.423 -> -1023.42)
    """
    for decimals in (3, 2, 1, 0):
        text = f"{value:>{width}.{decimals}f}"
        if len(text) <= width:
            return text
    raise ValueError(f"Coordinate {value} is too large to write in PDB format")

#######################################################################
def write_pdb_df(pdbDf: pd.DataFrame, outputPdb: FilePath) -> FilePath:
    """
    Wrapper for pdbUtils.df2pdb that handles large coordinates
    pdbUtils.df2pdb garbles coordinates that don't fit in 8 characters
    (e.g. a ligand that has drifted far away in vacuum) - these columns are rewritten here
    """
    pdbUtils.df2pdb(pdbDf, outputPdb)

    coords: np.ndarray = pdbDf[["X", "Y", "Z"]].to_numpy(dtype=float)
    overflowRows: np.ndarray = np.any((coords <= -999.9995) | (coords >= 9999.9995), axis=1)
    if not overflowRows.any():
        return outputPdb

    with open(outputPdb, "r") as f:
        lines: List[str] = f.read().splitlines(keepends=True)
    ## df2pdb writes one line per row, plus TER lines between chains
    atomLineIndexes: List[int] = [i for i, line in enumerate(lines) if not line.startswith("TER")]
    for rowIndex in np.flatnonzero(overflowRows):
        lineIndex: int = atomLineIndexes[rowIndex]
        line: str = lines[lineIndex]
        x, y, z = coords[rowIndex]
        lines[lineIndex] = line[:30] + format_pdb_coord(x) + format_pdb_coord(y) + format_pdb_coord(z) + line[54:]
    with open(outputPdb, "w") as f:
        f.writelines(lines)
    return outputPdb
