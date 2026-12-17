## BASIC PYTHON LIBRARIES
from pathlib import Path
import pandas as pd
import re

## drMD LIBRARIES
from UtilitiesCloset import drListInitiator, drSelector

## PDB // DATAFRAME UTILS
from pdbUtils import pdbUtils

##  CLEAN CODE
from UtilitiesCloset.drCustomClasses import FilePath

##################################################################################################


##################################################################################################


##################################################################################################
##################################################################################################

##################################################################################################

# ##################################################################################################

##################################################################################################

##################################################################################################


def _format_pdb_coordinate(value: object) -> str:
    """Format a coordinate so it stays inside the 8-character PDB field."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        number = 0.0

    if number > 999.999 or number < -99.999:
        field = f"{number:8.2f}"
    else:
        field = f"{number:8.3f}"

    if len(field) <= 8:
        return field

    field = f"{number:8.1f}"
    if len(field) <= 8:
        return field

    field = f"{number:8.0f}"
    if len(field) <= 8:
        return field

    return f"{number:8.0f}"


def _decode_pdb_integer(value: object, *, default: int = 1) -> int:
    """Decode a decimal or hybrid-36 PDB integer field."""
    text = str(value).strip()
    if not text:
        return default
    if text.lstrip("+-").isdigit():
        return int(text)

    sign = -1 if text.startswith("-") else 1
    if text[:1] in {"+", "-"}:
        text = text[1:]
    if not text.isalnum():
        return default

    valueBase36 = 0
    for character in text.upper():
        digit = int(character) if character.isdigit() else ord(character) - ord("A") + 10
        valueBase36 = valueBase36 * 36 + digit
    width = len(text)
    return sign * (10 ** width + valueBase36 - 10 * (36 ** (width - 1)))


def _encode_pdb_integer(value: object, width: int) -> str:
    """Encode a PDB integer as decimal or hybrid-36 when decimal overflows."""
    number = int(value)
    decimalLimit = 10 ** width
    if 0 <= number < decimalLimit:
        return f"{number:>{width}d}"
    if number < 0:
        raise ValueError(f"Negative PDB counter is not supported: {number}")

    hybrid = number - decimalLimit + 10 * (36 ** (width - 1))
    digits = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    encoded = ""
    for _ in range(width):
        hybrid, remainder = divmod(hybrid, 36)
        encoded = digits[remainder] + encoded
    if hybrid:
        raise ValueError(f"PDB counter exceeds hybrid-36 capacity: {number}")
    return encoded


def format_pdb_atom_record(
    *,
    record: str,
    atomSerial: int,
    atomName: str,
    resName: str,
    chainId: str,
    resId: int,
    x: float,
    y: float,
    z: float,
    occupancy: float,
    bfactor: float,
    element: str,
) -> str:
    """Write a fixed-width PDB atom line matching the canonical field layout."""
    recordName = str(record).strip().upper()
    if recordName not in {"ATOM", "HETATM"}:
        recordName = "ATOM"

    resId = int(resId) if str(resId).strip() else 1

    line = [" "] * 80

    # 1-6: record type
    line[0:6] = list(f"{recordName:<6}")

    # 7-11: atom serial number
    line[6:11] = list(_encode_pdb_integer(atomSerial, 5))

    # 12: blank
    line[11] = " "

    # 13-16: atom name
    atomNameField = str(atomName).strip()[:4].ljust(4)
    line[12:16] = list(atomNameField)

    # 17: alt loc
    line[16] = " "

    # 18-20: residue name
    resNameField = str(resName).strip()[:3].ljust(3)
    line[17:20] = list(resNameField)

    # 21: blank
    line[20] = " "

    # 22: chain identifier
    line[21] = str(chainId or "A").strip()[:1] or "A"

    # 23-26: residue sequence number
    line[22:26] = list(_encode_pdb_integer(resId, 4))

    # 27: insertion code
    line[26] = " "

    # 28-30: blank
    for idx in range(27, 30):
        line[idx] = " "

    # 31-38: x
    line[30:38] = list(_format_pdb_coordinate(x))

    # 39-46: y
    line[38:46] = list(_format_pdb_coordinate(y))

    # 47-54: z
    line[46:54] = list(_format_pdb_coordinate(z))

    # 55-60: occupancy
    line[54:60] = list(f"{float(occupancy):>6.2f}")

    # 61-66: B-factor
    line[60:66] = list(f"{float(bfactor):>6.2f}")

    # 67-72: blank
    for idx in range(66, 72):
        line[idx] = " "

    # 73-76: segment identifier blank
    for idx in range(72, 76):
        line[idx] = " "

    # 77-78: element
    elementField = str(element).strip()[:2].rjust(2)
    line[76:78] = list(elementField)

    # 79-80: charge
    line[78:80] = list("  ")

    return "".join(line)


def write_pdb_atom(
    *,
    record: str,
    atomSerial: int,
    atomName: str,
    resName: str,
    chain: str,
    resNum: int,
    x: float,
    y: float,
    z: float,
    bfactor: float,
    occupancy: float,
    element: str,
) -> str:
    """Compatibility wrapper so the renumberer writes through the canonical formatter."""
    return format_pdb_atom_record(
        record=record,
        atomSerial=atomSerial,
        atomName=atomName,
        resName=resName,
        chainId=chain,
        resId=resNum,
        x=x,
        y=y,
        z=z,
        occupancy=occupancy,
        bfactor=bfactor,
        element=element,
    )


##################################################################################################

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

    drSelector.write_pdb_df(pdbDf, pdbFile)

    return pdbFile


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
        config (dict): The config dictionary; supplies non-canonical residue names (miscInfo) and ligand names (ligandInfo).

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
    drSelector.write_pdb_df(waterIonsFixedDf, inputPdb)
    return inputPdb
##################################################################################################
def reset_water_ions(inputDf: pd.DataFrame) -> pd.DataFrame:
    """
    Sets the CHAIN_ID for counter-ions and water to be different to that of the rest of the system
    """
    ## init sets for matching
    counterIons: set = {"Na+", "Cl-"}
    water: set = {"HOH", "WAT"}


    ## create dataframes for water and counter-ions
    nonWaterIonsDf = inputDf[(~inputDf["RES_NAME"].isin(counterIons)) &
                             (~inputDf["RES_NAME"].isin(water))]
    
    chainIds = nonWaterIonsDf["CHAIN_ID"].dropna().astype(str).str.strip()
    chainIds = chainIds[chainIds.str.len() == 1]
    maxChain = max(chainIds, default="")

    if maxChain in ["Y", "Z"] or not maxChain:
        ionChain = " "
        waterChain = " "
    else:
        ionChain = chr(ord(maxChain) + 1)
        waterChain = chr(ord(maxChain) + 2)
    ## set CHAIN_ID for counter-ions and water to be different to that of the rest of the system
    outputDf = inputDf.copy()
    outputDf.loc[outputDf["RES_NAME"].isin(counterIons), "CHAIN_ID"] = ionChain
    outputDf.loc[outputDf["RES_NAME"].isin(water), "CHAIN_ID"] = waterChain

    return outputDf
##################################################################################################
def reset_chain_residues_ligands(templateDf: pd.DataFrame, inputDf: pd.DataFrame, ligandNames: list) -> pd.DataFrame:
    """
    Pairs ligand residues in template and input dataframes by their order in the file
    Resets chain and resid columns for ligands

    tleap and OpenMM preserve residue order but not chain IDs,
    so ligands can't be matched by grouping on CHAIN_ID

    Args:
        templateDf (pd.DataFrame): Dataframe of template PDB file.
        inputDf (pd.DataFrame): Dataframe of input PDB file.
        ligandNames (list): Residue names of the ligands to pair between template and input.

    Returns:
       outputDf (pd.DataFrame): Copy of inputDf with fixed chain and resid
    
    """
    ## split ligands into residues in file order
    templateLigandResidues = _ligand_residues_in_order(templateDf, ligandNames)
    inputLigandResidues = _ligand_residues_in_order(inputDf, ligandNames)

    if len(templateLigandResidues) != len(inputLigandResidues):
        raise ValueError(f"Ligand residue count mismatch when resetting chains: "
                         f"template has {len(templateLigandResidues)}, input has {len(inputLigandResidues)}")

    outputDf = inputDf.copy()
    ## pair ligand residues one-to-one and copy chain and resid from template
    for inputResDf, templateResDf in zip(inputLigandResidues, templateLigandResidues):
        inputResName = inputResDf["RES_NAME"].iloc[0]
        templateResName = templateResDf["RES_NAME"].iloc[0]
        if inputResName != templateResName:
            raise ValueError(f"Ligand residue order mismatch when resetting chains: "
                             f"input {inputResName} paired with template {templateResName}")
        outputDf.loc[inputResDf.index, "CHAIN_ID"] = templateResDf["CHAIN_ID"].iloc[0]
        outputDf.loc[inputResDf.index, "RES_ID"] = templateResDf["RES_ID"].iloc[0]

    return outputDf
##################################################################################################
def _ligand_residues_in_order(pdbDf: pd.DataFrame, ligandNames: list) -> list[pd.DataFrame]:
    """
    Returns one dataframe per ligand residue, in the order they appear in the PDB file
    A new residue starts whenever CHAIN_ID, RES_ID or RES_NAME changes between consecutive atoms
    """
    ligandsDf = pdbDf[pdbDf["RES_NAME"].isin(ligandNames)]
    residueKey = (ligandsDf["CHAIN_ID"].astype(str) + ":" +
                  ligandsDf["RES_ID"].astype(str) + ":" +
                  ligandsDf["RES_NAME"].astype(str))
    residueBlock = (residueKey != residueKey.shift()).cumsum()
    return [residueDf for _, residueDf in ligandsDf.groupby(residueBlock, sort=True)]
##################################################################################################
def _account_for_no_ca_ncaas(pdbDf: pd.DataFrame, ncaaNames: list[str]) -> pd.DataFrame:

    ncaaRefDfs = []
    ## account for non-canonical amino acids with no CA
    for chainId, chainDf in pdbDf.groupby("CHAIN_ID"):
        for resId, resDf in chainDf.groupby("RES_ID"):
            if resDf["RES_NAME"].iloc[0] in ncaaNames:
                resAtomNames = resDf["ATOM_NAME"].tolist()
                if "CA" not in resAtomNames:
                    referenceAtom = resAtomNames[0]
                    ncaaRefDfs.append(resDf[resDf["ATOM_NAME"] == referenceAtom])
    ## (no reference atoms are needed if every non-canonical residue has a CA)
    return pd.concat(ncaaRefDfs) if ncaaRefDfs else pdbDf.iloc[0:0]
##################################################################################################
def reset_chain_residues_protein(templateDf: pd.DataFrame, inputDf: pd.DataFrame, ncaaNames: list[str]) -> pd.DataFrame:
    """
    Resets chain and resid columns for protein residues

    Args:
        templateDf (pd.DataFrame): Dataframe of template PDB file.
        inputDf (pd.DataFrame): Dataframe of input PDB file.
        ncaaNames (list[str]): Non-canonical amino acid residue names, treated as protein residues.

    Returns:
       outputDf (pd.DataFrame): Copy of inputDf with fixed chain and resid
    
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
        ncaaTemplateRefDf = _account_for_no_ca_ncaas(templateDf, ncaaNames)
        ncaaInputRefDf = _account_for_no_ca_ncaas(inputDf, ncaaNames)
        templateCaDf = pd.concat([templateCaDf, ncaaTemplateRefDf])
        inputCaDf = pd.concat([inputCaDf, ncaaInputRefDf])

    outputDf = inputDf.copy()
    ## loop over CA atoms for both template and input dfs
    for templateCa, inputCa in zip(templateCaDf.iterrows(), inputCaDf.iterrows()):
        ## extract chain and resid for both template and input dfs
        inputChainId = inputCa[1]["CHAIN_ID"]
        inputResidueId = inputCa[1]["RES_ID"]
        inputResidueName = inputCa[1]["RES_NAME"]
        targetResidueId = templateCa[1]["RES_ID"]
        targetChainId = templateCa[1]["CHAIN_ID"]
        ## reset chain and resid in inputDf
        inputResidueMask = (
            (inputDf["CHAIN_ID"] == inputChainId) &
            (inputDf["RES_ID"] == inputResidueId) &
            (inputDf["RES_NAME"] == inputResidueName)
        )
        outputDf.loc[inputResidueMask, "CHAIN_ID"] = targetChainId
        outputDf.loc[inputResidueMask, "RES_ID"] = targetResidueId
    return outputDf

# ##################################################################################################
def fix_atom_names(df): 
    # deal with unwanted apostrophes (prime)
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'].str.replace("'", "")
    # deal with numbers at the beginning of atom names
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'].replace(r'^(\d+)(.+)$', r'\2\1', regex=True)
    # deal with "A" at the start of atom name
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'].apply(lambda x: x.lstrip('A') if x.startswith('A') else x)

    ## ensure unique names
    countSeries = df.groupby('ATOM_NAME').cumcount()
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'] + "_" +countSeries.astype(str)
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'].str.replace("_0", "")
    df.loc[:,'ATOM_NAME'] = df['ATOM_NAME'].str.replace("_", "")

    return df 

##################################################################################################

##################################################################################################


def _parse_pdb_atom_line(line: str) -> dict | None:
    """Parse an ATOM/HETATM line using fixed-width PDB columns, with token fallback."""
    if not line.startswith(("ATOM", "HETATM")):
        return None

    line = line.rstrip()

    try:
        atomSerial = _decode_pdb_integer(line[6:11], default=1)
        atomName = line[12:16].strip()
        resName = line[17:20].strip()
        chainId = line[21:22].strip() or "A"
        resId = _decode_pdb_integer(line[22:26], default=1)
        x = float(line[30:38].strip())
        y = float(line[38:46].strip())
        z = float(line[46:54].strip())
        occupancy = float(line[54:60].strip()) if line[54:60].strip() else 1.0
        tempFactor = float(line[60:66].strip()) if line[60:66].strip() else 0.0
        element = line[76:78].strip() or atomName[0].upper()

        return {
            "record": line[:6].strip(),
            "atom_serial": atomSerial,
            "atom_name": atomName,
            "res_name": resName,
            "chain_id": chainId,
            "res_id": resId,
            "x": x,
            "y": y,
            "z": z,
            "occupancy": occupancy,
            "temp_factor": tempFactor,
            "element": element,
        }
    except (ValueError, TypeError):
        pass

    tokens = line.split()
    if len(tokens) < 9:
        return None

    try:
        atomSerial = _decode_pdb_integer(tokens[1], default=1)
        atomName = tokens[2]
        resName = tokens[3]

        if len(tokens) >= 10 and tokens[4].isdigit():
            chainId = "A"
            resId = tokens[4]
            x = float(tokens[5])
            y = float(tokens[6])
            z = float(tokens[7])
            occupancy = float(tokens[8]) if len(tokens) > 8 else 1.0
            tempFactor = float(tokens[9]) if len(tokens) > 9 else 0.0
            element = tokens[10] if len(tokens) > 10 else atomName[0].upper()
        else:
            chainId = tokens[4] if len(tokens[4]) == 1 and tokens[4].isalpha() else "A"
            resId = tokens[5] if len(tokens) > 5 else "1"
            x = float(tokens[6])
            y = float(tokens[7])
            z = float(tokens[8])
            occupancy = float(tokens[9]) if len(tokens) > 9 else 1.0
            tempFactor = float(tokens[10]) if len(tokens) > 10 else 0.0
            element = tokens[11] if len(tokens) > 11 else atomName[0].upper()

        return {
            "record": tokens[0],
            "atom_serial": atomSerial,
            "atom_name": atomName,
            "res_name": resName,
            "chain_id": chainId,
            "res_id": resId,
            "x": x,
            "y": y,
            "z": z,
            "occupancy": occupancy,
            "temp_factor": tempFactor,
            "element": element,
        }
    except (ValueError, TypeError, IndexError):
        # Some malformed records merge the atom serial and atom name without a separator,
        # e.g. 'ATOM  500000EPW  WAT ...'. Split that into serial + name before renumbering.
        serialMatch = re.match(r"^(ATOM|HETATM)\s*(\d+)([A-Za-z]+)\s+(\S+)\s+(\S+)\s+(\d+)\s+([-0-9.]+)\s+([-0-9.]+)\s+([-0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s*(\S+)?$", line)
        if serialMatch is None:
            return None

        atomSerial = int(serialMatch.group(2))
        atomName = serialMatch.group(3)
        resName = serialMatch.group(4)
        chainId = serialMatch.group(5)[0] if serialMatch.group(5) and len(serialMatch.group(5)) == 1 and serialMatch.group(5).isalpha() else "A"
        resId = serialMatch.group(6)
        x = float(serialMatch.group(7))
        y = float(serialMatch.group(8))
        z = float(serialMatch.group(9))
        occupancy = float(serialMatch.group(10))
        tempFactor = float(serialMatch.group(11))
        element = serialMatch.group(12) if serialMatch.group(12) else atomName[0].upper()

        return {
            "record": serialMatch.group(1),
            "atom_serial": atomSerial,
            "atom_name": atomName,
            "res_name": resName,
            "chain_id": chainId,
            "res_id": resId,
            "x": x,
            "y": y,
            "z": z,
            "occupancy": occupancy,
            "temp_factor": tempFactor,
            "element": element,
        }


def sanitize_pdb_lines(pdbText: str) -> str:
    """Split merged TER/ATOM rows and ensure a newline at the end of every PDB record."""
    text = pdbText.replace("\r\n", "\n").replace("\r", "\n")
    cleanedLines: list[str] = []

    for rawLine in text.split("\n"):
        line = rawLine.rstrip()
        if not line:
            continue

        if line.startswith("TER") and "ATOM" in line and line.find("ATOM") > 0:
            prefix = line[: line.find("ATOM")].rstrip()
            suffix = line[line.find("ATOM") :].rstrip()
            if prefix:
                cleanedLines.append(prefix)
            if suffix:
                cleanedLines.append(suffix)
            continue

        cleanedLines.append(line)

    sanitizedText = "\n".join(cleanedLines)
    if sanitizedText and not sanitizedText.endswith("\n"):
        sanitizedText += "\n"
    return sanitizedText if sanitizedText.endswith("\n") else sanitizedText + "\n"


def _coerce_pdb_float(value: object, *, default: float = 0.0) -> float:
    """Extract the first float-like token from malformed PDB coordinate fields."""
    if value is None:
        return default

    text = str(value).strip()
    if not text:
        return default

    match = re.search(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)", text)
    if match is None:
        return default

    try:
        return float(match.group(0))
    except ValueError:
        return default


def _repair_malformed_atom_line(line: str) -> str:
    """Repair a malformed ATOM/HETATM row by rebuilding it in canonical PDB columns."""
    if not line.startswith(("ATOM", "HETATM")):
        return line

    ## leave well-formed fixed-column rows untouched
    ## (whitespace-splitting breaks rows like 'HETATM10000 ...' where the serial touches the record name)
    try:
        float(line[30:38]), float(line[38:46]), float(line[46:54])
        return line
    except ValueError:
        pass

    tokens = line.split()
    if len(tokens) < 9:
        return line

    try:
        record = tokens[0]
        atomSerial = _decode_pdb_integer(tokens[1], default=1)
        atomName = tokens[2]
        resName = tokens[3]

        if len(tokens) >= 11 and tokens[4].isalpha() and len(tokens[4]) == 1:
            chainId = tokens[4]
            resId = tokens[5] if len(tokens) > 5 else "1"
            coordTokens = [t for t in tokens[6:] if re.search(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)", t)]
            x = _coerce_pdb_float(coordTokens[0], default=0.0) if len(coordTokens) > 0 else 0.0
            y = _coerce_pdb_float(coordTokens[1], default=0.0) if len(coordTokens) > 1 else 0.0
            z = _coerce_pdb_float(coordTokens[2], default=0.0) if len(coordTokens) > 2 else 0.0
            occupancy = _coerce_pdb_float(tokens[9], default=1.0) if len(tokens) > 9 else 1.0
            bfactor = _coerce_pdb_float(tokens[10], default=0.0) if len(tokens) > 10 else 0.0
            element = tokens[11] if len(tokens) > 11 else atomName[0].upper()
        else:
            chainId = "A"
            resId = tokens[4] if len(tokens) > 4 else "1"
            coordTokens = [t for t in tokens[5:] if re.search(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)", t)]
            x = _coerce_pdb_float(coordTokens[0], default=0.0) if len(coordTokens) > 0 else 0.0
            y = _coerce_pdb_float(coordTokens[1], default=0.0) if len(coordTokens) > 1 else 0.0
            z = _coerce_pdb_float(coordTokens[2], default=0.0) if len(coordTokens) > 2 else 0.0
            occupancy = _coerce_pdb_float(tokens[8], default=1.0) if len(tokens) > 8 else 1.0
            bfactor = _coerce_pdb_float(tokens[9], default=0.0) if len(tokens) > 9 else 0.0
            element = tokens[10] if len(tokens) > 10 else atomName[0].upper()

        return write_pdb_atom(
            record=record,
            atomSerial=atomSerial,
            atomName=atomName,
            resName=resName,
            chain=chainId,
            resNum=_decode_pdb_integer(resId),
            x=x,
            y=y,
            z=z,
            bfactor=bfactor,
            occupancy=occupancy,
            element=element,
        )
    except (ValueError, TypeError, IndexError):
        return line


def repair_pdb_file(pdbPath: str) -> str:
    """Repair malformed ATOM/HETATM records in a PDB file before parsing it."""
    if not Path(pdbPath).exists():
        return pdbPath

    with open(pdbPath, "r", encoding="utf-8", errors="ignore") as pdb:
        originalText = pdb.read()

    fixedLines: list[str] = []
    for rawLine in originalText.splitlines():
        line = rawLine.rstrip()
        if not line:
            continue
        if line.startswith(("ATOM", "HETATM")):
            fixedLines.append(_repair_malformed_atom_line(line))
        else:
            fixedLines.append(line)

    with open(pdbPath, "w", encoding="utf-8") as pdb:
        pdb.write("\n".join(fixedLines) + "\n")

    return pdbPath


def renumber_pdb_atom_serials(pdbPath: str) -> None:
    """Rewrite malformed ATOM/HETATM rows into canonical 80-column PDB records."""
    repair_pdb_file(pdbPath)
    with open(pdbPath, "r", encoding="utf-8", errors="ignore") as pdb:
        originalText = pdb.read()

    sanitizedText = sanitize_pdb_lines(originalText)
    lines = sanitizedText.split("\n")

    sanitizedLines: list[str] = []
    nextAtomSerial = 1
    residueIndexMap: dict[tuple[str, str], int] = {}

    for rawLine in lines:
        if not rawLine.strip():
            continue

        line = rawLine.rstrip()
        if not line.startswith(("ATOM", "HETATM")):
            sanitizedLines.append(line + "\n")
            continue

        parsed = _parse_pdb_atom_line(line)
        if parsed is None:
            sanitizedLines.append(line + "\n")
            continue

        atomSerial = nextAtomSerial
        chainId = (parsed["chain_id"] or "A")[:1]
        resKey = (chainId, str(parsed["res_id"]).strip() or "1")
        if resKey not in residueIndexMap:
            residueIndexMap[resKey] = len(residueIndexMap) + 1
        resIdInt = residueIndexMap[resKey]

        sanitizedLines.append(
            write_pdb_atom(
                record=parsed["record"],
                atomSerial=atomSerial,
                atomName=parsed["atom_name"],
                resName=parsed["res_name"],
                chain=chainId,
                resNum=resIdInt,
                x=parsed["x"],
                y=parsed["y"],
                z=parsed["z"],
                bfactor=parsed["temp_factor"],
                occupancy=parsed["occupancy"],
                element=parsed["element"],
            ) + "\n"
        )
        nextAtomSerial += 1

    with open(pdbPath, "w", encoding="utf-8") as pdb:
        pdb.writelines(sanitizedLines)
