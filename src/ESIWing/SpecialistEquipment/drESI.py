## BASIC PYTHON LIBRARIES
import os
from os import path as p
import numpy as np
import yaml
import subprocess
import math
import importlib.util

_ffSpec = importlib.util.spec_from_file_location(
    "drESI_drForcefield", p.join(p.dirname(p.dirname(p.abspath(__file__))), "UtilitiesCloset", "drForcefield.py"))
drForcefield = importlib.util.module_from_spec(_ffSpec)
_ffSpec.loader.exec_module(drForcefield)


## ERROR HANDLING ##

## PARALLELISATION LIBRARIES


def ESIOperation(ESI_Count, Water_Count) -> dict:
    """
    adds simulation Type and config if the simulation is ESI

    
    Args:
        ESI_Count(int): increment of ESI simulation; 1 or less loads the initial ESI procedure
        Water_Count(int): number of waters left in the droplet; 50 or more loads the main ESI procedure, otherwise the final one
    """
    CurrentWorkingDir= os.getcwd()
    FilePath= os.path.dirname(os.path.abspath(__file__))
    os.chdir(os.path.expanduser('~'))
    os.chdir(FilePath)
    if ESI_Count <= 1 :
        with open("ESI_Inital.yaml", "r") as yamlFile:
            Procedure: dict = yaml.safe_load(yamlFile)
            os.chdir(os.path.expanduser('~'))
            os.chdir(CurrentWorkingDir)
    else:
        if Water_Count >= 50:
            with open("ESI.yaml", "r") as yamlFile:
                Procedure: dict = yaml.safe_load(yamlFile)
                os.chdir(os.path.expanduser('~'))
                os.chdir(CurrentWorkingDir)
        else:
            with open("ESI_Final.yaml", "r") as yamlFile:
                Procedure: dict = yaml.safe_load(yamlFile)
                os.chdir(os.path.expanduser('~'))
                os.chdir(CurrentWorkingDir)
    return Procedure


def ESI_Handler(Cutoff: int, PDBfile: str, ESI_Count, Mode, charge, forcefield: dict = None, ligandCharge: int = 0):
    '''
    Removes all atoms from a pdb file further than the cutoff distance, then cleans the pdb file for further simulations using cpptraj

    Args:
        Cutoff(int): Cutoff distance for ESI simulations
        PDBfile(str): pdbfile path
        ESI_Count(int): increment of ESI simulation
        Mode(str): "Positive" or "Negative" ESI mode, sets the sign of the droplet's charge
        charge(int): the protein's own charge; the droplet's net charge is set to the Rayleigh limit
        forcefield(dict): miscInfo forcefield ({"protein": ..., "water": ...}), used to build the droplet
        ligandCharge(int): total charge of the ligands, added to the protein charge to give the solute charge
    Returns:
        Nothing
    '''


    ## handles the save name of the output pdb file 
    saveName= PDBfile.removesuffix(".pdb")+"_strip.pdb"
    

    ## only the first ESI step builds the droplet, later steps remove the waters that have evaporated away
    ## and then loses charge (ion evaporation / fission) so the smaller droplet is not above its new Rayleigh limit
    if ESI_Count != 1:
        strip_distant_waters(PDBfile, Cutoff)
        enforce_rayleigh_limit(PDBfile, Mode, int(charge) + int(ligandCharge), Cutoff)
        return

    Prep(PDBfile, saveName)
    DropletFormation(saveName, Mode, charge, forcefield, ligandCharge)
    ## only replace the original once the droplet has been built successfully
    os.replace(saveName, PDBfile)
    return


## residue names treated as water, and atom names treated as free ions, by strip_distant_waters
WATER_RES_NAMES = {"HOH", "WAT", "TIP3", "T3P", "SOL"}
ION_ATOM_NAMES = {"NA", "NA+", "CL", "CL-", "K", "K+"}

def strip_distant_waters(PDBfile: str, Cutoff: float) -> int:
    '''
    Removes every water molecule whose closest atom is further than Cutoff Angstroms from the protein
    (every atom that is not water or a free ion), to mimic the droplet shrinking between ESI cycles.
    The PDB file is rewritten in place.

    Args:
        PDBfile(str): pdbfile path
        Cutoff(float): distance in Angstroms
    Returns:
        removedCount(int): number of water molecules removed
    '''
    from scipy.spatial import cKDTree

    with open(PDBfile, "r") as pdb:
        lines = pdb.readlines()

    ## group atom lines into residues (resName, chain, resSeq, iCode), in file order
    residues: list = []
    proteinCoords: list = []
    lineResidue: dict = {}
    for lineIndex, line in enumerate(lines):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        residueKey = line[17:27]
        if not residues or residues[-1]["key"] != residueKey:
            residues.append({"key": residueKey, "lines": [], "coords": []})
        coords = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        residues[-1]["lines"].append(lineIndex)
        residues[-1]["coords"].append(coords)
        lineResidue[lineIndex] = len(residues) - 1
        resName = line[17:21].strip().upper()
        atomName = line[12:16].strip().upper()
        if resName not in WATER_RES_NAMES and atomName not in ION_ATOM_NAMES:
            proteinCoords.append(coords)

    if not proteinCoords:
        raise RuntimeError(f"No protein atoms found in {PDBfile}: cannot strip distant waters")
    proteinTree = cKDTree(np.array(proteinCoords))

    ## a water is removed only if all of its atoms are outside the cutoff
    removedResidues: set = set()
    for residueIndex, residue in enumerate(residues):
        if residue["key"][0:4].strip().upper() not in WATER_RES_NAMES:
            continue
        distances, _ = proteinTree.query(np.array(residue["coords"]))
        if np.min(distances) > Cutoff:
            removedResidues.add(residueIndex)

    if not removedResidues:
        return 0

    ## rewrite the file, also dropping TER records left behind by removed waters
    keptLines: list = []
    lastAtomRemoved = False
    for lineIndex, line in enumerate(lines):
        if lineIndex in lineResidue:
            lastAtomRemoved = lineResidue[lineIndex] in removedResidues
            if not lastAtomRemoved:
                keptLines.append(line)
        elif line.startswith("TER") and lastAtomRemoved:
            continue
        else:
            keptLines.append(line)

    with open(PDBfile, "w") as pdb:
        pdb.writelines(keptLines)
    print(f"\n-->    Removed {len(removedResidues)} water molecules further than {Cutoff} Å from the protein")
    return len(removedResidues)

## water surface tension (N/m), vacuum permittivity (F/m) and elementary charge (C) for the Rayleigh limit
WATER_SURFACE_TENSION = 0.072
VACUUM_PERMITTIVITY = 8.8541878188e-12
ELEMENTARY_CHARGE = 1.602176634e-19
## volumes used to turn the droplet contents into a radius: one water molecule (A^3)
## and protein/ligand volume per Dalton (A^3/Da) for a density of 1.35 g/cm^3
WATER_MOLECULE_VOLUME = 29.9
SOLUTE_VOLUME_PER_DALTON = 1.66054 / 1.35
## an ion further than this (A) from every water and solute atom has left the droplet
ION_EVAPORATION_DISTANCE = 6.0
ELEMENT_MASSES = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "S": 32.06, "P": 30.974,
                  "F": 18.998, "CL": 35.45, "BR": 79.904, "I": 126.90, "FE": 55.845, "ZN": 65.38,
                  "MG": 24.305, "CA": 40.078, "MN": 54.938, "CU": 63.546, "SE": 78.971}


def rayleigh_limit(radiusNm: float) -> int:
    """Rayleigh limit z_R = 8*pi*sqrt(gamma*epsilon0*R^3)/e of a water droplet of radius R (nm), as a number of charges."""
    radius = radiusNm * 1e-9
    return round(8 * math.pi * math.sqrt(WATER_SURFACE_TENSION * VACUUM_PERMITTIVITY * radius ** 3) / ELEMENTARY_CHARGE)


def ion_charge(atomName: str) -> int:
    """+1 for Na+/K+, -1 for Cl-, from the atom name."""
    return -1 if atomName.upper().startswith("CL") else 1


def atom_mass(line: str) -> float:
    """Mass of a PDB atom from its element column, or from its atom name if the column is blank."""
    element = line[76:78].strip().upper() if len(line) >= 78 else ""
    if not element:
        element = "".join(c for c in line[12:16] if c.isalpha()).upper()[:1]
    return ELEMENT_MASSES.get(element, ELEMENT_MASSES.get(element[:1], 12.011))


def enforce_rayleigh_limit(PDBfile: str, Mode: str, soluteCharge: int, Cutoff: float) -> int:
    '''
    Models the charge the droplet loses as it shrinks (ion evaporation / Coulomb fission).
    Ions that have left the droplet are removed first. The droplet radius is then worked out from the volume of
    the remaining water and solute, and the outermost charge-carrying ions are removed until the droplet's net
    charge (solute + ions) is no larger than the Rayleigh limit for that radius.
    The PDB file is rewritten in place.

    Args:
        PDBfile(str): pdbfile path
        Mode(str): "Positive" or "Negative"
        soluteCharge(int): charge of the protein plus ligands
        Cutoff(float): distance (A) from the solute beyond which an ion counts as evaporated
    Returns:
        removedCount(int): number of ions removed
    '''
    from scipy.spatial import cKDTree
    if Mode not in ("Positive", "Negative"):
        raise ValueError(f"ESI mode must be 'Positive' or 'Negative', not '{Mode}'")
    sign = 1 if Mode == "Positive" else -1

    with open(PDBfile, "r") as pdb:
        lines = pdb.readlines()

    waterKeys: set = set()
    waterCoords: list = []
    soluteCoords: list = []
    soluteMass = 0.0
    ions: list = []
    for lineIndex, line in enumerate(lines):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        coords = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        resName = line[17:21].strip().upper()
        atomName = line[12:16].strip().upper()
        if resName in WATER_RES_NAMES:
            waterKeys.add(line[17:27])
            waterCoords.append(coords)
        elif atomName in ION_ATOM_NAMES:
            ions.append({"line": lineIndex, "coords": np.array(coords), "charge": ion_charge(atomName)})
        else:
            soluteCoords.append(coords)
            soluteMass += atom_mass(line)
    if not soluteCoords:
        raise RuntimeError(f"No protein atoms found in {PDBfile}: cannot apply the Rayleigh limit")

    soluteCoords = np.array(soluteCoords)
    dropletCoords = np.vstack([soluteCoords, np.array(waterCoords)]) if waterCoords else soluteCoords
    soluteTree = cKDTree(soluteCoords)
    dropletTree = cKDTree(dropletCoords)
    centre = dropletCoords.mean(axis=0)

    ## 1. ions that have flown off the droplet (of either sign) are gone
    removed: set = set()
    for ion in ions:
        soluteDistance, _ = soluteTree.query(ion["coords"])
        dropletDistance, _ = dropletTree.query(ion["coords"])
        if soluteDistance > Cutoff or dropletDistance > ION_EVAPORATION_DISTANCE:
            removed.add(ion["line"])
    evaporatedCount = len(removed)

    ## 2. Rayleigh limit of what is left, from its volume
    volume = len(waterKeys) * WATER_MOLECULE_VOLUME + soluteMass * SOLUTE_VOLUME_PER_DALTON
    radiusNm = (3 * volume / (4 * math.pi)) ** (1 / 3) / 10
    RLim = rayleigh_limit(radiusNm)

    ## 3. remove the outermost ions carrying the droplet's charge until it is at or below the limit
    keptIons = [ion for ion in ions if ion["line"] not in removed]
    netCharge = soluteCharge + sum(ion["charge"] for ion in keptIons)
    chargeCarriers = sorted((ion for ion in keptIons if ion["charge"] == sign),
                            key=lambda ion: -np.linalg.norm(ion["coords"] - centre))
    for ion in chargeCarriers:
        if sign * netCharge <= RLim:
            break
        removed.add(ion["line"])
        netCharge -= ion["charge"]

    print(f"\n-->    Droplet radius {radiusNm:.2f} nm ({len(waterKeys)} waters): Rayleigh limit {RLim}. "
          f"Removed {evaporatedCount} evaporated and {len(removed) - evaporatedCount} excess ions, net charge now {netCharge:+d}")
    if sign * netCharge > RLim:
        print(f"-->    WARNING: the solute charge ({soluteCharge:+d}) alone is above the Rayleigh limit; "
              f"no more {Mode.lower()} ions are left to remove")

    if removed:
        ## drop the removed ions and any TER record straight after them
        keptLines: list = []
        lastRemoved = False
        for lineIndex, line in enumerate(lines):
            if line.startswith(("ATOM", "HETATM")):
                lastRemoved = lineIndex in removed
                if not lastRemoved:
                    keptLines.append(line)
            elif line.startswith("TER") and lastRemoved:
                continue
            else:
                keptLines.append(line)
        with open(PDBfile, "w") as pdb:
            pdb.writelines(keptLines)

    logFile = os.path.join(os.path.dirname(os.path.abspath(PDBfile)), "rayleigh_charge_log.csv")
    writeHeader = not os.path.exists(logFile)
    with open(logFile, "a") as log:
        if writeHeader:
            log.write("pdb,waters,radius_nm,rayleigh_limit,solute_charge,ions_evaporated,ions_removed_excess,net_charge\n")
        log.write(f"{os.path.basename(PDBfile)},{len(waterKeys)},{radiusNm:.3f},{RLim},{soluteCharge},"
                  f"{evaporatedCount},{len(removed) - evaporatedCount},{netCharge}\n")
    return len(removed)

## residue names of the ions drMD adds or finds in solvated structures
ION_RES_NAMES = {"NA", "NA+", "CL", "CL-", "K", "K+"}

def Prep(PDBfile, saveName):
    ## strips water and ions only, so ligands and cofactors are kept for the droplet,
    ## and centres the system on the protein (residues up to the last OXT atom, as cpptraj masks count them)
    with open(PDBfile, 'r') as pdb:
        Residue_Number=0
        Residue_Index=0
        Previous_Residue= None
        solventNames= set()
        for row in pdb:
            if not row.startswith(("ATOM", "HETATM")):
                continue
            Residue= row[17:27]
            if Residue != Previous_Residue:
                Residue_Index +=1
                Previous_Residue= Residue
            if row[12:16].strip() == "OXT":
                Residue_Number= Residue_Index
            resName= row[17:21].strip()
            if resName.upper() in WATER_RES_NAMES or resName.upper() in ION_RES_NAMES:
                solventNames.add(resName)
    if Residue_Number == 0:
        raise RuntimeError(f"No OXT atom found in {PDBfile}: cannot work out which residues belong to the protein")

    ##writes the input file to be run in cpptraj 
    cpptrajInputs: str = p.join( "Strip.in")
    with open(cpptrajInputs, "w") as f:
        f.write(f"parm {PDBfile}\n")
        f.write(f"trajin {PDBfile}\n")
        f.write(f"reference  {PDBfile}\n")
        f.write(f"center :1-{Residue_Number} mass origin\n")
        if solventNames:
            f.write(f"strip :{','.join(sorted(solventNames))}\n")
        f.write("fixatomorder\n")
        f.write(f'trajout {saveName} nobox\n')


    ## command to run cpptraj
    CpptrajCommand: str = "cpptraj -i Strip.in"
    try: 
       # Execute the command and capture its output
        result: subprocess.CompletedProcess[str] = subprocess.run(
            CpptrajCommand.split(),
            capture_output=True,
            check=True,
            text=True, 
            env = os.environ
            )
    except subprocess.CalledProcessError as errorMessage:
        raise RuntimeError(f"cpptraj failed on {PDBfile}:\n{errorMessage.stdout}\n{errorMessage.stderr}") from errorMessage
    if not p.isfile(saveName):
        raise RuntimeError(f"cpptraj did not write {saveName}:\n{result.stdout}\n{result.stderr}")

    return

def DropletFormation(PDBfile, Mode, charge, forcefield: dict = None, ligandCharge: int = 0):
    ## reads coordinates from the fixed PDB columns, so missing chain IDs or touching columns do not break parsing
    with open(PDBfile, 'r') as pdb:
        Coords= np.array([[float(row[30:38]), float(row[38:46]), float(row[46:54])]
                          for row in pdb if row.startswith(("ATOM", "HETATM"))])
    if len(Coords) == 0:
        raise RuntimeError(f"No atoms found in {PDBfile}")
    DropletCenter, DropletRadius= DefineDroplet(Coords)

    ## Rayleigh limit: z = 8*pi*sqrt(gamma*epsilon0*R^3)/e, with R in nm converted to m
    RLim= rayleigh_limit(DropletRadius)
    print(f"\n-->    Created a droplet centered around {round(DropletCenter[0],2)}, {round(DropletCenter[1],2)}, {round(DropletCenter[2],2)}, of radius {round(DropletRadius,2)} nm")

    ## charge is the protein's charge; the droplet's net charge (protein + ligands + ions) is set to the Rayleigh limit
    if Mode == "Positive":
        TargetCharge= RLim
    elif Mode == "Negative":
        TargetCharge= -RLim
    else:
        raise ValueError(f"ESI mode must be 'Positive' or 'Negative', not '{Mode}'")
    SoluteCharge= int(charge) + int(ligandCharge)
    ExcessCharge= TargetCharge - SoluteCharge
    ## the majority ion is kept at the Rayleigh limit, the minority ion makes up the difference
    MajorityIons= max(RLim, abs(ExcessCharge))
    MinorityIons= MajorityIons - abs(ExcessCharge)
    if ExcessCharge >= 0:
        Sodium_Number, Chloride_Number= MajorityIons, MinorityIons
    else:
        Sodium_Number, Chloride_Number= MinorityIons, MajorityIons


    print(f"\n-->    Adding {Sodium_Number} Sodium ions and {Chloride_Number} Chloride ions to the droplet (protein {int(charge):+d}, ligands {int(ligandCharge):+d}, droplet net charge {TargetCharge:+d} = Rayleigh limit)")

    DropletFile= PDBfile.removesuffix(".pdb")+ "_droplet.pdb"
    if p.isfile(DropletFile):
        os.remove(DropletFile)
    ## forcefield and water model from the config (defaults match drConfigTriage)
    forcefield = forcefield or {}
    ForcefieldDict = drForcefield.Forcefield(forcefield.get("protein", "a19SB"), forcefield.get("water", "Tip3p"))
    TleapInputs: str = p.join( "Droplet.in")
    with open(TleapInputs, "w") as f:
        f.write(f"source {ForcefieldDict['protein']} \n")
        f.write(f"source {ForcefieldDict['water']} \n")
        f.write("source leaprc.gaff2 \n")
        f.write(f"loadamberparams {ForcefieldDict['ion1']}\n")
        if ForcefieldDict['ion2'] != ForcefieldDict['ion1']:
            f.write(f"loadamberparams {ForcefieldDict['ion2']}\n")
        ## ligand / non-canonical residue parameters next to the input PDB, so tleap recognises them
        for line in ligand_parameter_commands(p.dirname(p.abspath(PDBfile))):
            f.write(line)
        f.write(f"mol = loadpdb {PDBfile} \n")
        ## a single spherical water cap, matching the radius used for the Rayleigh limit
        f.write(f"solvateCap mol {ForcefieldDict['box']} {{ {DropletCenter[0]:.3f} {DropletCenter[1]:.3f} {DropletCenter[2]:.3f} }} {DropletRadius*10:.2f} 2.0 \n")
        ## addions with 0 means "neutralise" in tleap, so only add ions when there are some to add
        if Sodium_Number > 0:
            f.write(f"addions mol Na+ {Sodium_Number}\n")
        if Chloride_Number > 0:
            f.write(f"addions mol Cl- {Chloride_Number}\n")
        f.write(f"savepdb mol {DropletFile} \n")
        f.write("quit \n")
    
    print("\n-->    preparing the droplet")
    TleapCommand = "tleap -f Droplet.in"
    try: 
       # Execute the command and capture its output
        result: subprocess.CompletedProcess[str] = subprocess.run(
            TleapCommand.split(),
            capture_output=True,
            check=True,
            text=True, 
            env = os.environ
            )
    except subprocess.CalledProcessError as errorMessage:
        raise RuntimeError(f"tleap failed on {PDBfile}:\n{errorMessage.stdout}\n{errorMessage.stderr}") from errorMessage
    ## tleap often exits 0 even when it fails, so check the output file was written
    if not p.isfile(DropletFile):
        raise RuntimeError(f"tleap did not write {DropletFile}:\n{result.stdout}\n{result.stderr}")
    os.replace(DropletFile, PDBfile)
        
    return


def ligand_parameter_commands(paramDir: str) -> list:
    '''
    tleap commands that load the ligand parameter files (frcmod, mol2, lib, prepi) found in paramDir.
    A mol2 unit is named after its substructure (residue) name, so it matches the residue in the PDB.
    '''
    commands = []
    if not p.isdir(paramDir):
        return commands
    for fileName in sorted(os.listdir(paramDir)):
        filePath = p.join(paramDir, fileName)
        ext = p.splitext(fileName)[1].lower()
        if ext == ".frcmod":
            commands.append(f"loadamberparams {filePath}\n")
        elif ext in (".lib", ".off"):
            commands.append(f"loadoff {filePath}\n")
        elif ext in (".prepi", ".prep"):
            commands.append(f"loadamberprep {filePath}\n")
    for fileName in sorted(os.listdir(paramDir)):
        if p.splitext(fileName)[1].lower() != ".mol2":
            continue
        resName = mol2_residue_name(p.join(paramDir, fileName)) or p.splitext(fileName)[0]
        commands.append(f"{resName} = loadmol2 {p.join(paramDir, fileName)}\n")
    return commands


def mol2_residue_name(mol2File: str):
    '''Returns the substructure (residue) name of the first atom in a mol2 file, or None.'''
    inAtoms = False
    with open(mol2File, "r") as mol2:
        for line in mol2:
            if line.startswith("@<TRIPOS>"):
                inAtoms = line.strip() == "@<TRIPOS>ATOM"
                continue
            fields = line.split()
            if inAtoms and len(fields) >= 8:
                return fields[7][:3]
    return None


def DefineDroplet(Coordinates):
    ## radius (nm) is the furthest atom from the centre plus a 55 Angstrom water layer
    Center= np.mean(Coordinates, axis=0)
    Vectors= np.linalg.norm(Coordinates - Center, axis=1)
    Radius= (np.max(Vectors)+55)/10
    return Center, Radius
