import os
import numpy as np
import math
import random
import subprocess
from pdbUtils import pdbUtils
from UtilitiesCloset import drListInitiator
import pandas as pd

## Side-chain charges as TLeap assigns them from residue names (AMBER protein libraries).
## Residue names not listed here (incl. TYR, HIS/HID/HIE, ASH, GLH, LYN, CYS, CYX) are neutral.
RESIDUE_NAME_CHARGES: dict = {"LYS": 1, "ARG": 1, "HIP": 1, "ASP": -1, "GLU": -1, "CYM": -1}
N_TERMINAL_CAPS: set = {"ACE"}
C_TERMINAL_CAPS: set = {"NME", "NHE"}
## dynamic_charger's random starting protonation uses its own generator, reseeded on every call,
## so the same input always gives the same protonation states (and other code's use of random is unaffected)
DYNAMIC_CHARGER_SEED: int = 0
_CHARGER_RNG = random.Random(DYNAMIC_CHARGER_SEED)
## pdb2pqr's own SG-SG cutoff (pdb2pqr.config.BONDED_SS_LIMIT) for calling a disulphide
DISULPHIDE_SG_CUTOFF: float = 2.5


def get_residue_name_charges(pdbDf: pd.DataFrame) -> dict:
    """Side-chain charge of each amino-acid residue, keyed (CHAIN_ID, RES_ID), from its residue name only."""
    aminoAcids = drListInitiator.get_amino_acid_residue_names()
    residues = pdbDf.drop_duplicates(["CHAIN_ID", "RES_ID"])
    residues = residues[residues["RES_NAME"].isin(aminoAcids)]
    return {(chainId, resId): RESIDUE_NAME_CHARGES.get(resName, 0)
            for chainId, resId, resName in zip(residues["CHAIN_ID"], residues["RES_ID"], residues["RES_NAME"])}


def get_tleap_charge(pdbDf: pd.DataFrame) -> int:
    """
    Net protein charge exactly as TLeap will build it: side-chain charges from residue names,
    plus a charged N-terminus (+1) and C-terminus (-1) on every chain that is not capped.
    Charges that residue names cannot express (e.g. a deprotonated TYR or a neutral terminus
    in a pdb2pqr/propka PQR) are deliberately not counted, because TLeap will not build them.
    """
    aminoAcids = drListInitiator.get_amino_acid_residue_names()
    residues = pdbDf.drop_duplicates(["CHAIN_ID", "RES_ID"])
    residues = residues[residues["RES_NAME"].isin(aminoAcids)]
    charge = sum(RESIDUE_NAME_CHARGES.get(resName, 0) for resName in residues["RES_NAME"])
    for _, chainResidues in residues.groupby("CHAIN_ID", sort=False):
        chainNames = chainResidues["RES_NAME"].tolist()
        if chainNames[0] not in N_TERMINAL_CAPS:
            charge += 1
        if chainNames[-1] not in C_TERMINAL_CAPS:
            charge -= 1
    return int(charge)


def check_final_charge(pdbFile: str, targetCharge: int) -> None:
    """Raise if the residue names in pdbFile will not give targetCharge once built by TLeap."""
    finalCharge = get_tleap_charge(pdbUtils.pdb2df(pdbFile))
    if finalCharge != targetCharge:
        raise RuntimeError(
            f"Charging {pdbFile} gave a charge of {finalCharge} (as TLeap will build it), "
            f"not the target charge of {targetCharge}"
        )


def restore_terminal_caps(capSourceDf: pd.DataFrame, chargedDf: pd.DataFrame) -> pd.DataFrame:
    """
    pdb2pqr drops ACE / NME / NHE caps, which would leave TLeap building charged termini instead.
    Puts the caps from capSourceDf (heavy atoms only; TLeap adds the hydrogens) back at the start /
    end of their chains in chargedDf, removing any OXT pdb2pqr added to the residue before a C-terminal cap.
    Returns chargedDf unchanged (the same object) if there are no caps to restore.
    """
    capNames = N_TERMINAL_CAPS | C_TERMINAL_CAPS
    caps = strip_hydrogens(capSourceDf[capSourceDf["RES_NAME"].isin(capNames)])
    if caps.empty or chargedDf["RES_NAME"].isin(capNames).any():
        return chargedDf
    chainDfs = []
    for chainId, chainDf in chargedDf.groupby("CHAIN_ID", sort=False):
        chainCaps = caps[caps["CHAIN_ID"] == chainId]
        nCap = chainCaps[chainCaps["RES_NAME"].isin(N_TERMINAL_CAPS)].copy()
        cCap = chainCaps[chainCaps["RES_NAME"].isin(C_TERMINAL_CAPS)].copy()
        ## AMBER's NME template calls the methyl carbon C, where PDB files use CH3
        cCap.loc[(cCap["RES_NAME"] == "NME") & (cCap["ATOM_NAME"] == "CH3"), "ATOM_NAME"] = "C"
        if not cCap.empty:
            lastResId = chainDf["RES_ID"].max()
            chainDf = chainDf[~((chainDf["RES_ID"] == lastResId) & (chainDf["ATOM_NAME"] == "OXT"))]
            cCap["RES_ID"] = lastResId + 1
        if not nCap.empty:
            nCap["RES_ID"] = chainDf["RES_ID"].min() - 1
        chainDfs.append(pd.concat([nCap, chainDf, cCap], axis=0))
    restoredDf = pd.concat(chainDfs, axis=0).reset_index(drop=True)
    restoredDf["ATOM_ID"] = range(1, len(restoredDf) + 1)
    return restoredDf


def fill_charge_details(chargeDetails: dict | None, method: str, requestedCharge: int | None,
                        chargedPdb: str, pH=None, flippedResidues: list | None = None) -> None:
    """
    Records what a charger decided, for the methods log: the method, the requested target
    (None = native charge kept), the charge TLeap will build, the pH used, any residues flipped
    by hand, and the count of each titratable residue state in the output.
    """
    if chargeDetails is None:
        return
    outDf = pdbUtils.pdb2df(chargedPdb)
    residueNames = outDf.drop_duplicates(["CHAIN_ID", "RES_ID"])["RES_NAME"]
    titratableResNames = ["LYS", "LYN", "ARG", "HIP", "HID", "HIE", "HIS", "ASP", "ASH", "GLU", "GLH", "CYS", "CYM", "CYX"]
    counts = residueNames.value_counts()
    chargeDetails.update({
        "method": method,
        "targetCharge": requestedCharge,
        "finalCharge": get_tleap_charge(outDf),
        "pH": pH,
        "flippedResidues": flippedResidues or [],
        "residueStates": {name: int(counts[name]) for name in titratableResNames if name in counts},
    })


## titratable residue names dynamic_charger can (de)protonate
PROT_RES_CODES: tuple = ("LYS", "HIP", "ASH", "GLH", "CYS")
DEPROT_RES_CODES: tuple = ("ASP", "GLU", "LYN", "HID", "HIS", "HIE", "CYM")
## add_charge: new residue name and residue charge when a site gains / loses a proton
PROTONATED_STATES: dict = {"LYN": ("LYS", 1.0), "HID": ("HIP", 1.0), "HIS": ("HIP", 1.0), "HIE": ("HIP", 1.0),
                           "ASP": ("ASH", 0), "GLU": ("GLH", 0), "CYM": ("CYS", 0)}
DEPROTONATED_STATES: dict = {"LYS": ("LYN", 0), "HIP": ("HIS", 0), "ASH": ("ASP", -1),
                             "GLH": ("GLU", -1), "CYS": ("CYM", -1)}
## move_charge: residue name a site flips to when it swaps protonation state
SWAPPED_STATES: dict = {"LYS": "LYN", "LYN": "LYS", "HIS": "HIP", "HID": "HIP", "HIE": "HIP", "HIP": "HIS",
                        "GLH": "GLU", "GLU": "GLH", "ASP": "ASH", "ASH": "ASP", "CYM": "CYS", "CYS": "CYM"}
## move_charge: change in charge of a candidate site when it swaps protonation state
SWAP_CHARGE_CHANGES: dict = {"LYS": -1.0, "LYN": 1.0, "HIP": -1.0, "HIS": 1.0, "HID": 1.0, "HIE": 1.0,
                             "GLU": 1.0, "GLH": -1.0, "ASP": 1.0, "ASH": -1.0, "CYM": 1.0, "CYS": -1.0}


def dynamic_charger (pdbFile: str, targetCharge: int | None, chargeDetails: dict | None = None):
    """
    targetCharge None keeps the protein's current charge (protonation states are still optimised).
    If chargeDetails is given, it is filled with what was decided (see fill_charge_details).
    """
    requestedCharge = targetCharge
    print("\n-->    Adding charges to protein to reach target charge of: ", targetCharge)
    _CHARGER_RNG.seed(DYNAMIC_CHARGER_SEED)

    pdbDf, newPdbDf, seqResidues, seqChains = load_charger_inputs(pdbFile)
    ## Get protein Charge and titratable sites
    totalCharge, resCharge= get_protein_charge(seqResidues, seqChains)
    if targetCharge is None:
        targetCharge= totalCharge
    titrateSites= get_titrate_sites(pdbDf)

    ## if the charge of the pdb is not the same as the target charge
    if targetCharge != totalCharge:
        titrateSites, seqResidues =add_charge(titrateSites, totalCharge, targetCharge, resCharge, seqResidues)
        newPdbDf, seqResidues= update_residues(newPdbDf, seqResidues)
        totalCharge, resCharge= get_protein_charge(seqResidues, seqChains)

    ## optimise proton location to reduce total energy
    titrateSites = optimise_proton_locations(titrateSites, resCharge, seqChains)

    ## updates the residues in the pdbDf
    for indexSite, site in titrateSites.iterrows():
        resNumber= int(site.loc["RES_ID"])-1
        seqResidues[resNumber] = site.loc["RES_NAME"]
    newPdbDf, seqResidues= update_residues(newPdbDf, seqResidues)

    protPqr = run_pdb2pqr_on_charged(pdbFile, newPdbDf, targetCharge)
    ## pdb2pqr can rename residues (e.g. CYS -> CYX), so check what TLeap will actually build
    check_final_charge(protPqr, targetCharge)
    fill_charge_details(chargeDetails, "dynamic", requestedCharge, protPqr)
    chargedPdbfile= protPqr
    return chargedPdbfile


def load_charger_inputs(pdbFile: str):
    """
    Reads pdbFile for dynamic_charger: marks disulphides, renumbers residues sequentially and
    returns the renumbered DataFrame, a copy of it to edit, and the residue names and chain ids in order.
    """
    pdbDf = pdbUtils.pdb2df(pdbFile)
    pdbDf = mark_disulphides(pdbDf)
    pdbDf, orderedResidues = build_residue_order(pdbDf)
    newPdbDf= pdbDf.copy()

    ## Get protein Sequence
    seqResidues=[]
    seqChains=[]
    for chainId, _, residueName in orderedResidues:
        seqResidues.append(residueName)
        seqChains.append(chainId)
    return pdbDf, newPdbDf, seqResidues, seqChains


def optimise_proton_locations(titrateSites: pd.DataFrame, resCharge, seqChains: list) -> pd.DataFrame:
    """Runs 10 rounds of move_charge, keeping each move that lowers the Coulomb + proton affinity energy."""
    ## nothing to optimise without titratable sites
    if titrateSites.empty:
        return titrateSites
    ## Get the Coulombic and proton affinity energy for the current sequence
    coulombEnergy, siteCoulomb= calculate_coulomb_energy(resCharge, titrateSites)
    paEnergy, sitePAEnergy= calculate_proton_affinity_energy(titrateSites, seqChains)
    totalEnergy= coulombEnergy+ paEnergy

    optEnergy= totalEnergy
    testTotalEnergy= totalEnergy
    testResCharge= np.copy(resCharge)
    testSiteCoulomb= np.copy(siteCoulomb)
    testTitrateSites= titrateSites.copy()

    for i in range(10):
        testTitrateSites, testResCharge= move_charge(testTitrateSites, testSiteCoulomb, testResCharge, testTotalEnergy, seqChains)
        testCoulombEnergy, testSiteCoulomb= calculate_coulomb_energy(testResCharge, testTitrateSites)
        testPaEnergy, testSitePaEnergy= calculate_proton_affinity_energy(testTitrateSites, seqChains)
        testTotalEnergy= testCoulombEnergy+ testPaEnergy
        if testTotalEnergy < optEnergy:
            titrateSites= testTitrateSites.copy()
            optEnergy= testTotalEnergy
            siteCoulomb= np.copy(testSiteCoulomb)
            resCharge= np.copy(testResCharge)
        testTitrateSites= titrateSites.copy()
        testResCharge= np.copy(resCharge)
        testTotalEnergy= optEnergy
    return titrateSites


def run_pdb2pqr_on_charged(pdbFile: str, newPdbDf: pd.DataFrame, targetCharge: int) -> str:
    """
    Writes the charged DataFrame and runs pdb2pqr to fix and clean it up, removing the
    intermediate PDB and the pdb2pqr log. Returns the path of the pdb2pqr output.
    """
    outPdbFile = pdbFile.removesuffix('.pdb') + '_Charged.pdb'
    pdbUtils.df2pdb(newPdbDf, outPdbFile)
    protPqr= pdbFile.removesuffix(".pdb")+f"_{targetCharge}.pdb"
    pdb2pqrArgs: str = ["pdb2pqr",
                         "--ffout", "AMBER",
                          "--keep-chain",
                             outPdbFile, protPqr]
    try:
        subprocess.run(pdb2pqrArgs, capture_output=True, check=True, text=True, env=os.environ)
    except subprocess.CalledProcessError as errorMessage:
        raise RuntimeError(f"pdb2pqr failed while charging {pdbFile}: {errorMessage.stderr or errorMessage.stdout}") from errorMessage
    finally:
        for leftover in (outPdbFile, protPqr.removesuffix(".pdb")+".log"):
            if os.path.exists(leftover):
                os.remove(leftover)
    ## put back any ACE / NME caps that pdb2pqr dropped
    chargedDf = pdbUtils.pdb2df(protPqr)
    restoredDf = restore_terminal_caps(pdbUtils.pdb2df(pdbFile), chargedDf)
    if restoredDf is not chargedDf:
        pdbUtils.df2pdb(restoredDf, protPqr)
    return protPqr


def mark_disulphides(pdbDf: pd.DataFrame) -> pd.DataFrame:
    """Renames disulphide-bonded cysteines (SG-SG within DISULPHIDE_SG_CUTOFF) to CYX."""
    ## disulphide-bonded cysteines are CYX: never titrate them, pdb2pqr would rename them CYX anyway
    sgDf = pdbDf[pdbDf["RES_NAME"].isin(["CYS", "CYM", "CYX"]) & (pdbDf["ATOM_NAME"] == "SG")]
    if len(sgDf) < 2:
        return pdbDf
    sgCoords = sgDf[["X", "Y", "Z"]].astype(float).values
    distances = np.linalg.norm(sgCoords[:, np.newaxis, :] - sgCoords[np.newaxis, :, :], axis=-1)
    np.fill_diagonal(distances, np.inf)
    bondedResidues = {(chainId, resId) for (chainId, resId), isBonded in
                      zip(zip(sgDf["CHAIN_ID"], sgDf["RES_ID"]), (distances < DISULPHIDE_SG_CUTOFF).any(axis=1))
                      if isBonded}
    for chainId, resId in bondedResidues:
        pdbDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == resId), "RES_NAME"] = "CYX"
    return pdbDf


def build_residue_order(pdbDf: pd.DataFrame):
    """Returns a copy of pdbDf with residues renumbered 1..N in file order, and the (chain, original id, name) order."""
    orderedResidues = []
    seenResidues = set()
    for _, atom in pdbDf.iterrows():
        residueKey = (atom["CHAIN_ID"], atom["RES_ID"])
        if residueKey in seenResidues:
            continue
        seenResidues.add(residueKey)
        orderedResidues.append((atom["CHAIN_ID"], int(atom["RES_ID"]), atom["RES_NAME"]))

    renumberedDf = pdbDf.copy()
    for newResidueId, (chainId, originalResidueId, _) in enumerate(orderedResidues, start=1):
        renumberedDf.loc[
            (renumberedDf["CHAIN_ID"] == chainId) & (renumberedDf["RES_ID"] == originalResidueId),
            "RES_ID"
        ] = newResidueId
    return renumberedDf, orderedResidues


def build_chain_termini(seqChains: list):
    """Returns the sequence indices of the first and of the last residue of each chain."""
    firstResidueByChain = {}
    lastResidueByChain = {}
    for residueIndex, chainId in enumerate(seqChains):
        firstResidueByChain.setdefault(chainId, residueIndex)
        lastResidueByChain[chainId] = residueIndex
    return set(firstResidueByChain.values()), set(lastResidueByChain.values())


def get_protein_charge(seqResidues:list, seqChains: list):
    """Returns the total charge and per-residue charges of Seq, including uncapped chain termini."""
    resNumber= len(seqResidues)
    resCharge=np.zeros((resNumber))
    posResCodes= "LYS", "ARG", "HIP"
    negResCodes= "ASP", "GLU", "CYM"
    ## gets charge for each residue in the sequence
    for res in range(resNumber):
        if seqResidues[res] in posResCodes:
            resCharge[res] = 1.0
        elif seqResidues[res] in negResCodes:
            resCharge[res] = -1.0
        else:
            resCharge[res] = 0.0


    ## Checks capping groups on each chain rather than only the full complex
    chainStarts, chainEnds = build_chain_termini(seqChains)
    for chainStart in chainStarts:
        if seqResidues[chainStart] not in N_TERMINAL_CAPS:
            resCharge[chainStart] = resCharge[chainStart] +1
    for chainEnd in chainEnds:
        if seqResidues[chainEnd] not in C_TERMINAL_CAPS:
            resCharge[chainEnd] = resCharge[chainEnd] -1
    totalCharge=int(sum(resCharge))
    return totalCharge, resCharge


def get_titrate_sites(pdbDf: pd.DataFrame):
    """Returns one site atom per titratable residue: its CA, or the OXT / NME atom of a C-terminus."""
    ## gets the alpha carbon for each titratable site
    titrateSites= pd.DataFrame(pdbDf.iloc[0:0])
    titratableResidues= "LYS", "LYN", "HIS", "HIE", "HID", "HIP", "ASP", "GLU", "ASH", "GLH", "ARG", "CYS", "CYM"
    for atomNumber, atom in pdbDf.iterrows():
        if  atom["ATOM_NAME"] == "CA":
            if atom["RES_NAME"] in titratableResidues:
                titrateSites= titrateSites._append(atom.copy(), ignore_index=True)
        elif atom["ATOM_NAME"] == "OXT" or atom["RES_NAME"] == "NME":
            titrateSites= titrateSites._append(atom.copy(), ignore_index=True)
    ## one site per residue: a titratable C-terminal residue would otherwise get a CA site and an
    ## OXT site (and NME one per atom), which can end up with conflicting residue names
    titrateSites = titrateSites.drop_duplicates(subset=["RES_ID"], keep="first").reset_index(drop=True)
    return titrateSites


def add_charge(titrateSites: pd.DataFrame, currentCharge: int, targetCharge: int, resCharge, seqResidues: list):
    """
    Protonates (or deprotonates) randomly chosen titratable sites, one per unit of charge needed,
    until targetCharge is reached or no site is left to change. Updates titrateSites, resCharge and Seq in place.
    """
    ## finds the number of additional charges needed
    chargeToAdd= int(targetCharge-currentCharge)
    ## positive mode protonates deprotonated sites, negative mode deprotonates protonated sites
    ## (adding / removing terminal capping groups here was tried and is disabled)
    if chargeToAdd >= 1:
        siteCodes, newStates = DEPROT_RES_CODES, PROTONATED_STATES
    else:
        siteCodes, newStates = PROT_RES_CODES, DEPROTONATED_STATES

    ## Adds random charges to the protein
    for addedCharge in range(abs(chargeToAdd)):
        sitesToChange=[]
        for siteIndex, site in titrateSites.iterrows():
            if site.loc["RES_NAME"] in siteCodes:
                sitesToChange.append(site.copy())

        if not sitesToChange:
            break

        ## picks a random site to (de)protonate
        targetSite=_CHARGER_RNG.choice(sitesToChange).copy()
        newResName, newResCharge = newStates[targetSite.loc["RES_NAME"]]
        titrateSites.loc[targetSite.name, "RES_NAME"] = newResName
        resCharge[targetSite["RES_ID"]-1] = newResCharge
        seqResidues[targetSite["RES_ID"]-1] = newResName
    return titrateSites, seqResidues


def update_residues(pdbDf, seqResidues):
    """Renames amino-acid residues to match Seq, drops their hydrogens and renumbers residues 1..N."""
    ## gets amino acid residue names from the list initiator
    aminoAcidResidues = drListInitiator.get_amino_acid_residue_names()
    for atomNumber, atom in pdbDf.iterrows():

        ## Changes RES_ID to the same as the sequence and removes any hydrogens
        if atom["RES_NAME"] in aminoAcidResidues and atom["RES_ID"] <= len(seqResidues):
            if atom["RES_NAME"] != seqResidues[atom["RES_ID"]-1]:
                pdbDf.loc[atomNumber, "RES_NAME"] = seqResidues[atom["RES_ID"]-1]
            ## hydrogens only (H..., or digit then H): don't drop ARG NH1/NH2, TYR OH, TRP CH2 etc.
            if str(atom["ATOM_NAME"]).lstrip("0123456789").startswith("H"):
                pdbDf= pdbDf[pdbDf.index!= atomNumber]

    pdbDf= pdbDf.sort_index().reset_index(drop=True)
    outDf= pdbDf.copy()
    uniqueResidues = []
    seenResidues = set()
    for index, row in pdbDf.iterrows():
        resTuple = (row["CHAIN_ID"], row["RES_ID"])
        if resTuple not in seenResidues:
            uniqueResidues.append(resTuple)
            seenResidues.add(resTuple)

    newResIdCounter = 0
    for chainId, originalResId in uniqueResidues:
        newResIdCounter += 1
        outDf.loc[(pdbDf["CHAIN_ID"] == chainId) & (pdbDf["RES_ID"] == originalResId), "RES_ID"] = newResIdCounter
    pdbDf= outDf.copy()
    return pdbDf, seqResidues


def calculate_coulomb_energy(resCharge, titrateSites):
    """Returns the total pairwise Coulomb energy of the titratable sites and each site's share of it."""
    coulombMatrix= np.zeros((len(titrateSites), len(titrateSites)))
    for siteIndexI, siteI in titrateSites.iterrows():
        resI= int(siteI["RES_ID"])-1
        chargeI= resCharge[resI]
        coordsI= float(siteI["X"]), float(siteI["Y"]), float(siteI["Z"])
        for siteIndexJ, siteJ in titrateSites.iterrows():
            if siteIndexI > siteIndexJ and siteIndexI != siteIndexJ:
                resJ= int(siteJ["RES_ID"])-1
                chargeJ= resCharge[resJ]
                coordsJ= float(siteJ["X"]), float(siteJ["Y"]), float(siteJ["Z"])
                vectorIJ= [coordsI[0]-coordsJ[0], coordsI[1]-coordsJ[1], coordsI[2]-coordsJ[2]]
                distIJ= math.sqrt(vectorIJ[0]*vectorIJ[0]+vectorIJ[1]*vectorIJ[1]+vectorIJ[2]*vectorIJ[2])
                coulombMatrix[siteIndexI, siteIndexJ]= (chargeI*chargeJ)*138.9/(distIJ/10)
    siteEnergies= np.zeros((len(titrateSites)))
    for siteIndex, site in titrateSites.iterrows():
        for i in range(len(titrateSites)):
            if i == siteIndex:
                for j in range(len(titrateSites)):
                    siteEnergies[siteIndex] = siteEnergies[siteIndex]+ coulombMatrix[i,j]
            else:
                for j in range(len(titrateSites)):
                    if j== siteIndex:
                        siteEnergies[siteIndex] = siteEnergies[siteIndex]+ coulombMatrix[i,j]

    totalCoulombInt= np.sum(coulombMatrix)
    return totalCoulombInt, siteEnergies


def calculate_proton_affinity_energy(titrateSites, seqChains: list):
    """Returns the total proton affinity energy of the protonated sites and each site's contribution."""
    paAffinities= 886.6, 918.0, 1002.0, 1452.7, 1453.5, 952.7, 1450.0 #N-term, LYS, ARG, ASP, GLU, HIS, C-term
    paEnergy= 0
    sitePa= np.zeros(len(titrateSites))
    chainStarts, chainEnds = build_chain_termini(seqChains)
    i=0
    for siteIndex, site in titrateSites.iterrows():
        siteResidueIndex = int(site["RES_ID"]) - 1
        if siteResidueIndex in chainStarts and site["RES_NAME"] != "ACE":
            paEnergy -= paAffinities[0]
            sitePa[i]= -paAffinities[0]
        elif site["RES_NAME"] == "LYS":
           paEnergy -= paAffinities[1]
           sitePa[i]= -paAffinities[1]
        elif site["RES_NAME"] == "ARG":
           paEnergy -= paAffinities[2]
           sitePa[i]= -paAffinities[2]
        elif site["RES_NAME"] == "ASH":
           paEnergy -= paAffinities[3]
           sitePa[i]= -paAffinities[3]
        elif site["RES_NAME"] == "GLH":
           paEnergy -= paAffinities[4]
           sitePa[i]= -paAffinities[4]
        elif site["RES_NAME"] == "HIP":
            paEnergy -= paAffinities[5]
            sitePa[i]= -paAffinities[5]
        elif siteResidueIndex in chainEnds and site["RES_NAME"] == "NME":
            paEnergy -= paAffinities[6]
            sitePa[i]= -paAffinities[6]
        i += 1
    return paEnergy, sitePa


def move_charge(titrateSites, siteCoulomb, oldResCharge, initialEnergy, seqChains: list):
    """
    Swaps the protonation state of the site with the highest Coulomb energy with that of a nearby
    site, if that lowers the energy. Returns the (possibly unchanged) sites and residue charges.
    """
    indexArr=np.where(siteCoulomb == siteCoulomb.max())
    index= indexArr[0]
    oldSite= titrateSites.iloc[(index)].copy()
    protState, charge, dCharge, changedRes = describe_moving_site(str(oldSite.iloc[0]["RES_NAME"]))

    ## find all sites within 15 angstroms that can exchange protons with the old site
    candidateSites = find_exchange_candidates(titrateSites, oldSite, protState)
    if candidateSites.empty:
        return titrateSites, oldResCharge
    ## finds the most optimal site to move to

    ## Initialises the initial energy and sites
    initialRes= np.copy(oldResCharge)
    ## shift by the side-chain change only, so a terminal residue keeps its terminal +1 / -1
    initialRes[int(oldSite.iloc[0]["RES_ID"])-1] += dCharge - charge
    initialSites= titrateSites.copy()
    initialSites.loc[int(index[0]), "RES_NAME"] = changedRes
    return pick_best_exchange(titrateSites, candidateSites, oldResCharge, initialEnergy,
                              initialRes, initialSites, seqChains)


def describe_moving_site(oldResName: str):
    """
    For the residue name of the site move_charge moves a proton from, returns its protonation state
    (PROT / DEPROT / NEUTRAL), its side-chain charge, its side-chain charge after the swap
    (0 when it is currently charged) and its residue name after the swap (None if it cannot swap).
    """
    protState= "NEUTRAL"
    ## find if the old site is positive, negative or neutral and what the new charge will be
    if oldResName in PROT_RES_CODES:
        protState= "PROT"
    elif oldResName in DEPROT_RES_CODES:
        protState= "DEPROT"
    if oldResName in ("LYS", "HIP"):
        charge = 1
        dCharge= 0
    elif oldResName in ("ASP", "GLU", "CYM"):
        charge = -1
        dCharge= 0
    else:
        charge = 0
        if oldResName in ("ASH", "GLH", "CYS"):
            dCharge= -1
        elif oldResName in ("LYN", "HIS", "HID", "HIE"):
            dCharge= 1
        else:
            dCharge= 0
    ##find the new residue name
    changedRes = SWAPPED_STATES.get(oldResName)
    return protState, charge, dCharge, changedRes


def find_exchange_candidates(titrateSites: pd.DataFrame, oldSite: pd.DataFrame, protState: str) -> pd.DataFrame:
    """Returns the other sites within 15 angstroms of oldSite in the opposite protonation state."""
    candidateSites = pd.DataFrame(columns=titrateSites.columns)
    oldCoords= [oldSite.iloc[0]["X"], oldSite.iloc[0]["Y"], oldSite.iloc[0]["Z"]]
    for siteIndex, site in titrateSites.iterrows():
        if site.loc["RES_ID"] != oldSite.iloc[0]["RES_ID"]:
            siteCoords= [site.loc["X"], site.loc["Y"], site.loc["Z"]]
            siteDistance= math.sqrt((float(siteCoords[0])-float(oldCoords[0]))**2+(float(siteCoords[1])-float(oldCoords[1]))**2+ ((float(siteCoords[2]))-float(oldCoords[2]))**2)
            if siteDistance <= 15.0:
                if protState == "PROT":
                    if site.loc["RES_NAME"] in DEPROT_RES_CODES:
                        candidateSites= candidateSites._append(site, ignore_index=True)
                elif protState == "DEPROT":
                    if site.loc["RES_NAME"] in PROT_RES_CODES:
                        candidateSites= candidateSites._append(site, ignore_index=True)
    return candidateSites


def pick_best_exchange(titrateSites, candidateSites, oldResCharge, initialEnergy,
                       initialRes, initialSites, seqChains: list):
    """
    Tries swapping the protonation state of each candidate site (on top of the moved site's swap)
    and returns the sites and residue charges with the lowest energy, if any is below initialEnergy.
    """
    optEnergy= initialEnergy
    optSites= titrateSites.copy()
    optResCharge= np.copy(oldResCharge)
    ## Finds most optimal site to exchange with
    testResCharge= np.copy(initialRes)
    testSites= initialSites.copy()
    for candidateSiteIndex, sites in candidateSites.iterrows():
        ## finds the index of the residue in the charge array and the index of the site in the titratable sites dataframe
        resIndex= int(sites.loc["RES_ID"])-1
        for i, testSite in titrateSites.iterrows():
            if testSite.loc["RES_ID"]== sites.loc["RES_ID"]:
                siteIndex= i
        ## Changes the residue name and updates the charge array for testing
        if sites.loc["RES_NAME"] in SWAP_CHARGE_CHANGES:
            testSites.loc[siteIndex, "RES_NAME"] = SWAPPED_STATES[sites.loc["RES_NAME"]]
            testResCharge[resIndex] += SWAP_CHARGE_CHANGES[sites.loc["RES_NAME"]]
        testCoulombEnergy, testSiteCoulomb= calculate_coulomb_energy(testResCharge, testSites)
        testPaEnergy, testSitePaEnergy= calculate_proton_affinity_energy(testSites, seqChains)
        totalEnergy= testCoulombEnergy+ testPaEnergy
        if float(totalEnergy) < float(optEnergy):
            optEnergy= totalEnergy
            optSites= testSites.copy()
            optResCharge= np.copy(testResCharge)
        np.copyto(testResCharge, initialRes)
        testSites= initialSites.copy()
    newTitrateSites= optSites.copy()
    newResSites= np.copy(optResCharge)
    return newTitrateSites, newResSites


def strip_hydrogens(pdbDf: pd.DataFrame) -> pd.DataFrame:
    ## hydrogen atom names start with H (or a digit then H, e.g. 1HB)
    ## NB: don't match H anywhere in the name - that removes TYR OH, ARG NH1/NH2, TRP CH2 etc.
    isHydrogen = pdbDf["ATOM_NAME"].str.lstrip("0123456789").str.startswith("H")
    return pdbDf[~isHydrogen]


def simple_charger( pdbFile: str, targetCharge: int | None, chargeDetails: dict | None = None):
    """
    Finds protonation states giving targetCharge (protein only) using pdb2pqr/propka.
    targetCharge None keeps pdb2pqr's default protonation states.
    Charges are counted from residue names (get_tleap_charge), not from the PQR atom charges,
    because the output is a hydrogen-free PDB and TLeap rebuilds protonation from names alone.
    1. Bisects pH until the charge is either hit, or bracketed between two pH values
    2. If bracketed (e.g. symmetric chains titrate together, so charge jumps in steps),
       takes the residues that change state across the bracket and flips just enough
       of them to hit targetCharge exactly
    Returns a hydrogen-free PDB whose residue names (ASH, GLH, LYN, HIP, CYM...) encode the charge
    """
    print(f"\n-->    Using the Simple charge method to get to {targetCharge} charge")
    requestedCharge = targetCharge
    flippedResidues = []

    strippedPdb= pdbFile.removesuffix("_RENAMED.pdb")+"stripped.pdb"
    capSourceDf = strip_hydrogens(pdbUtils.pdb2df(pdbFile))
    pdbUtils.df2pdb(capSourceDf, strippedPdb)
    chargedPDB=pdbFile.removesuffix(".pdb")+f"_{targetCharge}.pdb"

    def cleanup_outputs(outputPqr: str):
        if os.path.exists(outputPqr):
            os.remove(outputPqr)
        outputLog = outputPqr.removesuffix(".pqr") + ".log"
        if os.path.exists(outputLog):
            os.remove(outputLog)

    def run_pdb2pqr(pH: float | None):
        ## returns (hydrogen-free df, total charge, per-residue charges)
        if pH is None:
            outputPqr = pdbFile.removesuffix("_RENAMED.pdb")+"_initial.pqr"
            commandArgs = ["pdb2pqr", "--ffout", "AMBER", "--keep-chain", strippedPdb, outputPqr]
        else:
            outputPqr = pdbFile.removesuffix(".pdb")+f"_{pH:.4f}.pqr"
            commandArgs = ["pdb2pqr", "--ffout", "AMBER",
                       "--titration-state-method", "propka",
                       "--keep-chain",
                       "--with-ph", str(float(pH)),
                       strippedPdb, outputPqr]
        try:
            subprocess.run(commandArgs, capture_output=True, check=True, text=True, env=os.environ)
            outputDf = strip_hydrogens(pdbUtils.pdb2df(outputPqr))
            ## put back any ACE / NME caps pdb2pqr dropped, so the charge is counted for the capped protein
            outputDf = restore_terminal_caps(capSourceDf, outputDf)
        except Exception as errorMessage:
            cleanup_outputs(outputPqr)
            raise RuntimeError(f"pdb2pqr failed while charging {pdbFile} at pH {pH}: {errorMessage}")
        cleanup_outputs(outputPqr)
        ## count only what the residue names encode: propka can also deprotonate TYR or neutralise a
        ## terminus, which the PQR charges include but TLeap never builds
        return outputDf, get_tleap_charge(outputDf), get_residue_name_charges(outputDf)

    def write_output(outputDf: pd.DataFrame, pH):
        print(f"-->    Protein charge set to {targetCharge} (pH {pH})")
        pdbUtils.df2pdb(outputDf, chargedPDB)
        check_final_charge(chargedPDB, targetCharge)
        fill_charge_details(chargeDetails, "simple", requestedCharge, chargedPDB, pH, flippedResidues)
        return chargedPDB

    ## initial pdb2pqr (default protonation states)
    initialDf, initialCharge, _ = run_pdb2pqr(None)
    if targetCharge is None:
        targetCharge = initialCharge
        chargedPDB=pdbFile.removesuffix(".pdb")+f"_{targetCharge}.pdb"
    if initialCharge == targetCharge:
        return write_output(initialDf, "default")

    ## charge decreases as pH increases - check the target is reachable at all
    lowPh, highPh = 0.0, 14.0
    lowDf, lowCharge, lowResCharges = run_pdb2pqr(lowPh)
    highDf, highCharge, highResCharges = run_pdb2pqr(highPh)
    if not highCharge <= targetCharge <= lowCharge:
        raise RuntimeError(
            f"Target charge {targetCharge} for {pdbFile} is outside the range reachable "
            f"by protonation ({highCharge} at pH {highPh} to {lowCharge} at pH {lowPh})"
        )
    if lowCharge == targetCharge:
        return write_output(lowDf, lowPh)
    if highCharge == targetCharge:
        return write_output(highDf, highPh)

    ## bisect pH, keeping lowCharge > targetCharge > highCharge
    while highPh - lowPh > 0.001:
        midPh = 0.5 * (lowPh + highPh)
        midDf, midCharge, midResCharges = run_pdb2pqr(midPh)
        if midCharge == targetCharge:
            return write_output(midDf, round(midPh, 3))
        if midCharge > targetCharge:
            lowPh, lowDf, lowCharge, lowResCharges = midPh, midDf, midCharge, midResCharges
        else:
            highPh, highDf, highCharge, highResCharges = midPh, midDf, midCharge, midResCharges

    ## charge jumps straight over the target - start from the low pH states and
    ## deprotonate residues that change between the two pH values until target is hit
    lowResNames = lowDf.groupby(["CHAIN_ID", "RES_ID"])["RES_NAME"].first()
    highResNames = highDf.groupby(["CHAIN_ID", "RES_ID"])["RES_NAME"].first()
    candidates = []
    for resKey, lowName in lowResNames.items():
        highName = highResNames.get(resKey)
        if highName is None or highName == lowName:
            continue
        deltaCharge = highResCharges.get(resKey, 0) - lowResCharges.get(resKey, 0)
        if deltaCharge < 0:
            candidates.append((resKey, highName, deltaCharge))
    ## spread flips evenly over chains, so identical chains end up as similar as possible
    candidates.sort(key=lambda c: (c[0][1], c[0][0]))
    perChain = {}
    for candidate in candidates:
        perChain.setdefault(candidate[0][0], []).append(candidate)
    roundRobin = [c for group in zip(*perChain.values()) for c in group] if perChain else []
    roundRobin += [c for c in candidates if c not in roundRobin]

    outputDf = lowDf.copy()
    currentCharge = lowCharge
    for (chainId, resId), highName, deltaCharge in roundRobin:
        if currentCharge + deltaCharge < targetCharge:
            continue
        resMask = (outputDf["CHAIN_ID"] == chainId) & (outputDf["RES_ID"] == resId)
        outputDf.loc[resMask, "RES_NAME"] = highName
        currentCharge += deltaCharge
        print(f"-->    Setting {chainId}:{resId} to {highName} to reach target charge")
        flippedResidues.append(f"{chainId}:{highName}{resId}")
        if currentCharge == targetCharge:
            return write_output(outputDf, f"{lowPh:.3f}-{highPh:.3f}")

    raise RuntimeError(
        f"Unable to reach target charge {targetCharge} for {pdbFile}; "
        f"charge goes from {lowCharge} at pH {lowPh:.3f} to {highCharge} at pH {highPh:.3f}"
    )
