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
## DynamicCharger's random starting protonation uses its own generator, reseeded on every call,
## so the same input always gives the same protonation states (and other code's use of random is unaffected)
DYNAMIC_CHARGER_SEED: int = 0
_chargerRng = random.Random(DYNAMIC_CHARGER_SEED)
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


def check_final_charge(pdbFile: str, TargetCharge: int) -> None:
    """Raise if the residue names in pdbFile will not give TargetCharge once built by TLeap."""
    finalCharge = get_tleap_charge(pdbUtils.pdb2df(pdbFile))
    if finalCharge != TargetCharge:
        raise RuntimeError(
            f"Charging {pdbFile} gave a charge of {finalCharge} (as TLeap will build it), "
            f"not the target charge of {TargetCharge}"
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
    titratable = ["LYS", "LYN", "ARG", "HIP", "HID", "HIE", "HIS", "ASP", "ASH", "GLU", "GLH", "CYS", "CYM", "CYX"]
    counts = residueNames.value_counts()
    chargeDetails.update({
        "method": method,
        "targetCharge": requestedCharge,
        "finalCharge": get_tleap_charge(outDf),
        "pH": pH,
        "flippedResidues": flippedResidues or [],
        "residueStates": {name: int(counts[name]) for name in titratable if name in counts},
    })


## titratable residue names DynamicCharger can (de)protonate
PROT_RES_CODES: tuple = ("LYS", "HIP", "ASH", "GLH", "CYS")
DEPROT_RES_CODES: tuple = ("ASP", "GLU", "LYN", "HID", "HIS", "HIE", "CYM")
## AddCharge: new residue name and residue charge when a site gains / loses a proton
PROTONATED_STATES: dict = {"LYN": ("LYS", 1.0), "HID": ("HIP", 1.0), "HIS": ("HIP", 1.0), "HIE": ("HIP", 1.0),
                           "ASP": ("ASH", 0), "GLU": ("GLH", 0), "CYM": ("CYS", 0)}
DEPROTONATED_STATES: dict = {"LYS": ("LYN", 0), "HIP": ("HIS", 0), "ASH": ("ASP", -1),
                             "GLH": ("GLU", -1), "CYS": ("CYM", -1)}
## MoveCharge: residue name a site flips to when it swaps protonation state
SWAPPED_STATES: dict = {"LYS": "LYN", "LYN": "LYS", "HIS": "HIP", "HID": "HIP", "HIE": "HIP", "HIP": "HIS",
                        "GLH": "GLU", "GLU": "GLH", "ASP": "ASH", "ASH": "ASP", "CYM": "CYS", "CYS": "CYM"}
## MoveCharge: change in charge of a candidate site when it swaps protonation state
SWAP_CHARGE_CHANGES: dict = {"LYS": -1.0, "LYN": 1.0, "HIP": -1.0, "HIS": 1.0, "HID": 1.0, "HIE": 1.0,
                             "GLU": 1.0, "GLH": -1.0, "ASP": 1.0, "ASH": -1.0, "CYM": 1.0, "CYS": -1.0}


def DynamicCharger (PDBfile: str, TargetCharge: int | None, chargeDetails: dict | None = None):
    """
    TargetCharge None keeps the protein's current charge (protonation states are still optimised).
    If chargeDetails is given, it is filled with what was decided (see fill_charge_details).
    """
    requestedCharge = TargetCharge
    print("\n-->    Adding charges to protein to reach target charge of: ", TargetCharge)
    _chargerRng.seed(DYNAMIC_CHARGER_SEED)

    pdbDf, NewpdbDf, Seq, SeqChains = load_charger_inputs(PDBfile)
    ## Get protein Charge and titratable sites
    TotalCharge, ResCharge= GetProteinCharge(Seq, SeqChains)
    if TargetCharge is None:
        TargetCharge= TotalCharge
    TitrateSites= GetTitrateSites(pdbDf)

    ## if the charge of the pdb is not the same as the target charge
    if TargetCharge != TotalCharge:
        TitrateSites, Seq =AddCharge(TitrateSites, TotalCharge, TargetCharge, ResCharge, Seq)
        NewpdbDf, Seq= UpdateResidues(NewpdbDf, Seq)
        TotalCharge, ResCharge= GetProteinCharge(Seq, SeqChains)

    ## optimise proton location to reduce total energy
    TitrateSites = optimise_proton_locations(TitrateSites, ResCharge, SeqChains)

    ## updates the residues in the pdbDf
    for IndexSite, Site in TitrateSites.iterrows():
        ResNumber= int(Site.loc["RES_ID"])-1
        Seq[ResNumber] = Site.loc["RES_NAME"]
    NewpdbDf, Seq= UpdateResidues(NewpdbDf, Seq)

    protPqr = run_pdb2pqr_on_charged(PDBfile, NewpdbDf, TargetCharge)
    ## pdb2pqr can rename residues (e.g. CYS -> CYX), so check what TLeap will actually build
    check_final_charge(protPqr, TargetCharge)
    fill_charge_details(chargeDetails, "dynamic", requestedCharge, protPqr)
    chargedPdbfile= protPqr
    return chargedPdbfile


def load_charger_inputs(PDBfile: str):
    """
    Reads PDBfile for DynamicCharger: marks disulphides, renumbers residues sequentially and
    returns the renumbered DataFrame, a copy of it to edit, and the residue names and chain ids in order.
    """
    pdbDf = pdbUtils.pdb2df(PDBfile)
    pdbDf = MarkDisulphides(pdbDf)
    pdbDf, ResidueOrder = BuildResidueOrder(pdbDf)
    NewpdbDf= pdbDf.copy()

    ## Get protein Sequence
    Seq=[]
    SeqChains=[]
    for ChainId, _, ResidueName in ResidueOrder:
        Seq.append(ResidueName)
        SeqChains.append(ChainId)
    return pdbDf, NewpdbDf, Seq, SeqChains


def optimise_proton_locations(TitrateSites: pd.DataFrame, ResCharge, SeqChains: list) -> pd.DataFrame:
    """Runs 10 rounds of MoveCharge, keeping each move that lowers the Coulomb + proton affinity energy."""
    ## Get the Coulombic and proton affinity energy for the current sequence
    CoulombEnergy, SiteCoulomb= CoulombCalc(ResCharge, TitrateSites)
    PAEnergy, sitePAEnergy= PACalc(TitrateSites, SeqChains)
    TotalEnergy= CoulombEnergy+ PAEnergy

    OptEnergy= TotalEnergy
    TestTotalEnergy= TotalEnergy
    TestResCharge= np.copy(ResCharge)
    TestSiteCoulomb= np.copy(SiteCoulomb)
    TestTitrateSites= TitrateSites.copy()

    for I in range(10):
        TestTitrateSites, TestResCharge= MoveCharge(TestTitrateSites, TestSiteCoulomb, TestResCharge, TestTotalEnergy, SeqChains)
        TestCoulombEnergy, TestSiteCoulomb= CoulombCalc(TestResCharge, TestTitrateSites)
        TestPAEnergy, TestsitePAEnergy= PACalc(TestTitrateSites, SeqChains)
        TestTotalEnergy= TestCoulombEnergy+ TestPAEnergy
        if TestTotalEnergy < OptEnergy:
            TitrateSites= TestTitrateSites.copy()
            OptEnergy= TestTotalEnergy
            SiteCoulomb= np.copy(TestSiteCoulomb)
            ResCharge= np.copy(TestResCharge)
        TestTitrateSites= TitrateSites.copy()
        TestResCharge= np.copy(ResCharge)
        TestTotalEnergy= OptEnergy
    return TitrateSites


def run_pdb2pqr_on_charged(PDBfile: str, NewpdbDf: pd.DataFrame, TargetCharge: int) -> str:
    """
    Writes the charged DataFrame and runs pdb2pqr to fix and clean it up, removing the
    intermediate PDB and the pdb2pqr log. Returns the path of the pdb2pqr output.
    """
    outPdbFile = PDBfile.removesuffix('.pdb') + '_Charged.pdb'
    pdbUtils.df2pdb(NewpdbDf, outPdbFile)
    protPqr= PDBfile.removesuffix(".pdb")+f"_{TargetCharge}.pdb"
    pdb2pqrCommand: str = ["pdb2pqr",
                         "--ffout", "AMBER",
                          "--keep-chain",
                             outPdbFile, protPqr]
    try:
        subprocess.run(pdb2pqrCommand, capture_output=True, check=True, text=True, env=os.environ)
    except subprocess.CalledProcessError as errorMessage:
        raise RuntimeError(f"pdb2pqr failed while charging {PDBfile}: {errorMessage.stderr or errorMessage.stdout}") from errorMessage
    finally:
        for leftover in (outPdbFile, protPqr.removesuffix(".pdb")+".log"):
            if os.path.exists(leftover):
                os.remove(leftover)
    ## put back any ACE / NME caps that pdb2pqr dropped
    chargedDf = pdbUtils.pdb2df(protPqr)
    restoredDf = restore_terminal_caps(pdbUtils.pdb2df(PDBfile), chargedDf)
    if restoredDf is not chargedDf:
        pdbUtils.df2pdb(restoredDf, protPqr)
    return protPqr


def MarkDisulphides(pdbDf: pd.DataFrame) -> pd.DataFrame:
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


def BuildResidueOrder(pdbDf: pd.DataFrame):
    """Returns a copy of pdbDf with residues renumbered 1..N in file order, and the (chain, original id, name) order."""
    residueOrder = []
    seenResidues = set()
    for _, atom in pdbDf.iterrows():
        residueKey = (atom["CHAIN_ID"], atom["RES_ID"])
        if residueKey in seenResidues:
            continue
        seenResidues.add(residueKey)
        residueOrder.append((atom["CHAIN_ID"], int(atom["RES_ID"]), atom["RES_NAME"]))

    renumberedDf = pdbDf.copy()
    for newResidueId, (chainId, originalResidueId, _) in enumerate(residueOrder, start=1):
        renumberedDf.loc[
            (renumberedDf["CHAIN_ID"] == chainId) & (renumberedDf["RES_ID"] == originalResidueId),
            "RES_ID"
        ] = newResidueId
    return renumberedDf, residueOrder


def BuildChainTermini(seqChains: list):
    """Returns the sequence indices of the first and of the last residue of each chain."""
    firstResidueByChain = {}
    lastResidueByChain = {}
    for residueIndex, chainId in enumerate(seqChains):
        firstResidueByChain.setdefault(chainId, residueIndex)
        lastResidueByChain[chainId] = residueIndex
    return set(firstResidueByChain.values()), set(lastResidueByChain.values())


def GetProteinCharge(Seq:list, SeqChains: list):
    """Returns the total charge and per-residue charges of Seq, including uncapped chain termini."""
    ResNumber= len(Seq)
    ResCharge=np.zeros((ResNumber))
    PosResCodes= "LYS", "ARG", "HIP"
    NegResCodes= "ASP", "GLU", "CYM"
    ## gets charge for each residue in the sequence
    for Res in range(ResNumber):
        if Seq[Res] in PosResCodes:
            ResCharge[Res] = 1.0
        elif Seq[Res] in NegResCodes:
            ResCharge[Res] = -1.0
        else:
            ResCharge[Res] = 0.0


    ## Checks capping groups on each chain rather than only the full complex
    ChainStarts, ChainEnds = BuildChainTermini(SeqChains)
    for ChainStart in ChainStarts:
        if Seq[ChainStart] not in N_TERMINAL_CAPS:
            ResCharge[ChainStart] = ResCharge[ChainStart] +1
    for ChainEnd in ChainEnds:
        if Seq[ChainEnd] not in C_TERMINAL_CAPS:
            ResCharge[ChainEnd] = ResCharge[ChainEnd] -1
    TotalCharge=int(sum(ResCharge))
    return TotalCharge, ResCharge


def GetTitrateSites(pdbDf: pd.DataFrame):
    """Returns one site atom per titratable residue: its CA, or the OXT / NME atom of a C-terminus."""
    ## gets the alpha carbon for each titratable site
    TitrateSites= pd.DataFrame(pdbDf.iloc[0:0])
    TitratableResidues= "LYS", "LYN", "HIS", "HIE", "HID", "HIP", "ASP", "GLU", "ASH", "GLH", "ARG", "CYS", "CYM"
    for AtmNumb, Atom in pdbDf.iterrows():
        if  Atom["ATOM_NAME"] == "CA":
            if Atom["RES_NAME"] in TitratableResidues:
                TitrateSites= TitrateSites._append(Atom.copy(), ignore_index=True)
        elif Atom["ATOM_NAME"] == "OXT" or Atom["RES_NAME"] == "NME":
            TitrateSites= TitrateSites._append(Atom.copy(), ignore_index=True)
    ## one site per residue: a titratable C-terminal residue would otherwise get a CA site and an
    ## OXT site (and NME one per atom), which can end up with conflicting residue names
    TitrateSites = TitrateSites.drop_duplicates(subset=["RES_ID"], keep="first").reset_index(drop=True)
    return TitrateSites


def AddCharge(TitrateSites: pd.DataFrame, CurrentCharge: int, TargetCharge: int, ResCharge, Seq: list):
    """
    Protonates (or deprotonates) randomly chosen titratable sites, one per unit of charge needed,
    until TargetCharge is reached or no site is left to change. Updates TitrateSites, ResCharge and Seq in place.
    """
    ## finds the number of additional charges needed
    ChargeToAdd= int(TargetCharge-CurrentCharge)
    ## positive mode protonates deprotonated sites, negative mode deprotonates protonated sites
    ## (adding / removing terminal capping groups here was tried and is disabled)
    if ChargeToAdd >= 1:
        SiteCodes, NewStates = DEPROT_RES_CODES, PROTONATED_STATES
    else:
        SiteCodes, NewStates = PROT_RES_CODES, DEPROTONATED_STATES

    ## Adds random charges to the protein
    for AddedCharge in range(abs(ChargeToAdd)):
        SitesToChange=[]
        for SiteIndex, Site in TitrateSites.iterrows():
            if Site.loc["RES_NAME"] in SiteCodes:
                SitesToChange.append(Site.copy())

        if not SitesToChange:
            break

        ## picks a random site to (de)protonate
        TargetSite=_chargerRng.choice(SitesToChange).copy()
        NewResName, NewResCharge = NewStates[TargetSite.loc["RES_NAME"]]
        TitrateSites.loc[TargetSite.name, "RES_NAME"] = NewResName
        ResCharge[TargetSite["RES_ID"]-1] = NewResCharge
        Seq[TargetSite["RES_ID"]-1] = NewResName
    return TitrateSites, Seq


def UpdateResidues(pdbDf, Seq):
    """Renames amino-acid residues to match Seq, drops their hydrogens and renumbers residues 1..N."""
    ## gets amino acid residue names from the list initiator
    amino_acid_residues = drListInitiator.get_amino_acid_residue_names()
    for AtmNumb, Atom in pdbDf.iterrows():

        ## Changes RES_ID to the same as the sequence and removes any hydrogens
        if Atom["RES_NAME"] in amino_acid_residues and Atom["RES_ID"] <= len(Seq):
            if Atom["RES_NAME"] != Seq[Atom["RES_ID"]-1]:
                pdbDf.loc[AtmNumb, "RES_NAME"] = Seq[Atom["RES_ID"]-1]
            ## hydrogens only (H..., or digit then H): don't drop ARG NH1/NH2, TYR OH, TRP CH2 etc.
            if str(Atom["ATOM_NAME"]).lstrip("0123456789").startswith("H"):
                pdbDf= pdbDf[pdbDf.index!= AtmNumb]

    pdbDf= pdbDf.sort_index().reset_index(drop=True)
    outDf= pdbDf.copy()
    uniqueResidues = []
    seen_residues = set()
    for index, row in pdbDf.iterrows():
        res_tuple = (row["CHAIN_ID"], row["RES_ID"])
        if res_tuple not in seen_residues:
            uniqueResidues.append(res_tuple)
            seen_residues.add(res_tuple)

    new_res_id_counter = 0
    for chain_id, original_res_id in uniqueResidues:
        new_res_id_counter += 1
        outDf.loc[(pdbDf["CHAIN_ID"] == chain_id) & (pdbDf["RES_ID"] == original_res_id), "RES_ID"] = new_res_id_counter
    pdbDf= outDf.copy()
    return pdbDf, Seq


def CoulombCalc(ResCharge, TitrateSites):
    """Returns the total pairwise Coulomb energy of the titratable sites and each site's share of it."""
    CoulombMatrix= np.zeros((len(TitrateSites), len(TitrateSites)))
    for SiteIndexI, SiteI in TitrateSites.iterrows():
        Ires= int(SiteI["RES_ID"])-1
        ChargeI= ResCharge[Ires]
        CoordsI= float(SiteI["X"]), float(SiteI["Y"]), float(SiteI["Z"])
        for SiteIndexJ, SiteJ in TitrateSites.iterrows():
            if SiteIndexI > SiteIndexJ and SiteIndexI != SiteIndexJ:
                Jres= int(SiteJ["RES_ID"])-1
                ChargeJ= ResCharge[Jres]
                CoordsJ= float(SiteJ["X"]), float(SiteJ["Y"]), float(SiteJ["Z"])
                VectorIJ= [CoordsI[0]-CoordsJ[0], CoordsI[1]-CoordsJ[1], CoordsI[2]-CoordsJ[2]]
                DistIJ= math.sqrt(VectorIJ[0]*VectorIJ[0]+VectorIJ[1]*VectorIJ[1]+VectorIJ[2]*VectorIJ[2])
                CoulombMatrix[SiteIndexI, SiteIndexJ]= (ChargeI*ChargeJ)*138.9/(DistIJ/10)
    SiteEnergies= np.zeros((len(TitrateSites)))
    for SiteIndex, Site in TitrateSites.iterrows():
        for I in range(len(TitrateSites)):
            if I == SiteIndex:
                for J in range(len(TitrateSites)):
                    SiteEnergies[SiteIndex] = SiteEnergies[SiteIndex]+ CoulombMatrix[I,J]
            else:
                for J in range(len(TitrateSites)):
                    if J== SiteIndex:
                        SiteEnergies[SiteIndex] = SiteEnergies[SiteIndex]+ CoulombMatrix[I,J]

    TotalCoulombInt= np.sum(CoulombMatrix)
    return TotalCoulombInt, SiteEnergies


def PACalc(TitrateSites, SeqChains: list):
    """Returns the total proton affinity energy of the protonated sites and each site's contribution."""
    PAAffinitites= 886.6, 918.0, 1002.0, 1452.7, 1453.5, 952.7, 1450.0 #N-term, LYS, ARG, ASP, GLU, HIS, C-term
    PAEnergy= 0
    SitePA= np.zeros(len(TitrateSites))
    ChainStarts, ChainEnds = BuildChainTermini(SeqChains)
    I=0
    for SiteIndex, Site in TitrateSites.iterrows():
        SiteResidueIndex = int(Site["RES_ID"]) - 1
        if SiteResidueIndex in ChainStarts and Site["RES_NAME"] != "ACE":
            PAEnergy -= PAAffinitites[0]
            SitePA[I]= -PAAffinitites[0]
        elif Site["RES_NAME"] == "LYS":
           PAEnergy -= PAAffinitites[1]
           SitePA[I]= -PAAffinitites[1]
        elif Site["RES_NAME"] == "ARG":
           PAEnergy -= PAAffinitites[2]
           SitePA[I]= -PAAffinitites[2]
        elif Site["RES_NAME"] == "ASH":
           PAEnergy -= PAAffinitites[3]
           SitePA[I]= -PAAffinitites[3]
        elif Site["RES_NAME"] == "GLH":
           PAEnergy -= PAAffinitites[4]
           SitePA[I]= -PAAffinitites[4]
        elif Site["RES_NAME"] == "HIP":
            PAEnergy -= PAAffinitites[5]
            SitePA[I]= -PAAffinitites[5]
        elif SiteResidueIndex in ChainEnds and Site["RES_NAME"] == "NME":
            PAEnergy -= PAAffinitites[6]
            SitePA[I]= -PAAffinitites[6]
        I += 1
    return PAEnergy, SitePA


def MoveCharge(TitrateSites, SiteCoulomb, OldResCharge, InitialEnergy, SeqChains: list):
    """
    Swaps the protonation state of the site with the highest Coulomb energy with that of a nearby
    site, if that lowers the energy. Returns the (possibly unchanged) sites and residue charges.
    """
    IndexArr=np.where(SiteCoulomb == SiteCoulomb.max())
    Index= IndexArr[0]
    OldSite= TitrateSites.iloc[(Index)].copy()
    protState, Charge, DCharge, ChangedRes = describe_moving_site(str(OldSite.iloc[0]["RES_NAME"]))

    ## find all sites within 15 angstroms that can exchange protons with the old site
    CandidateSites = find_exchange_candidates(TitrateSites, OldSite, protState)
    if CandidateSites.empty:
        return TitrateSites, OldResCharge
    ## finds the most optimal site to move to

    ## Initialises the initial energy and sites
    InitialRes= np.copy(OldResCharge)
    ## shift by the side-chain change only, so a terminal residue keeps its terminal +1 / -1
    InitialRes[int(OldSite.iloc[0]["RES_ID"])-1] += DCharge - Charge
    InitialSites= TitrateSites.copy()
    InitialSites.loc[int(Index[0]), "RES_NAME"] = ChangedRes
    return pick_best_exchange(TitrateSites, CandidateSites, OldResCharge, InitialEnergy,
                              InitialRes, InitialSites, SeqChains)


def describe_moving_site(OldResName: str):
    """
    For the residue name of the site MoveCharge moves a proton from, returns its protonation state
    (PROT / DEPROT / NEUTRAL), its side-chain charge, its side-chain charge after the swap
    (0 when it is currently charged) and its residue name after the swap (None if it cannot swap).
    """
    protState= "NEUTRAL"
    ## find if the old site is positive, negative or neutral and what the new charge will be
    if OldResName in PROT_RES_CODES:
        protState= "PROT"
    elif OldResName in DEPROT_RES_CODES:
        protState= "DEPROT"
    if OldResName in ("LYS", "HIP"):
        Charge = 1
        DCharge= 0
    elif OldResName in ("ASP", "GLU", "CYM"):
        Charge = -1
        DCharge= 0
    else:
        Charge = 0
        if OldResName in ("ASH", "GLH", "CYS"):
            DCharge= -1
        elif OldResName in ("LYN", "HIS", "HID", "HIE"):
            DCharge= 1
        else:
            DCharge= 0
    ##find the new residue name
    ChangedRes = SWAPPED_STATES.get(OldResName)
    return protState, Charge, DCharge, ChangedRes


def find_exchange_candidates(TitrateSites: pd.DataFrame, OldSite: pd.DataFrame, protState: str) -> pd.DataFrame:
    """Returns the other sites within 15 angstroms of OldSite in the opposite protonation state."""
    CandidateSites = pd.DataFrame(columns=TitrateSites.columns)
    OldCoords= [OldSite.iloc[0]["X"], OldSite.iloc[0]["Y"], OldSite.iloc[0]["Z"]]
    for SiteIndex, Site in TitrateSites.iterrows():
        if Site.loc["RES_ID"] != OldSite.iloc[0]["RES_ID"]:
            SiteCoords= [Site.loc["X"], Site.loc["Y"], Site.loc["Z"]]
            SiteDistance= math.sqrt((float(SiteCoords[0])-float(OldCoords[0]))**2+(float(SiteCoords[1])-float(OldCoords[1]))**2+ ((float(SiteCoords[2]))-float(OldCoords[2]))**2)
            if SiteDistance <= 15.0:
                if protState == "PROT":
                    if Site.loc["RES_NAME"] in DEPROT_RES_CODES:
                        CandidateSites= CandidateSites._append(Site, ignore_index=True)
                elif protState == "DEPROT":
                    if Site.loc["RES_NAME"] in PROT_RES_CODES:
                        CandidateSites= CandidateSites._append(Site, ignore_index=True)
    return CandidateSites


def pick_best_exchange(TitrateSites, CandidateSites, OldResCharge, InitialEnergy,
                       InitialRes, InitialSites, SeqChains: list):
    """
    Tries swapping the protonation state of each candidate site (on top of the moved site's swap)
    and returns the sites and residue charges with the lowest energy, if any is below InitialEnergy.
    """
    OptEnergy= InitialEnergy
    OptSites= TitrateSites.copy()
    OptResCharge= np.copy(OldResCharge)
    ## Finds most optimal site to exchange with
    TestRCharge= np.copy(InitialRes)
    TestSites= InitialSites.copy()
    for CandidaSiteIndex, Sites in CandidateSites.iterrows():
        ## finds the index of the residue in the charge array and the index of the site in the titratable sites dataframe
        ResIndex= int(Sites.loc["RES_ID"])-1
        for I, Tsite in TitrateSites.iterrows():
            if Tsite.loc["RES_ID"]== Sites.loc["RES_ID"]:
                SiteIndex= I
        ## Changes the residue name and updates the charge array for testing
        if Sites.loc["RES_NAME"] in SWAP_CHARGE_CHANGES:
            TestSites.loc[SiteIndex, "RES_NAME"] = SWAPPED_STATES[Sites.loc["RES_NAME"]]
            TestRCharge[ResIndex] += SWAP_CHARGE_CHANGES[Sites.loc["RES_NAME"]]
        TestCoulombEnergy, TestSiteCoulomb= CoulombCalc(TestRCharge, TestSites)
        TestPAEnergy, TestsitePAEnergy= PACalc(TestSites, SeqChains)
        TotalEnergy= TestCoulombEnergy+ TestPAEnergy
        if float(TotalEnergy) < float(OptEnergy):
            OptEnergy= TotalEnergy
            OptSites= TestSites.copy()
            OptResCharge= np.copy(TestRCharge)
        np.copyto(TestRCharge, InitialRes)
        TestSites= InitialSites.copy()
    NewTitrateSites= OptSites.copy()
    NewResSites= np.copy(OptResCharge)
    return NewTitrateSites, NewResSites


def strip_hydrogens(pdbDf: pd.DataFrame) -> pd.DataFrame:
    ## hydrogen atom names start with H (or a digit then H, e.g. 1HB)
    ## NB: don't match H anywhere in the name - that removes TYR OH, ARG NH1/NH2, TRP CH2 etc.
    isHydrogen = pdbDf["ATOM_NAME"].str.lstrip("0123456789").str.startswith("H")
    return pdbDf[~isHydrogen]


def SimpleCharger( PDBfile: str, TargetCharge: int | None, chargeDetails: dict | None = None):
    """
    Finds protonation states giving TargetCharge (protein only) using pdb2pqr/propka.
    TargetCharge None keeps pdb2pqr's default protonation states.
    Charges are counted from residue names (get_tleap_charge), not from the PQR atom charges,
    because the output is a hydrogen-free PDB and TLeap rebuilds protonation from names alone.
    1. Bisects pH until the charge is either hit, or bracketed between two pH values
    2. If bracketed (e.g. symmetric chains titrate together, so charge jumps in steps),
       takes the residues that change state across the bracket and flips just enough
       of them to hit TargetCharge exactly
    Returns a hydrogen-free PDB whose residue names (ASH, GLH, LYN, HIP, CYM...) encode the charge
    """
    print(f"\n-->    Using the Simple charge method to get to {TargetCharge} charge")
    requestedCharge = TargetCharge
    flippedResidues = []

    strippedPdb= PDBfile.removesuffix("_RENAMED.pdb")+"stripped.pdb"
    capSourceDf = strip_hydrogens(pdbUtils.pdb2df(PDBfile))
    pdbUtils.df2pdb(capSourceDf, strippedPdb)
    chargedPDB=PDBfile.removesuffix(".pdb")+f"_{TargetCharge}.pdb"

    def cleanup_outputs(outputPqr: str):
        if os.path.exists(outputPqr):
            os.remove(outputPqr)
        outputLog = outputPqr.removesuffix(".pqr") + ".log"
        if os.path.exists(outputLog):
            os.remove(outputLog)

    def run_pdb2pqr(pH: float | None):
        ## returns (hydrogen-free df, total charge, per-residue charges)
        if pH is None:
            outputPqr = PDBfile.removesuffix("_RENAMED.pdb")+"_initial.pqr"
            command = ["pdb2pqr", "--ffout", "AMBER", "--keep-chain", strippedPdb, outputPqr]
        else:
            outputPqr = PDBfile.removesuffix(".pdb")+f"_{pH:.4f}.pqr"
            command = ["pdb2pqr", "--ffout", "AMBER",
                       "--titration-state-method", "propka",
                       "--keep-chain",
                       "--with-ph", str(float(pH)),
                       strippedPdb, outputPqr]
        try:
            subprocess.run(command, capture_output=True, check=True, text=True, env=os.environ)
            outputDf = strip_hydrogens(pdbUtils.pdb2df(outputPqr))
            ## put back any ACE / NME caps pdb2pqr dropped, so the charge is counted for the capped protein
            outputDf = restore_terminal_caps(capSourceDf, outputDf)
        except Exception as errorMessage:
            cleanup_outputs(outputPqr)
            raise RuntimeError(f"pdb2pqr failed while charging {PDBfile} at pH {pH}: {errorMessage}")
        cleanup_outputs(outputPqr)
        ## count only what the residue names encode: propka can also deprotonate TYR or neutralise a
        ## terminus, which the PQR charges include but TLeap never builds
        return outputDf, get_tleap_charge(outputDf), get_residue_name_charges(outputDf)

    def write_output(outputDf: pd.DataFrame, pH):
        print(f"-->    Protein charge set to {TargetCharge} (pH {pH})")
        pdbUtils.df2pdb(outputDf, chargedPDB)
        check_final_charge(chargedPDB, TargetCharge)
        fill_charge_details(chargeDetails, "simple", requestedCharge, chargedPDB, pH, flippedResidues)
        return chargedPDB

    ## initial pdb2pqr (default protonation states)
    initialDf, initialCharge, _ = run_pdb2pqr(None)
    if TargetCharge is None:
        TargetCharge = initialCharge
        chargedPDB=PDBfile.removesuffix(".pdb")+f"_{TargetCharge}.pdb"
    if initialCharge == TargetCharge:
        return write_output(initialDf, "default")

    ## charge decreases as pH increases - check the target is reachable at all
    lowPh, highPh = 0.0, 14.0
    lowDf, lowCharge, lowResCharges = run_pdb2pqr(lowPh)
    highDf, highCharge, highResCharges = run_pdb2pqr(highPh)
    if not highCharge <= TargetCharge <= lowCharge:
        raise RuntimeError(
            f"Target charge {TargetCharge} for {PDBfile} is outside the range reachable "
            f"by protonation ({highCharge} at pH {highPh} to {lowCharge} at pH {lowPh})"
        )
    if lowCharge == TargetCharge:
        return write_output(lowDf, lowPh)
    if highCharge == TargetCharge:
        return write_output(highDf, highPh)

    ## bisect pH, keeping lowCharge > TargetCharge > highCharge
    while highPh - lowPh > 0.001:
        midPh = 0.5 * (lowPh + highPh)
        midDf, midCharge, midResCharges = run_pdb2pqr(midPh)
        if midCharge == TargetCharge:
            return write_output(midDf, round(midPh, 3))
        if midCharge > TargetCharge:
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
        if currentCharge + deltaCharge < TargetCharge:
            continue
        resMask = (outputDf["CHAIN_ID"] == chainId) & (outputDf["RES_ID"] == resId)
        outputDf.loc[resMask, "RES_NAME"] = highName
        currentCharge += deltaCharge
        print(f"-->    Setting {chainId}:{resId} to {highName} to reach target charge")
        flippedResidues.append(f"{chainId}:{highName}{resId}")
        if currentCharge == TargetCharge:
            return write_output(outputDf, f"{lowPh:.3f}-{highPh:.3f}")

    raise RuntimeError(
        f"Unable to reach target charge {TargetCharge} for {PDBfile}; "
        f"charge goes from {lowCharge} at pH {lowPh:.3f} to {highCharge} at pH {highPh:.3f}"
    )
