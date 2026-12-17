ACCEPTED_PROTEIN_FORCEFIELDS = ["a19SB", "a99SB", "a99SB-ILDN", "a99SB-disp"]
ACCEPTED_WATER_FORCEFIELDS = ["Tip3p", "Tip4p", "OPC"]

## leaprc file for each protein forcefield
PROTEIN_LEAPRC = {
    "a19SB": "leaprc.protein.ff19SB",
    "a99SB": "oldff/leaprc.ff99SB",
    "a99SB-ILDN": "oldff/leaprc.ff99SBildn",
    "a99SB-disp": "leaprc.protein.ff99SBdisp",
}

## water leaprc, the ion parameters matched to that water model, and the tleap solvent box unit
## (the box must be the one the water leaprc parameterises, e.g. TIP4PEWBOX for leaprc.water.tip4pew)
WATER_MODELS = {
    "Tip3p": {"water": "leaprc.water.tip3p",
              "ion1": "frcmod.ions1lm_126_tip3p",
              "ion2": "frcmod.ions234lm_126_tip3p",
              "box": "TIP3PBOX"},
    "Tip4p": {"water": "leaprc.water.tip4pew",
              "ion1": "frcmod.ions1lm_126_tip4pew",
              "ion2": "frcmod.ions234lm_126_tip4pew",
              "box": "TIP4PEWBOX"},
    ## frcmod.ionslm_126_opc holds both the monovalent and multivalent Li/Merz OPC ion parameters
    "OPC":   {"water": "leaprc.water.opc",
              "ion1": "frcmod.ionslm_126_opc",
              "ion2": "frcmod.ionslm_126_opc",
              "box": "OPCBOX"},
}

## a99SB-disp is parameterised with its own TIP4P-D water
A99SB_DISP_TIP4P = {"water": "leaprc.water.tip4pd-a99SBdisp",
                    "ion1": "frcmod.ions1lm_126_tip4pew",
                    "ion2": "frcmod.ions234lm_126_tip4pew",
                    "box": "TIP4PDBOX"}


def get_forcefield(protein: str, water: str ) -> dict:
    """
    Specify which force fields the simulation should use based on user input

    Args:
        protein: protein forcefield name, one of ACCEPTED_PROTEIN_FORCEFIELDS
        water: water model name, one of ACCEPTED_WATER_FORCEFIELDS
        (names are case-sensitive here; drConfigTriage normalises config values to these spellings)

    Returns:
        Dict {
            "protein": protein leaprc file
            "water": water leaprc file
            "ion1": monovalent ion frcmod file
            "ion2": multivalent ion frcmod file
            "box": tleap solvent box unit for this water model (e.g. TIP3PBOX)
        }

    Raises:
        ValueError: if Protein or Water is not one of the accepted names

    To add a forcefield, add it to PROTEIN_LEAPRC or WATER_MODELS and to the accepted lists
    (drConfigTriage.check_misc_info reads them).
    """
    if protein not in PROTEIN_LEAPRC:
        raise ValueError(f"Unknown protein forcefield '{protein}': accepted values are {ACCEPTED_PROTEIN_FORCEFIELDS}")
    if water not in WATER_MODELS:
        raise ValueError(f"Unknown water forcefield '{water}': accepted values are {ACCEPTED_WATER_FORCEFIELDS}")

    forcefieldDict = {"protein": PROTEIN_LEAPRC[protein]}
    if protein == "a99SB-disp" and water == "Tip4p":
        forcefieldDict.update(A99SB_DISP_TIP4P)
    else:
        forcefieldDict.update(WATER_MODELS[water])
    return forcefieldDict


