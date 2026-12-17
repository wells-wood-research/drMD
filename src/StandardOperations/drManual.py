## BASIC PYTHON LIBRARIES
from os import path as p
import yaml


## ERROR HANDLING ##


## standard operations: OperationName -> config file in this directory
## to add a custom standard operation, put its yaml file in this directory and add it here
STANDARD_OPERATIONS = {
    "Solvent_Equilibriation": "Solvent_Equilibriation.yaml",
    "Vacuum_Equilibriation": "Vacuum_Equilibriation.yaml",
    "Vacuum_Metadynamics": "Vacuum_Metadynamics.yaml",
    "Solvent_Metadynamics": "Solvent_Metadynamics.yaml",
}

def standardOperation(OperationName: str) -> dict:
    """
    adds an operation config file parameters to the batch config in drReferral if the operation name is the same as a standard operation.
    If a user wants to add custom standard operations, add the yaml file to this directory and an entry to STANDARD_OPERATIONS

    Args:
        OperationName: name of the standard operation
    Returns:
        Procedure: the standard operation's config, or None for ESI operations (configured by drESI)
    Raises:
        ValueError: if OperationName is not a standard operation
    """
    ##Checks operation name for a matching operation yaml file
    if OperationName in STANDARD_OPERATIONS:
        with open(p.join(p.dirname(p.abspath(__file__)), STANDARD_OPERATIONS[OperationName]), "r") as yamlFile:
            Procedure: dict = yaml.safe_load(yamlFile)
        return Procedure
    elif OperationName.find("ESI") != -1:
        return None
    else:
        raise ValueError(f"Operation '{OperationName}' has no simulationInfo and is not a standard operation. "
                         f"Give it simulationInfo, or use one of: {', '.join(STANDARD_OPERATIONS)} (or an ESI operation)")


def getSimulationType(Name: str) -> str:
    """
    adds simulation Type based on simulation name

    
    Args:
        Name (str): Name of the standard operation

    Raises:
        ValueError: if no type can be worked out from the name
    """
    if Name.find("Vacuum") != -1:
        Type = "Vacuum"
    elif Name.find("Solvent") != -1:
        Type = "Solution"
    elif Name.find("ESI") != -1:
         Type = "ESI"
    else:
        raise ValueError(f"Cannot work out the type of operation '{Name}' from its name: "
                         f"add 'type' (Solution, Vacuum, VacuumCM or ESI), or use one of: {', '.join(STANDARD_OPERATIONS)}")
    return Type
