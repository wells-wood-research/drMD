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

def standard_operation(operationName: str) -> dict:
    """
    adds an operation config file parameters to the batch config in drReferral if the operation name is the same as a standard operation.
    If a user wants to add custom standard operations, add the yaml file to this directory and an entry to STANDARD_OPERATIONS

    Args:
        operationName: name of the standard operation
    Returns:
        procedure: the standard operation's config, or None for ESI operations (configured by drESI)
    Raises:
        ValueError: if OperationName is not a standard operation
    """
    ##Checks operation name for a matching operation yaml file
    if operationName in STANDARD_OPERATIONS:
        with open(p.join(p.dirname(p.abspath(__file__)), STANDARD_OPERATIONS[operationName]), "r") as yamlFile:
            procedure: dict = yaml.safe_load(yamlFile)
        return procedure
    elif operationName.find("ESI") != -1:
        return None
    else:
        raise ValueError(f"Operation '{operationName}' has no simulationInfo and is not a standard operation. "
                         f"Give it simulationInfo, or use one of: {', '.join(STANDARD_OPERATIONS)} (or an ESI operation)")


def get_simulation_type(operationName: str) -> str:
    """
    adds simulation Type based on simulation name

    
    Args:
        operationName (str): Name of the standard operation

    Raises:
        ValueError: if no type can be worked out from the name
    """
    if operationName.find("Vacuum") != -1:
        simulationType = "Vacuum"
    elif operationName.find("Solvent") != -1:
        simulationType = "Solution"
    elif operationName.find("ESI") != -1:
         simulationType = "ESI"
    else:
        raise ValueError(f"Cannot work out the type of operation '{operationName}' from its name: "
                         f"add 'type' (Solution, Vacuum, VacuumCM or ESI), or use one of: {', '.join(STANDARD_OPERATIONS)}")
    return simulationType
