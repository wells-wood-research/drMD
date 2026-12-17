## BASIC PYTHON LIBRARIES
import os
import glob
import tempfile
import subprocess
from os import path as p
import numpy as np
import mdtraj as md

## OPENMM LIBRARIES
import openmm.app as app
from openmm.app import metadynamics
import openmm as openmm
import  openmm.unit  as unit

## drMD LIBRARIES
from Surgery import drSim, drRestraints
from ExaminationRoom import drLogger, drCheckup
from UtilitiesCloset import drSelector, drFixer, drMethodsWriter

########################################################################################################
########################################################################################################
@drLogger.monitor_progress_decorator()
@drCheckup.check_up_handler()
def run_metadynamics(prmtop: app.Topology,
                      inpcrd: any,
                        sim: dict,
                          saveFile: str,
                            outDir: str,
                              platform: openmm.Platform,
                                refPdb: str,
                                    config:dict) -> str:

    """
    Run a simulation at constant pressure (NpT) step with biases.

    Args:
        prmtop (str): The path to the topology file.
        inpcrd (str): The path to the coordinates file.
        sim (dict): The simulation parameters.
        saveFile (str): The path to the checkpoint or XML file.
        outDir (str): The output directory; the step's simulation directory is created inside it.
        platform (openmm.Platform): The simulation platform.
        refPdb (str): The path to the reference PDB file, used for restraints, bias atom selections and resetting chain/residue Ids.
        config (dict): The per-system configuration dictionary.

    Returns:
        str: The path to the XML file containing the final state of the simulation.

    This function runs a metadynamics simulation at constant pressure (NpT) step with biases.
    It initializes the system, handles any constraints, adds a constant pressure force,
    sets up the integrator and system, loads the state from a checkpoint or XML file,
    sets up reporters, runs the simulation, saves the final geometry as a PDB file,
    resets the chain and residue Ids, runs drCheckup, performs trajectory clustering
    if specified in the simulation parameters, and saves the simulation state as an
    XML file.
    """
    stepName = sim["stepName"]
    drMethodsWriter.add_simulation_step_to_log(stepName)
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "simulationType", sim["simulationType"])

    drLogger.log_info(f"Running MetaDynamics Step: {stepName}",True)
    ## make a simulation directory
    simDir: str = p.join(outDir, stepName)
    os.makedirs(simDir, exist_ok=True)

    sim = drSim.process_sim_data(sim)
    ## metadynamics runs at a single temperature: heating with temperatureRange is not supported here
    if "temperature" not in sim:
        raise drRestraints.ConfigError(f"META step {stepName} needs a single 'temperature'; temperatureRange is not supported for metadynamics")

    remove_stale_bias_files(saveFile, simDir)

    system: openmm.System = create_metadynamics_system(prmtop, inpcrd, sim, saveFile, refPdb, stepName)

    # Read metaDynamicsInfo from sim config
    metaDynamicsInfo: dict = sim["metaDynamicsInfo"]
    biasVariables, addedBiases, ccsSteerings = build_bias_variables(metaDynamicsInfo["biases"], prmtop, inpcrd, refPdb, system)
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "biases", addedBiases)

    meta: metadynamics.Metadynamics = create_metadynamics(system, biasVariables, ccsSteerings, metaDynamicsInfo,
                                                          sim, simDir, stepName)

    simulation, stepsDone = create_metadynamics_simulation(prmtop, inpcrd, system, sim, saveFile, platform,
                                                           simDir, refPdb, config, stepName)

    # Start ccsSteering.csv (restoring the CCS checks and refitted slope when resuming), then set the CCS window
    # walls for the current step: the loaded state may carry stale wall parameters
    if isinstance(meta, CCSMetadynamics):
        meta.start_ccs_log(stepsDone)
        meta.update_walls(simulation.context)

    # Run metadynamics simulation
    meta.step(simulation, sim["nSteps"] - stepsDone)

    # Return checkpoint file for continuing simulation
    saveXml = save_metadynamics_outputs(simulation, meta, simDir, stepName, refPdb, config)
    ## log the biases again: CCS biases record their final refitted slope at the end of the run
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "biases", metaDynamicsInfo["biases"])
    return saveXml
########################################################################################################
def remove_stale_bias_files(saveFile: str, simDir: str) -> None:
    """
    Delete bias_*.npy files in simDir (the Metadynamics biasDir) unless this step is resuming
    from its own checkpoint (a .chk inside simDir): files left by an earlier failed attempt would be reloaded.
    """
    resumingOwnCheckpoint: bool = bool(saveFile) and p.splitext(str(saveFile))[1] == ".chk" \
        and p.abspath(p.dirname(str(saveFile))) == p.abspath(simDir)
    if not resumingOwnCheckpoint:
        for staleBias in glob.glob(p.join(simDir, "bias_*.npy")):
            os.remove(staleBias)
########################################################################################################
def create_metadynamics_system(prmtop: app.Topology, inpcrd: any, sim: dict, saveFile: str,
                               refPdb: str, stepName: str) -> openmm.System:
    """
    Create the solvated (PME, 1 nm cutoff, HBonds constrained) system, apply restraints and add a Monte Carlo barostat.
    """
    # Define the nonbonded method and cutoff.
    nonbondedMethod: openmm.NonbondedForce = app.PME
    nonbondedCutoff: unit.Quantity = 1 * unit.nanometer
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "nonbondedMethod", "PME")
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "nonbondedCutoff", nonbondedCutoff.value_in_unit(unit.nanometer))

    # Define the restraints.
    hBondconstraints: openmm.Force = app.HBonds
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "constraints", hBondconstraints)
    # Create the system.
    system: openmm.System = prmtop.createSystem(nonbondedMethod=nonbondedMethod,
                                                nonbondedCutoff=nonbondedCutoff,
                                                constraints=hBondconstraints)

    # Deal with restraints (clear all lurking restraints and constants)
    system: openmm.System = drRestraints.restraints_handler(system, prmtop, inpcrd, sim, saveFile, refPdb)

    # Add a Monte Carlo Barostat to maintain constant pressure
    barostat: openmm.MonteCarloBarostat = openmm.MonteCarloBarostat(1.0*unit.bar, sim["temperature"])  # Set pressure and temperature
    system.addForce(barostat)
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "barostat", "MonteCarloBarostat")
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "temperature", drSim.kelvin_number(sim["temperature"]))
    return system
########################################################################################################
SUPPORTED_BIAS_VARS: tuple = ("RMSD", "TORSION", "DISTANCE", "ANGLE", "RG", "COORDINATION", "CCS")

def build_bias_variables(biases: list, prmtop: app.Topology, inpcrd: any, refPdb: str,
                         system: openmm.System = None) -> tuple:
    """
    Create a bias variable for each bias in the config.

    Returns
    -------
    biasVariables : list
        The metadynamics bias variables, in config order.
    addedBiases : list
        The bias dictionaries (updated by the gen_*_bias_variable functions), for the methods log.
    ccsSteerings : list
        A CCSSteering for each CCS bias.
    """
    biasVariables: list = []
    addedBiases: list = []
    ccsSteerings: list = []

    for bias in biases:
        biasVar = str(bias.get("biasVar", "")).upper()
        if biasVar not in SUPPORTED_BIAS_VARS:
            raise ValueError(f"Unknown metadynamics biasVar '{bias.get('biasVar')}': "
                             f"must be one of {list(SUPPORTED_BIAS_VARS)}")
        # Get atom indexes and coordinates for the biases
        atomIndexes: list = drSelector.get_atom_indexes(bias["selection"], refPdb)
        atomCoords: list = get_atom_coords_for_metadynamics(prmtop, inpcrd)
        # Create bias variable based on the type of bias
        if bias["biasVar"].upper() == "RMSD":
            biasVariable, addedBias= gen_rmsd_bias_variable(bias, atomCoords, atomIndexes)
            biasVariables.append(biasVariable)
        elif bias["biasVar"].upper() == "TORSION":
            biasVariable, addedBias= gen_dihedral_bias_variable(bias, atomCoords, atomIndexes)
            biasVariables.append(biasVariable)
        elif bias["biasVar"].upper() == "DISTANCE":
            biasVariable, addedBias= gen_distance_bias_variable(bias, atomCoords, atomIndexes)
            biasVariables.append(biasVariable)
        elif bias["biasVar"].upper() == "ANGLE":
            biasVariable, addedBias= gen_angle_bias_variable(bias, atomCoords, atomIndexes)
            biasVariables.append(biasVariable)
        elif bias["biasVar"].upper() == "RG":
            biasVariable, addedBias= gen_gyration_bias_variable(bias, atomCoords, atomIndexes)
            biasVariables.append(biasVariable)
        elif bias["biasVar"].upper() == "COORDINATION":
            biasVariable, addedBias= gen_coordination_bias_variable(bias, atomCoords, atomIndexes, prmtop.topology)
            biasVariables.append(biasVariable)
        elif bias["biasVar"].upper() == "CCS":
            ## optional dissociation-aware SMS predictor: one selection per fragment
            fragments: list = (bias.get("ccsInfo") or {}).get("fragments") or []
            fragmentIndexes: list = [drSelector.get_atom_indexes(fragment, refPdb) for fragment in fragments]
            biasVariable, addedBias, ccsSteering = gen_ccs_bias_variable(bias, atomCoords, atomIndexes, prmtop.topology,
                                                                         len(biasVariables), system, fragmentIndexes)
            biasVariables.append(biasVariable)
            ccsSteerings.append(ccsSteering)
        addedBiases.append(addedBias)

    return biasVariables, addedBiases, ccsSteerings
########################################################################################################
def create_metadynamics(system: openmm.System, biasVariables: list, ccsSteerings: list, metaDynamicsInfo: dict,
                        sim: dict, simDir: str, stepName: str) -> metadynamics.Metadynamics:
    """
    Create the Metadynamics object (Gaussians every metaDynamicsInfo["frequency"] steps, default 50), which adds the bias forces to the system.
    CCSMetadynamics is used if there are CCS biases.
    """
    # Create metadynamics object and add bias variables as forces to the system
    # Gaussian deposition frequency (steps), falls back to 50 if not set in config
    frequency: int = int(metaDynamicsInfo.get("frequency") or 50)
    metaArgs: dict = dict(system=system,
                          variables=biasVariables,
                          temperature=sim["temperature"],
                          biasFactor=metaDynamicsInfo["biasFactor"],
                          height=metaDynamicsInfo["height"],
                          frequency=frequency,
                          saveFrequency=frequency,
                          biasDir=simDir)
    if len(ccsSteerings) > 0:
        # CCS biases need CCS calculating during the run (walls / steering, and the calibration summary)
        ccsInterval: int = max(1, int(min(b["ccsInfo"].get("interval", 10) for b in metaDynamicsInfo["biases"]
                                          if str(b["biasVar"]).upper() == "CCS")))
        meta: metadynamics.Metadynamics = CCSMetadynamics(**metaArgs,
                                                          ccsSteerings=ccsSteerings,
                                                          ccsInterval=ccsInterval,
                                                          ccsLogCsv=p.join(simDir, "ccsSteering.csv"),
                                                          nSteps=int(sim["nSteps"]))
        drMethodsWriter.add_parameter_to_simulation_log(stepName, "ccsInterval", ccsInterval)
    else:
        meta = metadynamics.Metadynamics(**metaArgs)

    drMethodsWriter.add_parameter_to_simulation_log(stepName, "biasFactor", metaDynamicsInfo["biasFactor"])
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "height", metaDynamicsInfo["height"])
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "frequency", frequency)
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "saveFrequency", frequency)
    return meta
########################################################################################################
def create_metadynamics_simulation(prmtop: app.Topology, inpcrd: any, system: openmm.System, sim: dict,
                                   saveFile: str, platform: openmm.Platform, simDir: str, refPdb: str,
                                   config: dict, stepName: str) -> tuple:
    """
    Set up the integrator and Simulation, load the previous state (resetting the barostat temperature) and add reporters.

    Returns
    -------
    simulation : app.Simulation
        The simulation, ready to run.
    stepsDone : int
        Steps already run (when resuming from a checkpoint).
    """
    # Set up integrator
    integrator: openmm.LangevinMiddleIntegrator = openmm.LangevinMiddleIntegrator(sim["temperature"], 1/unit.picosecond, sim["timestep"])
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "integrator", "LangevinMiddleIntegrator")
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "timeStep", sim["timestep"])
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "friction", "1 ps^-1")
    # Create new simulation
    simulation: app.Simulation = app.simulation.Simulation(prmtop.topology, system, integrator, platform)
    # Load state from previous simulation (or continue from checkpoint)
    simulation: app.Simulation = drSim.load_simulation_state(simulation, saveFile, inpcrd)
    ## a previous step's XML state carries that step's barostat temperature: reset it to this step's temperature
    simulation.context.setParameter(openmm.MonteCarloBarostat.Temperature(), sim["temperature"].value_in_unit(unit.kelvin))
    # Set up reporters
    ## when resuming from a checkpoint, currentStep is the number of steps already run
    stepsDone: int = min(simulation.currentStep, sim["nSteps"])
    if stepsDone > 0:
        drLogger.log_info(f"-->{' '*4}Resuming {stepName} at step {stepsDone} of {sim['nSteps']}", True)
    totalSteps: int = sim["nSteps"]
    reportInterval: int = sim["logInterval"]
    simulation: app.Simulation = drSim.init_reporters(simDir=simDir,
                                nSteps=totalSteps,
                                reportInterval=reportInterval,
                                simulation=simulation,
                                dcdAtomSelections= config["miscInfo"]["trajectorySelections"],
                                refPdb=refPdb)
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "totalSteps", totalSteps)
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "reportInterval", reportInterval)
    drMethodsWriter.add_parameter_to_simulation_log(stepName, "simulationTime", totalSteps * sim['timestep'])
    return simulation, stepsDone
########################################################################################################
def save_metadynamics_outputs(simulation: app.Simulation, meta: metadynamics.Metadynamics, simDir: str,
                              stepName: str, refPdb: str, config: dict) -> str:
    """
    Write the end-point and trajectory PDBs, the final state XML and freeEnergy.csv.

    Returns
    -------
    saveXml : str
        The XML file containing the final state of the simulation.
    """
    # find name to call outFiles
    protName: str = p.basename(p.dirname(simDir))
    # save result as pdb - reset chain and residue Ids
    endPointPdb: str = p.join(simDir, f"{protName}.pdb")

    drSim.write_pdb(endPointPdb, simulation)
    ## reset the chain and residue ids to original
    drFixer.reset_chains_residues(refPdb, endPointPdb, config)

    ## create a PDB file with the same atoms as the trajectory
    trajectoryPdb = p.join(simDir, "trajectory.pdb")
    drSelector.slice_pdb_file(config["miscInfo"]["trajectorySelections"], endPointPdb, trajectoryPdb)
    # save simulation as XML
    saveXml: str = p.join(simDir, f"{stepName}.xml")
    simulation.saveState(saveXml)

    ## get free energy and write to csv
    metadynamicsFreeEnergy = meta.getFreeEnergy()
    freeEnergyCsv = p.join(simDir, "freeEnergy.csv")
    np.savetxt(freeEnergyCsv, metadynamicsFreeEnergy, delimiter=",", header="Bias Variable Free Energy")

    ## SMS CCS biases: predicted vs ShadowScreen CCS over the run, and a refitted slope for the next run
    if isinstance(meta, CCSMetadynamics):
        meta.write_ccs_calibration_summary(p.join(simDir, "ccsCalibration.csv"))
        ## SMS: free energy against the (refitted) predicted CCS
        ccsFreeEnergy = meta.ccs_free_energy(metadynamicsFreeEnergy)
        if ccsFreeEnergy is not None:
            np.savetxt(p.join(simDir, "freeEnergyCCS.csv"), ccsFreeEnergy, delimiter=",",
                       header="Predicted CCS (A^2),Free Energy (kJ/mol)")

    return saveXml
########################################################################################################
########################################################################################################
def get_atom_coords_for_metadynamics(prmtop: app.Topology, inpcrd: any) -> list:
    """
    Get the coordinates of all atoms in the system.

    Parameters
    ----------
    prmtop : file
        The topology file.
    inpcrd : file
        The coordinates file.

    Returns
    -------
    atomCoords : list
        The coordinates of all atoms in the system.
    """
    # Get the topology and positions from the input files
    topology: app.Topology = prmtop.topology
    positions: np.ndarray = inpcrd.positions

    # Initialize an empty list to store atom coordinates
    atomCoords: list = []

    # Loop over all atoms in the topology
    for i, atom in enumerate(topology.atoms()):
        # Append the coordinates of the current atom to the atomCoords list
        atomCoords.append(positions[i])

    # Return the list of atom coordinates
    return atomCoords
########################################################################################################
def gen_angle_bias_variable(bias: dict, atomCoords: np.ndarray, atomIndexes: list) -> metadynamics.BiasVariable:
    """
    Generate an angle bias variable.

    Parameters
    ----------
    bias : dict
        The bias dictionary containing the angle parameters.
    atomCoords : np.ndarray
        The coordinates of all atoms in the system.
    atomIndexes : list
        The indexes of the atoms involved in the angle calculation.

    Returns
    -------
    angleBiasVariable : openmm.CustomTorsionForce
        The angle bias variable.
    """

    # Create an angle bias force
    angleForce: openmm.CustomAngleForce = openmm.CustomAngleForce("theta")
    
    # Add the atom indexes for the angle
    angleForce.addAngle(atomIndexes[0],
                          atomIndexes[1],
                          atomIndexes[2])
    
    angleBiasVariable: metadynamics.BiasVariable = metadynamics.BiasVariable(force = angleForce,
                                                    minValue = bias["minValue"] * unit.degrees,
                                                    maxValue = bias["maxValue"] * unit.degrees,
                                                    biasWidth = bias["biasWidth"] * unit.degrees,
                                                     periodic = False)
    
    bias.update({"periodic": False})
    bias.update({"energy": angleForce.getEnergyFunction()})
    return angleBiasVariable, bias

########################################################################################################
def gen_dihedral_bias_variable(bias: dict, atomCoords: np.ndarray, atomIndexes: list) -> metadynamics.BiasVariable:
    """
    Generate a dihedral bias variable.

    Parameters
    ----------
    bias : dict
        The bias dictionary containing the dihedral angle parameters.
    atomCoords : list
        The coordinates of all atoms in the system.
    atomIndexes : list
        The indexes of the atoms involved in the dihedral angle.

    Returns
    -------
    dihedralBiasVariable : openmm.CustomTorsionForce
        The dihedral bias variable.
    """
    ## express dihedral as a harmonic potential
    dihedralEnergyExpression: str = "theta"
    
    ## generate a dihedral bias force:
    # Create a custom torsion force object
    dihedralForce: openmm.CustomTorsionForce = openmm.CustomTorsionForce(dihedralEnergyExpression)

    
    # Add the atom indexes for the dihedral angle
    dihedralForce.addTorsion(atomIndexes[0],
                              atomIndexes[1],
                                atomIndexes[2],
                                  atomIndexes[3])

    # Create a dihedral bias variable
    dihedralBiasVariable: metadynamics.BiasVariable = metadynamics.BiasVariable(force = dihedralForce,
                                                    minValue = bias["minValue"] * unit.degrees,
                                                    maxValue = bias["maxValue"] * unit.degrees,
                                                    biasWidth = bias["biasWidth"] * unit.degrees,
                                                    periodic = True)
    bias.update({"periodic": True})
    bias.update({"energy": dihedralForce.getEnergyFunction()})
    return dihedralBiasVariable, bias

########################################################################################################
def gen_distance_bias_variable(bias: dict, atomCoords: np.ndarray, atomIndexes: list) -> metadynamics.BiasVariable:
    """
    Generate a distance bias variable.

    Parameters
    ----------
    bias : dict
        The bias dictionary containing the distance parameters.
    atomCoords : np.ndarray
        The coordinates of all atoms in the system.
    atomIndexes : list
        The indexes of the atoms involved in the distance calculation.

    Returns
    -------
    distanceBiasVariable : openmm.CustomTorsionForce
        The distance bias variable.
    """

    # Create a distance bias force
    distanceForce: openmm.CustomBondForce = openmm.CustomBondForce("r")
    
    distanceForce.addBond(atomIndexes[0],
                          atomIndexes[1])
    ## use the minimum image distance in the periodic box
    distanceForce.setUsesPeriodicBoundaryConditions(True)

    distanceBiasVariable: metadynamics.BiasVariable = metadynamics.BiasVariable(force = distanceForce,
                                                    minValue = bias["minValue"] * unit.angstrom,
                                                    maxValue = bias["maxValue"] * unit.angstrom,
                                                    biasWidth = bias["biasWidth"] * unit.angstrom,
                                                    periodic = False)
    bias.update({"periodic": False})
    bias.update({"energy": distanceForce.getEnergyFunction()})
    return distanceBiasVariable, bias
########################################################################################################
def gen_gyration_bias_variable(bias: dict, atomCoords: np.ndarray, atomIndexes: list) -> metadynamics.BiasVariable:
    """
    Generate a distance bias variable.

    Parameters
    ----------
    bias : dict
        The bias dictionary containing the distance parameters.
    atomCoords : np.ndarray
        The coordinates of all atoms in the system.
    atomIndexes : list
        The indexes of the atoms involved in the distance calculation.

    Returns
    -------
    distanceBiasVariable : openmm.CustomTorsionForce
        The distance bias variable.
    """

     # Generate a Rg bias force
    rgForce: openmm.RGForce = openmm.RGForce(atomIndexes)
    
    # Create a Rg bias variable
    gyrationBiasVariable: metadynamics.BiasVariable = metadynamics.BiasVariable(
        force=rgForce,
        minValue = bias["minValue"] * unit.angstrom,
        maxValue = bias["maxValue"] * unit.angstrom,
        biasWidth = bias["biasWidth"] * unit.angstrom,
        periodic=False)
    bias.update({"periodic": False})
    return gyrationBiasVariable, bias


########################################################################################################
def positions_to_nm(positions) -> np.ndarray:
    """Convert a Quantity, or a list of Vec3 / Quantity coordinates, to an (nAtoms, 3) array in nm."""
    if unit.is_quantity(positions):
        return np.asarray(positions.value_in_unit(unit.nanometer), dtype=float)
    return np.array([coord.value_in_unit(unit.nanometer) if unit.is_quantity(coord) else coord
                     for coord in positions], dtype=float)
########################################################################################################
## Water and ion residue names: these atoms are left out of CCS calculations (droplets, solvent boxes)
SOLVENT_RES_NAMES: tuple = ("HOH", "WAT", "TIP3", "T3P", "SOL", "OPC", "T4E", "T4D",
                            "NA", "Na+", "NA+", "CL", "Cl-", "CL-", "K", "K+")
########################################################################################################
def solute_atom_indexes(topology: app.Topology) -> list:
    """
    Indexes of the atoms that are not water or ions (the protein plus any ligands),
    or None if there is no water or ions in the system (the CCS is then that of the whole system).
    """
    atoms: list = list(topology.atoms())
    soluteIndexes: list = [atom.index for atom in atoms if atom.residue.name not in SOLVENT_RES_NAMES]
    if len(soluteIndexes) == 0:
        raise ValueError("No solute atoms found for the CCS calculation: every atom is water or an ion")
    return None if len(soluteIndexes) == len(atoms) else soluteIndexes
########################################################################################################
def compute_secondary_structure(topology: app.Topology, positionsNm: np.ndarray,
                                mdTopology: md.Topology = None, atomIndexes: list = None) -> np.ndarray:
    """
    Simplified DSSP (mdtraj) of a single frame, of the whole system or only atomIndexes (e.g. the solute).
    Pass the same atomIndexes, and an mdTopology built for them, on every call so the residues line up.

    Returns
    -------
    ss : np.ndarray
        One code per residue (of the whole topology, or of atomIndexes):
        "H" helix (alpha, 3-10, pi), "E" strand / bridge, "C" coil, "NA" not protein.
    """
    if mdTopology is None:
        mdTopology = md.Topology.from_openmm(topology)
        if atomIndexes is not None:
            mdTopology = mdTopology.subset(atomIndexes)
    if atomIndexes is not None:
        positionsNm = positionsNm[np.asarray(atomIndexes, dtype=int)]
    frame: md.Trajectory = md.Trajectory(positionsNm.reshape(1, -1, 3), mdTopology)
    return md.compute_dssp(frame, simplified=True)[0]
########################################################################################################
def build_coordination_force(bias: dict, atomCoords: list, atomIndexes: list, topology: app.Topology,
                             seqSepRange: tuple = None, allowEmpty: bool = False) -> tuple:
    """
    Build the CustomCentroidBondForce whose energy is the residue-residue coordination number.
    Shared by the COORDINATION and CCS bias variables - see gen_coordination_bias_variable for the
    optional keys that are read from the bias dictionary.

    The selected atoms are grouped by residue and each residue is represented by the geometric
    centre of its selected atoms. Contacts are only counted between residue centres that are
    not adjacent in sequence (same chain, sequence separation >= minSequenceSeparation).

    Parameters
    ----------
    seqSepRange : tuple, optional
        (lowest, highest) sequence separation, highest exclusive, used to split contacts into
        local and long-range sets. Pairs on different chains count as infinite separation.
    allowEmpty : bool
        Return (None, [], 0.0) instead of raising if no pairs are found.

    Returns
    -------
    coordinationForce : openmm.CustomCentroidBondForce
        Force whose energy is the coordination number.
    pairs : list
        The residue index pairs included in the coordination number.
    initialValue : float
        The coordination number of the starting structure.
    """
    r0: float = bias.get("r0", 6.8)
    n: int = bias.get("n", 6)
    m: int = bias.get("m", 12)
    nativeContactsOnly: bool = bias.get("nativeContactsOnly", True)
    nativeCutoff: float = bias.get("nativeCutoff", 8.0)
    minSequenceSeparation: int = bias.get("minSequenceSeparation", 2)

    # Group selected atoms by residue
    atoms: list = list(topology.atoms())
    residueGroups: dict = {}
    for atomIndex in atomIndexes:
        residueGroups.setdefault(atoms[atomIndex].residue, []).append(int(atomIndex))
    residues: list = list(residueGroups.keys())

    if len(residues) < 2:
        raise drRestraints.ConfigError(f"Coordination bias selection matched {len(residues)} residues, need at least 2. Check selection: {bias['selection']}")

    # Starting geometric centre of each residue (in Angstrom)
    def to_angstrom(coord) -> np.ndarray:
        return np.array(coord.value_in_unit(unit.angstrom) if unit.is_quantity(coord) else np.asarray(coord) * 10, dtype=float)
    centres: np.ndarray = np.array([np.mean([to_angstrom(atomCoords[i]) for i in residueGroups[res]], axis=0)
                                     for res in residues])
    chainIndexes: np.ndarray = np.array([res.chain.index for res in residues])
    residueIndexes: np.ndarray = np.array([res.index for res in residues])

    # Pick residue pairs (upper triangle), skipping near-neighbours in sequence on the same chain
    iIdx, jIdx = np.triu_indices(len(residues), k=1)
    distances: np.ndarray = np.linalg.norm(centres[iIdx] - centres[jIdx], axis=1)
    sameChain: np.ndarray = chainIndexes[iIdx] == chainIndexes[jIdx]
    seqSep: np.ndarray = np.where(sameChain, np.abs(residueIndexes[iIdx] - residueIndexes[jIdx]), np.inf)
    keep: np.ndarray = seqSep >= minSequenceSeparation
    if seqSepRange is not None:
        ## (an infinite upper bound keeps pairs on different chains, whose separation is infinite)
        keep &= (seqSep >= seqSepRange[0]) & ((seqSep < seqSepRange[1]) | np.isinf(seqSepRange[1]))
    if nativeContactsOnly:
        keep &= distances < nativeCutoff
    iIdx, jIdx, distances = iIdx[keep], jIdx[keep], distances[keep]
    pairs: list = list(zip(iIdx.tolist(), jIdx.tolist()))

    if len(pairs) == 0:
        if allowEmpty:
            return None, [], 0.0
        raise drRestraints.ConfigError("No residue pairs found for coordination bias. Check selection, nativeCutoff, "
                         "minSequenceSeparation (and longRangeSeparation for CCS biases).")

    # Starting coordination number so the user can choose sensible min/max values
    x: np.ndarray = distances / r0
    with np.errstate(divide="ignore", invalid="ignore"):
        switching: np.ndarray = (1 - x**n) / (1 - x**m)
    switching[np.isclose(x, 1.0)] = n / m
    initialValue: float = float(np.sum(switching))

    # Switching function, distance is in nm in OpenMM. Guard against the removable singularity at r = r0
    r0Nm: float = r0 / 10
    switchingExpression: str = (f"select(step(abs(x-1)-1e-6), (1-x^{n})/(1-x^{m}), {n/m}); "
                                f"x=distance(g1,g2)/{r0Nm}")
    coordinationForce: openmm.CustomCentroidBondForce = openmm.CustomCentroidBondForce(2, switchingExpression)
    # Equal weights so each group sits at the geometric centre of its selected atoms (matches initialValue)
    for res in residues:
        groupIndexes: list = residueGroups[res]
        coordinationForce.addGroup(groupIndexes, [1.0] * len(groupIndexes))
    for groupA, groupB in pairs:
        coordinationForce.addBond([groupA, groupB], [])

    return coordinationForce, pairs, initialValue
########################################################################################################
def add_local_order_floor(system: openmm.System, localForce: openmm.CustomCentroidBondForce,
                          nativeLocalCN: float, bias: dict) -> openmm.CustomCVForce:
    """
    Add a one-sided wall on the fraction of native local contacts still formed:

        QLocal = CN_local / CN_local(native)
        E      = 0.5 * localK * max(0, localFloor - QLocal)^2

    The wall is collective: individual local contacts can break (loops rearrange, a helix can fray)
    with no penalty, but the protein cannot lose local order wholesale and collapse into a random coil.

    Returns
    -------
    floorForce : openmm.CustomCVForce
        The wall (added to the system). Its single collective variable "cnLocal" is the local CN.
    """
    localFloor: float = float(bias.get("localFloor", 0.8))
    localK: float = float(bias.get("localK", 10000.0))  # kJ/mol per (fraction)^2
    floorForce: openmm.CustomCVForce = openmm.CustomCVForce(
        "0.5*localK*max(0, localFloor - cnLocal/cnLocalNative)^2")
    floorForce.addGlobalParameter("localK", localK)
    floorForce.addGlobalParameter("localFloor", localFloor)
    floorForce.addGlobalParameter("cnLocalNative", nativeLocalCN)
    floorForce.addCollectiveVariable("cnLocal", localForce)
    floorForce.setName("LocalOrderFloor")
    system.addForce(floorForce)
    return floorForce
########################################################################################################
def gen_coordination_bias_variable(bias: dict, atomCoords: list, atomIndexes: list, topology: app.Topology) -> metadynamics.BiasVariable:
    """
    Generate a pairwise coordination number bias variable.

    The coordination number is the sum of a smooth switching function over pairs of residue centres
    (geometric centre of the selected atoms in each residue):

        CN = sum_{i<j} (1 - (r_ij/r0)^n) / (1 - (r_ij/r0)^m)

    Each pair contributes ~1 when r_ij << r0 and ~0 when r_ij >> r0, so CN counts
    contacts. When "nativeContactsOnly" is True (default), only pairs that are within
    "nativeCutoff" in the starting structure are used, so CN decreases as the protein unfolds.

    Parameters
    ----------
    bias : dict
        The bias dictionary. As well as minValue, maxValue and biasWidth (dimensionless),
        the following optional keys are read:
            r0 (float, Angstrom, default 6.8)                 - switching function midpoint
            n (int, default 6)                                - numerator exponent
            m (int, default 12)                               - denominator exponent
            nativeContactsOnly (bool, default True)           - only use pairs in contact in the starting structure
            nativeCutoff (float, Angstrom, default 8.0)       - residue centre distance defining a native contact
            minSequenceSeparation (int, default 2)            - ignore residue pairs closer than this in sequence (same chain),
                                                                the default of 2 skips only adjacent residues
    atomCoords : list
        The coordinates of all atoms in the system.
    atomIndexes : list
        The indexes of the atoms involved in the coordination number calculation.
    topology : app.Topology
        The system topology (used for residue sequence separation).

    Returns
    -------
    coordinationBiasVariable : metadynamics.BiasVariable
        The coordination number bias variable.
    """
    coordinationForce, pairs, initialValue = build_coordination_force(bias, atomCoords, atomIndexes, topology)

    drLogger.log_info(f"Coordination bias: {len(pairs)} residue pairs, starting coordination number = {initialValue:.2f}", True)

    # Create a coordination number bias variable (dimensionless)
    coordinationBiasVariable: metadynamics.BiasVariable = metadynamics.BiasVariable(
        force=coordinationForce,
        minValue=bias["minValue"],
        maxValue=bias["maxValue"],
        biasWidth=bias["biasWidth"],
        periodic=False)
    bias.update({"periodic": False})
    bias.update({"energy": coordinationForce.getEnergyFunction()})
    bias.update({"nPairs": len(pairs)})
    bias.update({"initialValue": round(initialValue, 3)})
    return coordinationBiasVariable, bias


########################################################################################################
## ShadowScreen (the same binary as GasWing) lives in ExaminationRoom
SHADOWSCREEN_EXE: str = p.join(p.dirname(p.dirname(p.abspath(__file__))), "ExaminationRoom", "ShadowScreen")
## representation names that map to the coarse-grained model
COARSE_GRAINED_REPRESENTATIONS: tuple = ("CG", "CA")
########################################################################################################
def calculate_ccs_shadowscreen(pdbFile: str, probe: str = "N2", rotations: int = 750,
                                resolution: float = 0.5, representation: str = "AA") -> float:
    """
    Calculate the CCS of a PDB file with ShadowScreen (no empirical correction, as in GasWing).
    Used for the CCS bias: the CCS a solution conformation of the solute would have in the gas phase.

    Returns
    -------
    ccs : float
        The CCS in Angstrom^2.
    """
    if not p.isfile(SHADOWSCREEN_EXE):
        raise FileNotFoundError(f"ShadowScreen binary not found at {SHADOWSCREEN_EXE}")
    if not os.access(SHADOWSCREEN_EXE, os.X_OK):
        os.chmod(SHADOWSCREEN_EXE, os.stat(SHADOWSCREEN_EXE).st_mode | 0o755)
    commandArgs: list = [SHADOWSCREEN_EXE, pdbFile, str(rotations), str(resolution), "--gas", str(probe), "--ccs"]
    if str(representation).upper() in COARSE_GRAINED_REPRESENTATIONS:
        commandArgs.append("--cg")
    try:
        result = subprocess.run(commandArgs, capture_output=True, check=True, text=True, env=os.environ)
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"ShadowScreen failed ({' '.join(commandArgs)}): {exc.stderr or exc.stdout}") from exc
    return float(result.stdout.strip().splitlines()[-1])
########################################################################################################
## Steering proxies: how each collective variable (CV) moves as CCS grows
##   SMS : predicted CCS (scaled macroscopic sphere, Kulesza et al. J. Phys. Chem. B 2018, 122, 8317),
##         in Angstrom^2, analytic function of Rg                        -> cvSign = +1
##   RG  : radius of gyration of the selection, grows with CCS           -> cvSign = +1
##   CN  : long-range native coordination number, falls as CCS grows     -> cvSign = -1
CCS_PROXY_SIGNS: dict = {"SMS": 1, "RG": 1, "CN": -1}
DEFAULT_CCS_PROXY: str = "SMS"
########################################################################################################
## Scaled macroscopic sphere (sMS) CCS predictor, Kulesza et al. 2018 (eqs 7, 9-13)
##
##   r1  = sqrt(5/3) * Rg                       radius of the sphere enclosing the protein (eq 12)
##   rHS = (a * sum_i r_vdW,i^3)^(1/3)          minimal-volume hard-sphere radius (eq 13)
##   CCS = CCSref + C * (1/r1Ref - 1/r1)        -1/r scaling as the protein unfolds (eqs 8-9)
##
## The paper's universal slope is C = chi * pi * rHS^3 (eq 11). Here CCSref and r1Ref come from the
## starting structure (ShadowScreen CCS and Rg), so the CV equals the ShadowScreen CCS at the start.
## Below r1 = rHS the protein cannot compact further and CCS is flat (hard-sphere limit, eq 7):
## r1 is replaced by a smooth max(r1, rHS) so that the force stays continuous.
########################################################################################################
BONDI_VDW_RADII: dict = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
                         "F": 1.47, "Cl": 1.75, "Br": 1.85, "I": 1.98, "Se": 1.90,
                         "Na": 2.27, "K": 2.75, "Mg": 1.73, "Zn": 1.39, "Ca": 2.31, "Fe": 1.94}
DEFAULT_VDW_RADIUS: float = 1.70
SMS_HARD_SPHERE_SCALE: float = 0.85     # a in eq 13 (paper value)
SMS_FLOOR_SMOOTHING: float = 1.0        # Angstrom, width of the smooth max(r1, rHS)
SQRT_5_3: float = float(np.sqrt(5.0 / 3.0))
## On-the-fly slope refitting (ccsInfo adaptiveSlope). The biased CV stays the starting predictor
##   y = CCSref + C0 * x,   x = 1/r1Ref - 1/r1          (x depends only on the structure)
## and the current prediction is CCS = CCSref + s * (y - CCSref), with the slope ratio s = C / C0 refitted to the
## ShadowScreen CCS of the run. Because CCS is linear in y, the Gaussians deposited along y stay valid when s changes:
## only the walls (in CCS units, they read s as a global parameter) and the CCS axis of the free energy move.
ADAPTIVE_MIN_SPREAD: float = 0.05       # refit only once the ShadowScreen CCS values span 5% of CCSref
ADAPTIVE_MAX_CHANGE: float = 0.10       # largest relative change of s per refit, so that the walls move gradually
ADAPTIVE_MAX_RATIO: float = 4.0         # s is kept in [smallest s the grid allows, 4]
ADAPTIVE_GRID_RATIO: float = 0.67       # default grid is wide enough for the window down to s = 0.67
########################################################################################################
def hard_sphere_radius(topology: app.Topology, atomIndexes: list, scale: float = SMS_HARD_SPHERE_SCALE) -> float:
    """Minimal-volume hard-sphere radius rHS (Angstrom) of the selected atoms, eq 13 of Kulesza et al. 2018."""
    atoms: list = list(topology.atoms())
    volumeSum: float = 0.0
    for atomIndex in atomIndexes:
        element = atoms[int(atomIndex)].element
        radius: float = BONDI_VDW_RADII.get(element.symbol if element is not None else "", DEFAULT_VDW_RADIUS)
        volumeSum += radius ** 3
    return float((scale * volumeSum) ** (1.0 / 3.0))
########################################################################################################
def radius_of_gyration(positionsA: np.ndarray, atomIndexes: list) -> float:
    """Unweighted radius of gyration (as openmm.RGForce) of the selected atoms, positions and result in Angstrom."""
    selected: np.ndarray = positionsA[np.asarray(atomIndexes, dtype=int)]
    return float(np.sqrt(np.mean(np.sum((selected - selected.mean(axis=0)) ** 2, axis=1))))
########################################################################################################
def sms_effective_radius(rgA, rHS: float):
    """Smooth max(r1, rHS) with r1 = sqrt(5/3) Rg (Angstrom). Works on floats and numpy arrays."""
    r1 = SQRT_5_3 * np.asarray(rgA, dtype=float)
    return 0.5 * (r1 + rHS + np.sqrt((r1 - rHS) ** 2 + SMS_FLOOR_SMOOTHING ** 2))
########################################################################################################
def sms_predict(rgA, predictor: dict):
    """Predicted CCS (Angstrom^2) for Rg (Angstrom) from one sMS predictor (no dissociation switch)."""
    return predictor["ccsRef"] + predictor["slope"] * (1.0 / predictor["r1Ref"] - 1.0 / sms_effective_radius(rgA, predictor["rHS"]))
########################################################################################################
def sms_expression_parts(name: str, rgVariable: str, predictor: dict) -> tuple:
    """
    Lepton expression for one sMS predictor, with rgVariable an RGForce collective variable (nm).

    Returns
    -------
    mainExpression : str
        Predicted CCS (Angstrom^2), uses the intermediate variables below.
    definitions : list
        Intermediate variable definitions, to be placed after the main expression.
    """
    rHS: float = predictor["rHS"]
    mainExpression: str = f"({predictor['ccsRef']:.6f} + {predictor['slope']:.6f}*(1/{predictor['r1Ref']:.6f} - 1/r1e_{name}))"
    definitions: list = [
        f"r1e_{name} = 0.5*(r1_{name} + {rHS:.6f} + sqrt((r1_{name} - {rHS:.6f})^2 + {SMS_FLOOR_SMOOTHING ** 2:.6f}))",
        f"r1_{name} = {SQRT_5_3 * 10:.8f}*{rgVariable}",
    ]
    return mainExpression, definitions
########################################################################################################
def build_predicted_ccs_force(model: dict) -> openmm.CustomCVForce:
    """
    Build a new CustomCVForce whose energy (kJ/mol, numerically) is the predicted CCS in Angstrom^2.
    A new force is built on each call, because a force can only belong to one system / CustomCVForce
    (one is biased by metadynamics, another is used by the CCS window walls).

    Without fragments:   CCS = sMS(Rg)
    With two fragments (Kulesza et al. 2018, eqs 14-15, centre-of-mass distance as the aggregation measure):
        CCS = L * sMS_full(Rg) + (1 - L) * (sMS_A(Rg_A) + sMS_B(Rg_B))
        L   = 0.5 * (1 - tanh(0.5 * b * (d_AB - d0)))     (= 1 / (1 + exp(b (d_AB - d0))), overflow-safe)
    """
    full: dict = model["full"]
    if model.get("fragments") is None:
        mainExpression, definitions = sms_expression_parts("f", "rg", full)
        force: openmm.CustomCVForce = openmm.CustomCVForce("; ".join([mainExpression] + definitions))
        force.addCollectiveVariable("rg", openmm.RGForce([int(i) for i in full["atomIndexes"]]))
    else:
        fragA, fragB = model["fragments"]
        mainF, defsF = sms_expression_parts("f", "rg", full)
        mainA, defsA = sms_expression_parts("a", "rga", fragA)
        mainB, defsB = sms_expression_parts("b", "rgb", fragB)
        switch: dict = model["switch"]
        expression: str = "; ".join(
            ["L*Wf + (1-L)*(Wa + Wb)",
             f"L = 0.5*(1 - tanh({0.5 * switch['sharpness']:.6f}*(10*dcom - {switch['distance']:.6f})))",
             f"Wf = {mainF}", f"Wa = {mainA}", f"Wb = {mainB}"] + defsF + defsA + defsB)
        force = openmm.CustomCVForce(expression)
        force.addCollectiveVariable("rg", openmm.RGForce([int(i) for i in full["atomIndexes"]]))
        force.addCollectiveVariable("rga", openmm.RGForce([int(i) for i in fragA["atomIndexes"]]))
        force.addCollectiveVariable("rgb", openmm.RGForce([int(i) for i in fragB["atomIndexes"]]))
        ## mass-weighted centres of the two fragments (weights default to masses)
        comForce: openmm.CustomCentroidBondForce = openmm.CustomCentroidBondForce(2, "distance(g1,g2)")
        comForce.addGroup([int(i) for i in fragA["atomIndexes"]])
        comForce.addGroup([int(i) for i in fragB["atomIndexes"]])
        comForce.addBond([0, 1], [])
        force.addCollectiveVariable("dcom", comForce)
    return force
########################################################################################################
def predict_ccs_from_positions(model: dict, positionsA: np.ndarray, masses: np.ndarray = None) -> float:
    """numpy version of build_predicted_ccs_force, for logging and calibration (positions in Angstrom)."""
    full: dict = model["full"]
    ccsFull: float = float(sms_predict(radius_of_gyration(positionsA, full["atomIndexes"]), full))
    if model.get("fragments") is None:
        return ccsFull
    fragA, fragB = model["fragments"]
    ccsA: float = float(sms_predict(radius_of_gyration(positionsA, fragA["atomIndexes"]), fragA))
    ccsB: float = float(sms_predict(radius_of_gyration(positionsA, fragB["atomIndexes"]), fragB))
    distance: float = centre_of_mass_distance(positionsA, fragA["atomIndexes"], fragB["atomIndexes"], masses)
    switchValue: float = dissociation_switch(distance, model["switch"])
    return switchValue * ccsFull + (1 - switchValue) * (ccsA + ccsB)
########################################################################################################
def centre_of_mass_distance(positionsA: np.ndarray, indexesA: list, indexesB: list, masses: np.ndarray = None) -> float:
    """Distance (Angstrom) between the (mass-weighted) centres of two atom groups."""
    centres: list = []
    for indexes in (indexesA, indexesB):
        indexes = np.asarray(indexes, dtype=int)
        weights: np.ndarray = np.ones(len(indexes)) if masses is None else masses[indexes]
        centres.append(np.average(positionsA[indexes], axis=0, weights=weights))
    return float(np.linalg.norm(centres[0] - centres[1]))
########################################################################################################
def dissociation_switch(distanceA: float, switch: dict) -> float:
    """Logistic switch L (eq 15): 1 for a bound complex, 0 once the fragments have separated."""
    return float(0.5 * (1 - np.tanh(0.5 * switch["sharpness"] * (distanceA - switch["distance"]))))
########################################################################################################
class CCSConfigError(Exception):
    """
    Invalid CCS bias settings in the config file.
    Deliberately not a ValueError: drFirstAid treats ValueError as a numerical crash and tries to
    rescue the simulation, which cannot fix a config error and hides the message behind a NaN banner.
    """
########################################################################################################
class CCSSteering:
    """
    Decides which way a CCS proxy bias should push, from the CCS of the current frame.

    The CCS window is set either by "ccsRange: [minCCS, maxCCS]" (explore a conformational ensemble
    across a range of CCS) or by "targetCCS" +/- "tolerance" (steer to a single CCS).

    direction is the sign of the change wanted in the CV (not in CCS):
        CCS < minCCS  ->  CCS must grow   ->  direction = +cvSign
        CCS > maxCCS  ->  CCS must shrink ->  direction = -cvSign
        otherwise     ->  direction = 0   (normal metadynamics, free exploration inside the window)
    """
    def __init__(self, varIndex: int, topology: app.Topology, ccsInfo: dict, nativeSS: np.ndarray = None,
                 proxy: str = "RG", cvScale: float = 1.0):
        self.varIndex: int = varIndex
        self.topology: app.Topology = topology
        self.proxy: str = proxy
        self.cvSign: int = CCS_PROXY_SIGNS[proxy]
        # Off-centre Gaussian steering is only used for the RG / CN proxies. The SMS proxy is already in CCS
        # units, so the CCS window is enforced by walls on the CV and Gaussians stay centred (valid free energy).
        self.steer: bool = proxy != "SMS"
        # SMS predictor model (see build_predicted_ccs_force) and CCS window walls, set by build_ccs_sms_proxy
        self.predictor: dict = None
        self.wallForce: openmm.CustomCVForce = None
        self.wallParameters: tuple = None       # (lower, upper) global parameter names
        self.wallStart: tuple = None            # (lower, upper) wall positions at step 0
        self.rampFraction: float = 0.0
        self.rampSteps: int = 0
        self.masses: np.ndarray = None
        self.wallPositions: tuple = (float("nan"), float("nan"))
        # (x, ShadowScreen CCS) at each CCS update (x = (y - CCSref) / C0, see ADAPTIVE_*), for refitting the
        # slope and for the end-of-run calibration summary. calibrationSamples come from ccsInfo calibrationPdbs.
        self.samples: list = []
        self.calibrationSamples: list = []
        # On-the-fly slope refitting (SMS only): current slope = slopeRatio * initial slope
        self.adaptive: bool = False
        self.adaptiveMinSamples: int = int(ccsInfo.get("adaptiveMinSamples", 10))
        self.slopeRatio: float = 1.0
        self.slopeRatioRange: tuple = (ADAPTIVE_GRID_RATIO, ADAPTIVE_MAX_RATIO)
        self.slopeRatioParameter: str = None
        self.lastLoggedRatio: float = 1.0
        self.nRefits: int = 0
        # The bias dictionary, to record the final slope and the CCS axis of the free energy
        self.bias: dict = None
        self.nDrift: int = 0
        # Multiplies the raw OpenMM CV value for logging (nm -> Angstrom for RG)
        self.cvScale: float = cvScale
        # Native secondary structure, used to report how much is retained at each CCS update
        self.nativeSS: np.ndarray = nativeSS
        # CCS (and secondary structure) of the solute only: water and ions are left out
        self.soluteIndexes: list = solute_atom_indexes(topology)
        self._subsetTopologies: dict = {}
        self.mdTopology: md.Topology = None
        if nativeSS is not None:
            self.mdTopology = md.Topology.from_openmm(topology)
            if self.soluteIndexes is not None:
                self.mdTopology = self.mdTopology.subset(self.soluteIndexes)
        self.ssRetained: float = float("nan")
        # Local-order wall (CustomCVForce), used to report QLocal at each CCS update
        self.localOrderForce: openmm.CustomCVForce = None
        self.qLocal: float = float("nan")
        if ccsInfo.get("ccsRange") is not None:
            self.minCCS, self.maxCCS = sorted(float(value) for value in ccsInfo["ccsRange"])
        else:
            targetCCS: float = float(ccsInfo["targetCCS"])
            # 3% default: below this the window is narrower than single-frame thermal CCS fluctuations,
            # the PA -> N2 calibration scatter and typical experimental uncertainty
            tolerance: float = float(ccsInfo.get("tolerance", 0.03 * targetCCS))
            self.minCCS, self.maxCCS = targetCCS - tolerance, targetCCS + tolerance
        self.offset: float = float(ccsInfo.get("gaussianOffset", 1.0))
        self.gas: str = str(ccsInfo.get("gas", "N2"))
        self.model: str = str(ccsInfo.get("model", "AA"))
        self.rotations: int = int(ccsInfo.get("rotations", 1000))
        self.resolution: float = float(ccsInfo.get("resolution", 0.5))
        self.direction: int = 0
        self.ccs: float = float("nan")
        self.nAtLimit: int = 0

    def subset_topology(self, atomIndexes: list) -> app.Topology:
        """Topology of only atomIndexes (in index order), cached because it is the same at every CCS update."""
        key: tuple = tuple(int(i) for i in atomIndexes)
        if key not in self._subsetTopologies:
            keep: set = set(key)
            modeller: app.Modeller = app.Modeller(self.topology, [openmm.Vec3(0, 0, 0)] * self.topology.getNumAtoms() * unit.nanometer)
            modeller.delete([atom for atom in self.topology.atoms() if atom.index not in keep])
            self._subsetTopologies[key] = modeller.topology
        return self._subsetTopologies[key]

    def calculate_ccs(self, positions: unit.Quantity, atomIndexes: list = None) -> float:
        """
        Write the frame (only the solute, or only atomIndexes, e.g. one fragment) to a temporary PDB
        and calculate its CCS (Angstrom^2) with ShadowScreen.
        """
        if atomIndexes is None:
            atomIndexes = self.soluteIndexes
        topology: app.Topology = self.topology
        positionsNm: np.ndarray = positions_to_nm(positions)
        if atomIndexes is not None:
            topology = self.subset_topology(atomIndexes)
            positionsNm = positionsNm[np.sort(np.asarray(atomIndexes, dtype=int))]
        positions = [openmm.Vec3(*xyz) for xyz in positionsNm] * unit.nanometer
        fileDescriptor, framePdb = tempfile.mkstemp(suffix=".pdb")
        try:
            with os.fdopen(fileDescriptor, "w") as output:
                app.PDBFile.writeFile(topology, positions, output)
            return calculate_ccs_shadowscreen(framePdb, self.gas, self.rotations, self.resolution, self.model)
        finally:
            os.remove(framePdb)

    def cv_to_x(self, cv: float) -> float:
        """SMS: structural variable x = 1/r1Ref - 1/r1 from the biased CV (the starting predictor y)."""
        full: dict = self.predictor["full"]
        return (cv - full["ccsRef"]) / full["slope"]

    def predicted_ccs(self, cv: float) -> float:
        """SMS: current predicted CCS from the biased CV, with the refitted slope."""
        ccsRef: float = self.predictor["full"]["ccsRef"]
        return ccsRef + self.slopeRatio * (cv - ccsRef)

    def current_slope(self) -> float:
        """SMS: current slope C (Angstrom^3)."""
        return self.slopeRatio * self.predictor["full"]["slope"]

    def update(self, positions: unit.Quantity) -> int:
        """Calculate CCS for the current frame and set the direction of the bias."""
        self.ccs = self.calculate_ccs(positions)
        if self.nativeSS is not None:
            nativeMask: np.ndarray = np.isin(self.nativeSS, ["H", "E"])
            if nativeMask.any():
                currentSS: np.ndarray = compute_secondary_structure(self.topology, positions_to_nm(positions),
                                                                    self.mdTopology, self.soluteIndexes)
                self.ssRetained = float(np.mean(currentSS[nativeMask] == self.nativeSS[nativeMask]))
        if self.ccs < self.minCCS:
            self.direction = self.cvSign
        elif self.ccs > self.maxCCS:
            self.direction = -self.cvSign
        else:
            self.direction = 0
        return self.direction
########################################################################################################
def gen_ccs_bias_variable(bias: dict, atomCoords: list, atomIndexes: list, topology: app.Topology,
                          varIndex: int, system: openmm.System = None, fragmentIndexes: list = None) -> tuple:
    """
    Generate a CCS bias variable.

    OpenMM cannot calculate CCS with analytic gradients, so a collective variable (CV) standing in for
    CCS is biased, chosen by "proxy":

        "SMS" (default)
            Predicted CCS in Angstrom^2 from the scaled macroscopic sphere model of Kulesza et al.
            (J. Phys. Chem. B 2018, 122, 8317): CCS = CCSref + C * (1/r1Ref - 1/r1), r1 = sqrt(5/3) Rg,
            with a smooth hard-sphere floor at r1 = rHS (see build_predicted_ccs_force). It is anchored to
            the ShadowScreen CCS of the starting structure. Because the CV is in CCS units, the CCS window is
            enforced by harmonic walls on the CV and Gaussians are deposited as in standard well-tempered
            metadynamics, so freeEnergy.csv is a free energy profile along (predicted) CCS.
            minValue / maxValue / biasWidth are in Angstrom^2 and default to the CCS window +/- 5 biasWidths
            and 1% of the starting CCS. ShadowScreen is still run every "interval" depositions, to log the
            prediction against the real CCS and to suggest a better slope at the end of the run.
        "RG"
            Radius of gyration of the selected atoms (Angstrom). minValue / maxValue / biasWidth are in
            Angstrom, defaulting to 0.8 x Rg0, 3.0 x Rg0 and 0.04 x Rg0 (Rg0 = starting Rg).
        "CN"
            Long-range (|i-j| >= longRangeSeparation, or different chains) native coordination number.
            minValue / maxValue / biasWidth are in CN units, defaulting to 0, 1.2 x CN0 and (required).
            CAUTION: in vacuum, native contacts are replaced by non-native ones as the protein collapses,
            so CN can fall to ~0 with no change in CCS. CN also cannot drive compaction beyond tightening
            native contacts. Use only when native-contact loss is the quantity of interest.

    For the RG and CN proxies, every "interval" Gaussian depositions the CCS of the current frame is
    calculated with ShadowScreen and compared with the CCS window. Outside the window, Gaussians are
    deposited offset from the current CV so that the bias pushes the CCS back into the window
    (see CCSMetadynamics). Because those Gaussians are not centred on the current CV, freeEnergy.csv is
    not a valid free energy estimate for RG / CN, and the sampled ensemble cannot be reweighted.

    For all proxies, local native contacts (minSequenceSeparation <= |i-j| < longRangeSeparation) are not
    biased. Instead a collective one-sided wall keeps the fraction of native local contacts (QLocal) above
    "localFloor", so the protein can open up but cannot lose local order wholesale.

    Parameters
    ----------
    bias : dict
        The bias dictionary. Keys:
            proxy (str, "SMS", "RG" or "CN", default "SMS") - CV that is biased (see above)
            minValue, maxValue, biasWidth                   - CV range and Gaussian width (units depend on proxy)
            All optional COORDINATION keys (used for the local-order wall, and for the CN proxy)
            longRangeSeparation (int, default 8)            - sequence separation splitting local / long-range contacts
            protectLocalOrder (bool, default True)          - add the collective wall on local native contacts
            localFloor (float, 0-1, default 0.8)            - QLocal below which the wall switches on
            localK (float, kJ/mol, default 10000)           - wall force constant, E = 0.5*localK*(localFloor - QLocal)^2
        CCS settings are read from the "ccsInfo" dictionary:
            ccsRange (list of 2 floats, Angstrom^2)         - [minCCS, maxCCS] window to explore
            targetCCS (float, Angstrom^2)                   - CCS to steer towards (if ccsRange not given)
            tolerance (float, Angstrom^2, default 3% of targetCCS) - window is targetCCS +/- tolerance
            interval (int, default 10)                      - Gaussian depositions between CCS calculations
            gaussianOffset (float, default 1.0)             - RG / CN only: Gaussian offset from current CV, in biasWidths
            gas (str, default "N2")                         - ShadowScreen probe gas, "N2" or "He"
            model (str, default "AA")                       - ShadowScreen model, "AA" or "CG"
            rotations (int, default 1000)                   - ShadowScreen rotations
            resolution (float, Angstrom, default 0.5)       - ShadowScreen grid resolution
        SMS only, also in "ccsInfo":
            slope (float, Angstrom^3)                       - C in CCS = CCSref + C (1/r1Ref - 1/r1). Default:
                                                              sMS slope chi*pi*rHS^3 with chi set by the starting CCS
            calibrationPdbs (list of str)                   - extra structures of the same system (same atoms, e.g.
                                                              unfolded frames from an earlier run): the slope is
                                                              fitted to their ShadowScreen CCS (two-point approximation)
            hardSphereScale (float, default 0.85)           - a in rHS = (a sum r_vdW^3)^(1/3)
            wallK (float, kJ/mol/A^4, default 0.1)          - CCS window walls, E = 0.5*wallK*(distance outside window)^2,
                                                              0 removes the walls
            rampFraction (float, 0-1, default 0.25)         - if the starting CCS is outside the window, the walls move
                                                              from it to the window over this fraction of the step
            fragments (list of 2 selections)                - dissociation-aware predictor for a dimer (eqs 14-15)
            dissociationDistance (float, Angstrom)          - centre-of-mass distance where the switch is 0.5.
                                                              Default: starting distance + half the smaller fragment r1
            dissociationSharpness (float, 1/Angstrom, default 1.0) - steepness of the switch
    atomCoords : list
        The coordinates of all atoms in the system.
    atomIndexes : list
        The indexes of the selected atoms (Rg / coordination number).
    topology : app.Topology
        The system topology.
    varIndex : int
        Index of this bias variable in the list given to Metadynamics.
    system : openmm.System
        The system, the local-order and CCS window walls are added to it (skipped if None).
    fragmentIndexes : list, optional
        SMS only: atom indexes of the two fragments (from ccsInfo fragments), for the dissociation-aware predictor.

    Returns
    -------
    ccsBiasVariable : metadynamics.BiasVariable
        The proxy bias variable.
    bias : dict
        The updated bias dictionary.
    ccsSteering : CCSSteering
        Calculates CCS during the run (and sets the direction of the bias for RG / CN).
    """
    proxy, longRangeSeparation = read_ccs_proxy_settings(bias)
    positionsNm: np.ndarray = positions_to_nm(atomCoords)

    # Water and ions (droplets, solvent boxes) are not part of the analyte: leave them out of Rg / contacts
    soluteIndexes: list = solute_atom_indexes(topology)
    if soluteIndexes is not None:
        soluteSet: set = set(soluteIndexes)
        nSelected: int = len(atomIndexes)
        atomIndexes = [i for i in atomIndexes if int(i) in soluteSet]
        fragmentIndexes = [[i for i in fragment if int(i) in soluteSet] for fragment in fragmentIndexes] if fragmentIndexes else fragmentIndexes
        if len(atomIndexes) < nSelected:
            drLogger.log_info(f"CCS bias: {nSelected - len(atomIndexes)} water / ion atoms removed from the bias selection", True)
        if len(atomIndexes) < 2:
            raise CCSConfigError("CCS bias: the selection contains fewer than 2 solute (non-water, non-ion) atoms")

    # Protected, not biased: local native contacts (anti random-coil wall)
    localOrderForce: openmm.CustomCVForce = None
    if bias["protectLocalOrder"] and system is not None:
        localOrderForce = add_ccs_local_order_wall(bias, atomCoords, atomIndexes, topology, system, longRangeSeparation)

    # CCS of the starting structure: sets the starting direction, and anchors the SMS predictor
    ccsSteering: CCSSteering = init_ccs_steering(bias, topology, positionsNm, varIndex, proxy, localOrderForce)

    if proxy == "SMS":
        proxyForce, minValue, maxValue, biasWidth, initialCV, cvScale, cvUnit = build_ccs_sms_proxy(
            bias, positionsNm, atomIndexes, topology, ccsSteering, system, fragmentIndexes)
    elif proxy == "RG":
        proxyForce, minValue, maxValue, biasWidth, initialCV, cvScale, cvUnit = build_ccs_rg_proxy(bias, positionsNm, atomIndexes)
    else:
        proxyForce, minValue, maxValue, biasWidth, initialCV, cvScale, cvUnit = build_ccs_cn_proxy(
            bias, atomCoords, atomIndexes, topology, longRangeSeparation)
    ccsSteering.cvScale = cvScale

    check_ccs_bias_width(bias, proxy, cvUnit)

    ccsBiasVariable: metadynamics.BiasVariable = metadynamics.BiasVariable(
        force=proxyForce,
        minValue=minValue,
        maxValue=maxValue,
        biasWidth=biasWidth,
        periodic=False)
    bias.update({"periodic": False})
    bias.update({"initialValue": round(initialCV, 3)})
    bias.update({"initialCCS": round(ccsSteering.ccs, 1)})
    return ccsBiasVariable, bias, ccsSteering
########################################################################################################
def read_ccs_proxy_settings(bias: dict) -> tuple:
    """
    Check the CCS proxy and fill in the proxy, longRangeSeparation and protectLocalOrder defaults in the bias dictionary.

    Returns
    -------
    proxy : str
        "SMS", "RG" or "CN".
    longRangeSeparation : int
        Sequence separation splitting local / long-range contacts.
    """
    proxy: str = str(bias.setdefault("proxy", DEFAULT_CCS_PROXY)).upper()
    if proxy not in CCS_PROXY_SIGNS:
        raise CCSConfigError(f"CCS bias proxy must be one of {list(CCS_PROXY_SIGNS)}, got '{bias['proxy']}'")
    bias["proxy"] = proxy
    longRangeSeparation: int = int(bias.setdefault("longRangeSeparation", 8))
    bias.setdefault("protectLocalOrder", True)
    return proxy, longRangeSeparation
########################################################################################################
def add_ccs_local_order_wall(bias: dict, atomCoords: list, atomIndexes: list, topology: app.Topology,
                             system: openmm.System, longRangeSeparation: int) -> openmm.CustomCVForce:
    """
    Add the collective wall on local native contacts (|i-j| < longRangeSeparation) to the system.

    Returns
    -------
    localOrderForce : openmm.CustomCVForce
        The wall, or None if there are no local native contacts.
    """
    localOrderForce: openmm.CustomCVForce = None
    localForce, localPairs, nativeLocalCN = build_coordination_force(
        bias, atomCoords, atomIndexes, topology, seqSepRange=(0, longRangeSeparation), allowEmpty=True)
    if localForce is None:
        drLogger.log_info("CCS bias: no local native contacts found, local-order wall not added", True)
    else:
        localOrderForce = add_local_order_floor(system, localForce, nativeLocalCN, bias)
        bias.update({"nLocalPairs": len(localPairs), "initialLocalCN": round(nativeLocalCN, 3)})
        drLogger.log_info(f"CCS bias: local-order wall on {len(localPairs)} local native pairs "
                          f"(|i-j| < {longRangeSeparation}, native local CN = {nativeLocalCN:.2f}, "
                          f"QLocal floor = {bias.get('localFloor', 0.8)}, k = {bias.get('localK', 10000.0)} kJ/mol)", True)
    return localOrderForce
########################################################################################################
def build_ccs_rg_proxy(bias: dict, positionsNm: np.ndarray, atomIndexes: list) -> tuple:
    """
    Build the RG proxy: radius of gyration of the selection (unweighted, as RGForce), in Angstrom.
    Fills in the minValue / maxValue / biasWidth defaults from the starting Rg.

    Returns
    -------
    tuple
        (proxyForce, minValue, maxValue, biasWidth, initialCV, cvScale, cvUnit)
    """
    selected: np.ndarray = positionsNm[np.asarray(atomIndexes, dtype=int)] * 10
    initialRg: float = float(np.sqrt(np.mean(np.sum((selected - selected.mean(axis=0))**2, axis=1))))
    bias.setdefault("minValue", round(0.8 * initialRg, 2))
    bias.setdefault("maxValue", round(3.0 * initialRg, 2))
    bias.setdefault("biasWidth", round(0.04 * initialRg, 3))
    proxyForce: openmm.Force = openmm.RGForce([int(i) for i in atomIndexes])
    minValue, maxValue, biasWidth = (bias[key] * unit.angstrom for key in ("minValue", "maxValue", "biasWidth"))
    initialCV, cvScale, cvUnit = initialRg, 10.0, "A"
    bias.update({"energy": "RG"})
    drLogger.log_info(f"CCS bias: proxy = RG of {len(atomIndexes)} atoms, starting Rg = {initialRg:.2f} A, "
                      f"Rg range = [{bias['minValue']}, {bias['maxValue']}] A, biasWidth = {bias['biasWidth']} A", True)
    return proxyForce, minValue, maxValue, biasWidth, initialCV, cvScale, cvUnit
########################################################################################################
def build_ccs_cn_proxy(bias: dict, atomCoords: list, atomIndexes: list, topology: app.Topology,
                       longRangeSeparation: int) -> tuple:
    """
    Build the CN proxy: long-range (|i-j| >= longRangeSeparation) native coordination number.
    Fills in the minValue / maxValue defaults from the starting CN.

    Returns
    -------
    tuple
        (proxyForce, minValue, maxValue, biasWidth, initialCV, cvScale, cvUnit)
    """
    proxyForce, pairs, initialCV = build_coordination_force(
        bias, atomCoords, atomIndexes, topology, seqSepRange=(longRangeSeparation, np.inf))
    bias.setdefault("minValue", 0)
    bias.setdefault("maxValue", round(1.2 * initialCV, 2))
    minValue, maxValue, biasWidth = bias["minValue"], bias["maxValue"], bias["biasWidth"]
    cvScale, cvUnit = 1.0, ""
    bias.update({"energy": proxyForce.getEnergyFunction(), "nPairs": len(pairs)})
    drLogger.log_info(f"CCS bias: proxy = CN of {len(pairs)} long-range residue pairs (|i-j| >= {longRangeSeparation}), "
                      f"starting long-range coordination number = {initialCV:.2f}, "
                      f"CN range = [{bias['minValue']}, {bias['maxValue']}]", True)
    drLogger.log_info("WARNING: CN proxy - in vacuum native contacts are replaced by non-native ones, so CN can fall "
                      "to ~0 with no change in CCS. Use proxy: RG unless native-contact loss is what you want to bias.", True)
    return proxyForce, minValue, maxValue, biasWidth, initialCV, cvScale, cvUnit
########################################################################################################
def build_sms_predictor(topology: app.Topology, positionsA: np.ndarray, atomIndexes: list,
                        ccsRef: float, hardSphereScale: float) -> dict:
    """
    sMS predictor for one set of atoms, anchored so that it returns ccsRef for the starting structure.
    The default slope is the paper's C = chi * pi * rHS^3 (eq 11), with chi set by the anchor.
    """
    rg0: float = radius_of_gyration(positionsA, atomIndexes)
    rHS: float = hard_sphere_radius(topology, atomIndexes, hardSphereScale)
    r1Ref: float = float(sms_effective_radius(rg0, rHS))
    chi: float = ccsRef / (np.pi * rHS ** 2 * (2 - rHS / r1Ref))
    return {"atomIndexes": [int(i) for i in atomIndexes], "rg0": rg0, "rHS": rHS, "r1Ref": r1Ref,
            "ccsRef": float(ccsRef), "chi": float(chi), "slope": float(chi * np.pi * rHS ** 3)}
########################################################################################################
def fit_sms_slope(predictor: dict, calibrationPdbs: list, topology: app.Topology, ccsSteering: CCSSteering) -> float:
    """
    Fit the slope C of an anchored sMS predictor to the ShadowScreen CCS of calibration structures
    (least squares through the starting structure: the two-point approximation of Kulesza et al. 2018, eqs 9-10).
    """
    xValues, yValues, rgValues = [], [], []
    for calibrationPdb in calibrationPdbs:
        if not p.isfile(str(calibrationPdb)):
            raise CCSConfigError(f"CCS bias: calibration PDB not found: {calibrationPdb}")
        positionsA: np.ndarray = np.asarray(app.PDBFile(str(calibrationPdb)).getPositions(asNumpy=True).value_in_unit(unit.angstrom))
        if len(positionsA) != topology.getNumAtoms():
            raise CCSConfigError(f"CCS bias: calibration PDB {calibrationPdb} has {len(positionsA)} atoms, the system has "
                                 f"{topology.getNumAtoms()}. Use whole-system structures with the same atoms (e.g. the end-point "
                                 "PDB of an earlier step of this system).")
        rg: float = radius_of_gyration(positionsA, predictor["atomIndexes"])
        ## same atoms as during the run (solute only)
        ccs: float = ccsSteering.calculate_ccs(positionsA * 0.1 * unit.nanometer)
        xValues.append(1.0 / predictor["r1Ref"] - 1.0 / float(sms_effective_radius(rg, predictor["rHS"])))
        yValues.append(ccs - predictor["ccsRef"])
        rgValues.append(rg)
    xValues, yValues = np.array(xValues), np.array(yValues)
    if np.max(np.abs(np.array(rgValues) / predictor["rg0"] - 1)) < 0.05:
        raise CCSConfigError("CCS bias: calibration structures must differ in Rg from the starting structure by more than 5% "
                             f"(starting Rg = {predictor['rg0']:.2f} A, calibration Rg = {[round(rg, 2) for rg in rgValues]} A)")
    slope: float = float(np.sum(xValues * yValues) / np.sum(xValues ** 2))
    if slope <= 0:
        raise CCSConfigError(f"CCS bias: the slope fitted to calibrationPdbs is not positive ({slope:.1f}): "
                             "CCS does not grow with Rg across these structures")
    ## kept as (x, CCS) so that the on-the-fly refit (adaptiveSlope) also uses them
    ccsSteering.calibrationSamples = [(float(x), float(y + predictor["ccsRef"])) for x, y in zip(xValues, yValues)]
    for calibrationPdb, rg, x, y in zip(calibrationPdbs, rgValues, xValues, yValues):
        drLogger.log_info(f"CCS bias calibration: {p.basename(str(calibrationPdb))}: Rg = {rg:.2f} A, "
                          f"CCS = {y + predictor['ccsRef']:.1f} A^2, fitted prediction = {predictor['ccsRef'] + slope * x:.1f} A^2", True)
    return slope
########################################################################################################
def build_sms_fragments(fragmentIndexes: list, topology: app.Topology, positionsNm: np.ndarray, masses: np.ndarray,
                        ccsSteering: CCSSteering, ccsInfo: dict, hardSphereScale: float) -> tuple:
    """
    sMS predictors for the two fragments of a dimer (each anchored to its own ShadowScreen CCS) and the
    dissociation switch on their centre-of-mass distance (Kulesza et al. 2018, eqs 14-15).

    Returns
    -------
    fragments : list
        The two fragment predictors.
    switch : dict
        {"distance": d0 (Angstrom), "sharpness": b (1/Angstrom)}.
    """
    if len(fragmentIndexes) != 2:
        raise CCSConfigError(f"CCS bias: fragments must contain exactly 2 selections, got {len(fragmentIndexes)}")
    positionsA: np.ndarray = positionsNm * 10
    fragments: list = []
    for indexes in fragmentIndexes:
        if len(indexes) < 2:
            raise CCSConfigError("CCS bias: each fragment selection must match at least 2 atoms")
        fragmentCCS: float = ccsSteering.calculate_ccs(positionsNm * unit.nanometer, indexes)
        fragments.append(build_sms_predictor(topology, positionsA, indexes, fragmentCCS, hardSphereScale))
    startDistance: float = centre_of_mass_distance(positionsA, fragments[0]["atomIndexes"], fragments[1]["atomIndexes"], masses)
    switch: dict = {
        "distance": float(ccsInfo.get("dissociationDistance",
                                      startDistance + 0.5 * min(fragments[0]["r1Ref"], fragments[1]["r1Ref"]))),
        "sharpness": float(ccsInfo.get("dissociationSharpness", 1.0)),
    }
    startSwitch: float = dissociation_switch(startDistance, switch)
    drLogger.log_info(f"CCS bias: dissociation-aware predictor, fragment CCS = {fragments[0]['ccsRef']:.1f} / "
                      f"{fragments[1]['ccsRef']:.1f} A^2, centre-of-mass distance = {startDistance:.2f} A, "
                      f"switch midpoint = {switch['distance']:.2f} A, sharpness = {switch['sharpness']} /A, "
                      f"starting switch = {startSwitch:.3f} (1 = bound)", True)
    if startSwitch < 0.95:
        drLogger.log_info("WARNING: CCS bias: the starting structure is not fully 'bound' by the dissociation switch, "
                          "so the predicted starting CCS is not anchored to ShadowScreen. Increase dissociationDistance "
                          "or dissociationSharpness.", True)
    return fragments, switch
########################################################################################################
def adaptive_ratio_floor(ccsRef: float, minCCS: float, maxCCS: float, minValue: float, maxValue: float) -> float:
    """
    Smallest slope ratio s for which the CCS window still lies inside the metadynamics grid along y:
    in y the window is CCSref + (window - CCSref) / s, so it widens as s falls.
    """
    floor: float = 0.0
    for edge in (minCCS, maxCCS):
        if edge > ccsRef and maxValue > ccsRef:
            floor = max(floor, (edge - ccsRef) / (maxValue - ccsRef))
        elif edge < ccsRef and minValue < ccsRef:
            floor = max(floor, (ccsRef - edge) / (ccsRef - minValue))
    return float(min(max(floor, 0.1), 1.0))
########################################################################################################
def warn_if_sms_selection_is_sparse(topology: app.Topology, atomIndexes: list) -> None:
    """
    rHS of the SMS predictor is built from the van der Waals volumes of the selected atoms, so a sparse
    selection (e.g. CA atoms only) gives a hard sphere that is far too small and a slope that is far too shallow.
    """
    atoms: list = list(topology.atoms())
    nResidues: int = len({atoms[int(i)].residue for i in atomIndexes})
    if nResidues > 0 and len(atomIndexes) / nResidues < 5:
        drLogger.log_info(f"WARNING: CCS bias: the selection has {len(atomIndexes) / nResidues:.1f} atoms per residue. The SMS "
                          "predictor builds the hard sphere from atomic volumes: select every atom of the protein "
                          "(keyword: protein), not e.g. CA atoms only.", True)
########################################################################################################
def build_ccs_sms_proxy(bias: dict, positionsNm: np.ndarray, atomIndexes: list, topology: app.Topology,
                        ccsSteering: CCSSteering, system: openmm.System, fragmentIndexes: list = None) -> tuple:
    """
    Build the SMS proxy: predicted CCS (Angstrom^2), anchored to the ShadowScreen CCS of the starting structure.
    Fills in the minValue / maxValue / biasWidth defaults and adds the CCS window walls to the system.

    Returns
    -------
    tuple
        (proxyForce, minValue, maxValue, biasWidth, initialCV, cvScale, cvUnit)
    """
    ccsInfo: dict = bias["ccsInfo"]
    positionsA: np.ndarray = positionsNm * 10
    hardSphereScale: float = float(ccsInfo.get("hardSphereScale", SMS_HARD_SPHERE_SCALE))
    masses: np.ndarray = np.array([atom.element.mass.value_in_unit(unit.dalton) if atom.element is not None else 0.0
                                   for atom in topology.atoms()])

    full: dict = build_sms_predictor(topology, positionsA, atomIndexes, ccsSteering.ccs, hardSphereScale)
    defaultSlope: float = full["slope"]
    if ccsInfo.get("slope") is not None:
        full["slope"], slopeSource = float(ccsInfo["slope"]), "ccsInfo slope"
    elif ccsInfo.get("calibrationPdbs"):
        full["slope"] = fit_sms_slope(full, list(ccsInfo["calibrationPdbs"]), topology, ccsSteering)
        slopeSource = f"fitted to {len(ccsInfo['calibrationPdbs'])} calibration structure(s)"
    else:
        slopeSource = "sMS default, chi*pi*rHS^3"
    model: dict = {"full": full, "fragments": None}
    if fragmentIndexes:
        model["fragments"], model["switch"] = build_sms_fragments(fragmentIndexes, topology, positionsNm, masses,
                                                                  ccsSteering, ccsInfo, hardSphereScale)
    ccsSteering.predictor = model
    ccsSteering.masses = masses
    ccsSteering.bias = bias
    ## on-the-fly slope refitting: the dissociation-aware predictor has several slopes, so it keeps them fixed
    ccsSteering.adaptive = bool(ccsInfo.get("adaptiveSlope", True)) and model["fragments"] is None
    if model["fragments"] is not None and ccsInfo.get("adaptiveSlope", False):
        drLogger.log_info("WARNING: CCS bias: adaptiveSlope is not available with fragments, the slopes stay fixed", True)
    warn_if_sms_selection_is_sparse(topology, atomIndexes)

    initialCCS: float = predict_ccs_from_positions(model, positionsA, masses)
    ## CCS range the predictor can reach: flat below r1 = rHS (hard-sphere floor), saturates as r1 -> infinity
    ccsFloor: float = float(sms_predict(0.0, full))
    ccsCeiling: float = full["ccsRef"] + full["slope"] / full["r1Ref"]
    if model["fragments"] is not None:
        ccsCeiling = max(ccsCeiling, sum(frag["ccsRef"] + frag["slope"] / frag["r1Ref"] for frag in model["fragments"]))
    drLogger.log_info(f"CCS bias: proxy = SMS predicted CCS of {len(atomIndexes)} atoms (Kulesza et al. 2018), "
                      f"Rg0 = {full['rg0']:.2f} A, r1 = {full['r1Ref']:.2f} A, rHS = {full['rHS']:.2f} A, chi = {full['chi']:.3f}, "
                      f"slope = {full['slope']:.0f} A^3 ({slopeSource}; sMS default {defaultSlope:.0f}), "
                      f"predicted CCS range = [{ccsFloor:.1f}, {ccsCeiling:.1f}] A^2", True)
    if ccsSteering.maxCCS >= ccsCeiling:
        if not ccsSteering.adaptive:
            raise CCSConfigError(f"CCS bias: the SMS predictor saturates at {ccsCeiling:.1f} A^2, below the top of the CCS window "
                                 f"({ccsSteering.maxCCS:.1f} A^2). Give a larger slope (or calibrationPdbs), or use proxy: RG.")
        drLogger.log_info(f"WARNING: CCS bias: with the starting slope the SMS predictor saturates at {ccsCeiling:.1f} A^2, below the "
                          f"top of the CCS window ({ccsSteering.maxCCS:.1f} A^2): the window can only be reached if the refitted "
                          "slope is larger. Give calibrationPdbs or a larger slope to be sure.", True)
    if ccsSteering.minCCS < ccsFloor:
        drLogger.log_info(f"WARNING: CCS bias: the CCS window starts below the hard-sphere floor of the SMS predictor "
                          f"({ccsFloor:.1f} A^2): the CV cannot push the CCS that low. Lower hardSphereScale, or use proxy: RG.", True)

    bias.setdefault("biasWidth", round(0.01 * ccsSteering.ccs, 1))
    biasWidth: float = float(bias["biasWidth"])
    ## the grid is along the starting predictor y. With adaptiveSlope it is widened, so that the CCS window still
    ## fits inside it (in y) if the refitted slope is smaller than the starting one (down to ADAPTIVE_GRID_RATIO)
    ccsRef: float = full["ccsRef"]
    gridScale: float = 1.0 / ADAPTIVE_GRID_RATIO if ccsSteering.adaptive else 1.0
    lowEdge: float = min(ccsSteering.minCCS, initialCCS)
    highEdge: float = max(ccsSteering.maxCCS, initialCCS)
    lowEdge = ccsRef - gridScale * (ccsRef - lowEdge) if lowEdge < ccsRef else lowEdge
    highEdge = ccsRef + gridScale * (highEdge - ccsRef) if highEdge > ccsRef else highEdge
    bias.setdefault("minValue", round(max(lowEdge - 5 * biasWidth, 0.5 * ccsFloor), 1))
    bias.setdefault("maxValue", round(min(highEdge + 5 * biasWidth, ccsCeiling), 1))
    if ccsSteering.adaptive:
        ccsSteering.slopeRatioRange = (adaptive_ratio_floor(ccsRef, ccsSteering.minCCS, ccsSteering.maxCCS,
                                                            float(bias["minValue"]), float(bias["maxValue"])),
                                       ADAPTIVE_MAX_RATIO)
        drLogger.log_info(f"CCS bias: adaptiveSlope on, the slope is refitted to the ShadowScreen CCS during the run once there "
                          f"are {ccsSteering.adaptiveMinSamples} CCS checks spanning {100 * ADAPTIVE_MIN_SPREAD:.0f}% of the "
                          f"starting CCS (slope kept between {ccsSteering.slopeRatioRange[0]:.2f}x and "
                          f"{ccsSteering.slopeRatioRange[1]:.1f}x the starting slope)", True)
    if float(bias["minValue"]) > min(ccsSteering.minCCS, initialCCS) or float(bias["maxValue"]) < max(ccsSteering.maxCCS, initialCCS):
        drLogger.log_info(f"WARNING: CCS bias: the metadynamics grid [{bias['minValue']}, {bias['maxValue']}] A^2 does not cover "
                          f"the starting CCS and the CCS window: no bias is deposited outside the grid.", True)

    wallK: float = float(ccsInfo.get("wallK", 0.1))
    if wallK > 0 and system is not None:
        add_ccs_window_walls(system, model, ccsSteering, wallK, initialCCS, float(ccsInfo.get("rampFraction", 0.25)))

    bias.update({"energy": "SMS predicted CCS", "rHS": round(full["rHS"], 3), "chi": round(full["chi"], 4),
                 "slope": round(full["slope"], 1), "slopeSource": slopeSource, "adaptiveSlope": ccsSteering.adaptive})
    return (build_predicted_ccs_force(model), float(bias["minValue"]), float(bias["maxValue"]), biasWidth,
            initialCCS, 1.0, "A^2")
########################################################################################################
def add_ccs_window_walls(system: openmm.System, model: dict, ccsSteering: CCSSteering, wallK: float,
                         initialCCS: float, rampFraction: float) -> openmm.CustomCVForce:
    """
    Add harmonic walls on the predicted CCS at the edges of the CCS window:

        E = 0.5 * wallK * (max(0, lower - CCS)^2 + max(0, CCS - upper)^2)

    If the starting CCS is outside the window, the wall on that side starts at the starting CCS and
    moves to the window edge over rampFraction of the step (CCSMetadynamics.update_walls), so that the
    protein is not hit by a large force at the start.
    """
    lowerName, upperName = f"ccsWallLower{ccsSteering.varIndex}", f"ccsWallUpper{ccsSteering.varIndex}"
    ratioName: str = f"ccsSlopeRatio{ccsSteering.varIndex}"
    ccsRef: float = model["full"]["ccsRef"]
    wallStart: tuple = (min(ccsSteering.minCCS, initialCCS), max(ccsSteering.maxCCS, initialCCS))
    ## y is the starting predictor (the biased CV), ccs the current prediction with the refitted slope
    wallForce: openmm.CustomCVForce = openmm.CustomCVForce(
        f"0.5*{wallK:.6f}*(max(0, {lowerName} - ccs)^2 + max(0, ccs - {upperName})^2); "
        f"ccs = {ccsRef:.6f} + {ratioName}*(y - {ccsRef:.6f})")
    wallForce.addGlobalParameter(lowerName, wallStart[0])
    wallForce.addGlobalParameter(upperName, wallStart[1])
    wallForce.addGlobalParameter(ratioName, 1.0)
    wallForce.addCollectiveVariable("y", build_predicted_ccs_force(model))
    ccsSteering.slopeRatioParameter = ratioName
    wallForce.setName("CCSWindowWalls")
    system.addForce(wallForce)
    ccsSteering.wallForce = wallForce
    ccsSteering.wallParameters = (lowerName, upperName)
    ccsSteering.wallStart = wallStart
    ccsSteering.wallPositions = wallStart
    ccsSteering.rampFraction = min(max(rampFraction, 0.0), 1.0)
    drLogger.log_info(f"CCS bias: CCS window walls, k = {wallK} kJ/mol/A^4, at [{wallStart[0]:.1f}, {wallStart[1]:.1f}] A^2"
                      + (f", moving to [{ccsSteering.minCCS:.1f}, {ccsSteering.maxCCS:.1f}] A^2 over the first "
                         f"{100 * ccsSteering.rampFraction:.0f}% of the step"
                         if wallStart != (ccsSteering.minCCS, ccsSteering.maxCCS) else ""), True)
    return wallForce
########################################################################################################
def check_ccs_bias_width(bias: dict, proxy: str, cvUnit: str) -> None:
    """
    Raise CCSConfigError if biasWidth is more than a third of the CV range:
    such a Gaussian cannot steer (and usually means CN-sized widths on an Rg proxy).
    """
    cvRange: float = float(bias["maxValue"]) - float(bias["minValue"])
    if float(bias["biasWidth"]) > cvRange / 3:
        raise CCSConfigError(f"CCS bias: biasWidth = {bias['biasWidth']} {cvUnit} is more than a third of the {proxy} range "
                         f"[{bias['minValue']}, {bias['maxValue']}] {cvUnit}. biasWidth is in {proxy} units "
                         f"({ {'SMS': 'Angstrom^2', 'RG': 'Angstrom'}.get(proxy, 'CN') }); remove it to use the default.")
########################################################################################################
def init_ccs_steering(bias: dict, topology: app.Topology, positionsNm: np.ndarray, varIndex: int, proxy: str,
                      localOrderForce: openmm.CustomCVForce) -> CCSSteering:
    """
    Create the CCSSteering for a CCS bias and set its starting direction from the CCS of the starting structure.
    """
    # Native secondary structure, only used to report how much is retained (SSRetained in ccsSteering.csv)
    nativeSS: np.ndarray = compute_secondary_structure(topology, positionsNm, atomIndexes=solute_atom_indexes(topology))
    ccsSteering: CCSSteering = CCSSteering(varIndex, topology, bias["ccsInfo"], nativeSS, proxy=proxy)
    ccsSteering.localOrderForce = localOrderForce

    # Set the starting direction from the starting structure
    ccsSteering.update(positionsNm * unit.nanometer)
    drLogger.log_info(f"CCS bias: starting CCS ({ccsSteering.model}, {ccsSteering.gas}) = {ccsSteering.ccs:.1f} A^2, "
                      f"CCS window = [{ccsSteering.minCCS:.1f}, {ccsSteering.maxCCS:.1f}] A^2, starting direction = {ccsSteering.direction:+d}", True)
    if proxy == "CN" and ccsSteering.ccs > ccsSteering.maxCCS:
        drLogger.log_info("WARNING: CN proxy asked to compact. Native CN can only tighten native contacts (capped at maxValue), "
                          "gas-phase compaction forms non-native contacts. Use proxy: RG to steer to a CCS below the starting CCS.", True)
    if ccsSteering.steer:
        drLogger.log_info("WARNING: CCS bias with an RG / CN proxy deposits off-centre Gaussians, freeEnergy.csv is not a "
                          "valid free energy estimate and the sampled ensemble cannot be reweighted. "
                          "Use proxy: SMS for a free energy profile along CCS.", True)
    return ccsSteering
########################################################################################################
class CCSMetadynamics(metadynamics.Metadynamics):
    """
    Metadynamics with CCS biases (SMS predicted CCS, Rg or native CN proxies).

    Every "interval" Gaussian depositions the CCS of the current frame is calculated with ShadowScreen.

    RG / CN proxies: each CCSSteering sets a direction from the CCS. Until the next CCS calculation,
    Gaussians on that variable are centred "gaussianOffset" biasWidths on the opposite side of the
    current CV, so the bias pushes the CV (and therefore CCS) back into the CCS window. Inside the window
    Gaussians are centred on the current CV (standard metadynamics).

    SMS proxy: Gaussians are always centred (standard well-tempered metadynamics along the starting predictor y)
    and walls keep the predicted CCS in the window. With adaptiveSlope, each ShadowScreen CCS is added to a
    least-squares refit of the slope (see ADAPTIVE_*): the walls follow the refitted prediction and the free
    energy is reported along it. The prediction is summarised against ShadowScreen at the end of the run.
    """
    LOG_HEADER: str = ("Step,BiasIndex,Proxy,CV,CCS,MinCCS,MaxCCS,Direction,QLocal,SSRetained,"
                       "WallLower,WallUpper,PredictedCCS,Slope\n")

    def __init__(self, *args, ccsSteerings: list, ccsInterval: int = 10, ccsLogCsv: str = None,
                 nSteps: int = 0, **kwargs):
        super().__init__(*args, **kwargs)
        self.ccsSteerings: list = ccsSteerings
        self.ccsInterval: int = ccsInterval
        self.ccsLogCsv: str = ccsLogCsv
        self._nDeposited: int = 0
        self._logStarted: bool = False
        for steering in self.ccsSteerings:
            steering.rampSteps = int(round(steering.rampFraction * nSteps))

    def start_ccs_log(self, stepsDone: int = 0) -> None:
        """
        Start ccsSteering.csv. When resuming (stepsDone > 0) the rows up to stepsDone are kept, and for SMS biases the
        CCS samples and the refitted slope are restored from them, so that the walls carry on where they were.
        """
        self._logStarted = True
        if self.ccsLogCsv is None:
            return
        keptRows: list = []
        if stepsDone > 0 and p.isfile(self.ccsLogCsv):
            with open(self.ccsLogCsv) as f:
                lines: list = f.read().splitlines()
            if lines and lines[0] + "\n" == self.LOG_HEADER:
                keptRows = [line for line in lines[1:] if line and int(line.split(",")[0]) <= stepsDone]
        with open(self.ccsLogCsv, "w") as f:
            f.write(self.LOG_HEADER + "".join(row + "\n" for row in keptRows))
        steeringsByIndex: dict = {steering.varIndex: steering for steering in self.ccsSteerings if not steering.steer}
        for row in keptRows:
            fields: list = row.split(",")
            steering = steeringsByIndex.get(int(fields[1]))
            if steering is None:
                continue
            steering.samples.append((steering.cv_to_x(float(fields[3]) / steering.cvScale), float(fields[4])))
            if steering.adaptive and fields[13] != "nan":
                steering.slopeRatio = float(fields[13]) / steering.predictor["full"]["slope"]
                steering.lastLoggedRatio = steering.slopeRatio
        if keptRows:
            drLogger.log_info(f"CCS bias: restored {len(keptRows)} CCS checks from {p.basename(self.ccsLogCsv)}", True)

    def update_walls(self, context: openmm.Context) -> None:
        """
        Set the CCS window walls (SMS proxy) for the current step: they move linearly to the window during the ramp,
        and read the current slope ratio.
        """
        step: int = context.getStepCount()
        for steering in self.ccsSteerings:
            if steering.wallForce is None:
                continue
            progress: float = 1.0 if steering.rampSteps <= 0 else min(1.0, step / steering.rampSteps)
            lower: float = steering.wallStart[0] + progress * (steering.minCCS - steering.wallStart[0])
            upper: float = steering.wallStart[1] + progress * (steering.maxCCS - steering.wallStart[1])
            context.setParameter(steering.wallParameters[0], lower)
            context.setParameter(steering.wallParameters[1], upper)
            context.setParameter(steering.slopeRatioParameter, steering.slopeRatio)
            steering.wallPositions = (lower, upper)

    def _addGaussian(self, position, height, context):
        # Move the Gaussian against the direction we want the CV to go, so the bias pushes it that way (RG / CN only)
        shiftedCoordinates: list = list(position)
        for steering in self.ccsSteerings:
            if steering.steer:
                variable = self.variables[steering.varIndex]
                shiftedCoordinates[steering.varIndex] -= steering.direction * steering.offset * variable.biasWidth
        super()._addGaussian(shiftedCoordinates, height, context)

        self.update_walls(context)
        self._nDeposited += 1
        if self._nDeposited % self.ccsInterval == 0:
            self._update_ccs(position, context)

    def _update_ccs(self, position, context) -> None:
        """Calculate CCS of the current frame, update the direction of each CCS bias and refit SMS slopes."""
        if not self._logStarted:
            self.start_ccs_log()
        positions: unit.Quantity = context.getState(getPositions=True).getPositions()
        for steering in self.ccsSteerings:
            steering.update(positions)
            cv: float = float(position[steering.varIndex])
            if steering.localOrderForce is not None:
                localCN: float = steering.localOrderForce.getCollectiveVariableValues(context)[0]
                steering.qLocal = localCN / context.getParameter("cnLocalNative")
            predictedCCS, slope = float("nan"), float("nan")
            if steering.steer:
                self._check_cv_limit(steering, cv)
            else:
                steering.samples.append((steering.cv_to_x(cv), steering.ccs))
                if steering.adaptive:
                    self._refit_slope(steering, context)
                predictedCCS, slope = steering.predicted_ccs(cv), steering.current_slope()
                self._check_prediction_drift(steering, predictedCCS)
            if self.ccsLogCsv is not None:
                with open(self.ccsLogCsv, "a") as f:
                    f.write(f"{context.getStepCount()},{steering.varIndex},{steering.proxy},"
                            f"{cv * steering.cvScale:.4f},"
                            f"{steering.ccs:.2f},{steering.minCCS:.2f},{steering.maxCCS:.2f},{steering.direction},"
                            f"{steering.qLocal:.3f},{steering.ssRetained:.3f},"
                            f"{steering.wallPositions[0]:.2f},{steering.wallPositions[1]:.2f},"
                            f"{predictedCCS:.2f},{slope:.1f}\n")

    def _refit_slope(self, steering: CCSSteering, context: openmm.Context) -> None:
        """
        SMS with adaptiveSlope: least-squares slope through the starting structure, CCS - CCSref = C x, over all
        ShadowScreen CCS of the run (and calibrationPdbs). Applied once the CCS values have enough spread, limited to
        ADAPTIVE_MAX_CHANGE per refit and to slopeRatioRange.
        """
        samples: list = steering.calibrationSamples + steering.samples
        if len(samples) < steering.adaptiveMinSamples:
            return
        xValues, ccsValues = (np.array(values, dtype=float) for values in zip(*samples))
        ccsRef: float = steering.predictor["full"]["ccsRef"]
        if np.ptp(np.append(ccsValues, ccsRef)) < ADAPTIVE_MIN_SPREAD * ccsRef or np.sum(xValues ** 2) <= 0:
            return
        fittedRatio: float = float(np.sum(xValues * (ccsValues - ccsRef)) / np.sum(xValues ** 2)) / steering.predictor["full"]["slope"]
        newRatio: float = float(np.clip(fittedRatio, steering.slopeRatio * (1 - ADAPTIVE_MAX_CHANGE),
                                        steering.slopeRatio * (1 + ADAPTIVE_MAX_CHANGE)))
        newRatio = float(np.clip(newRatio, *steering.slopeRatioRange))
        if abs(newRatio - steering.slopeRatio) < 1e-6:
            return
        steering.slopeRatio = newRatio
        steering.nRefits += 1
        if steering.slopeRatioParameter is not None:
            context.setParameter(steering.slopeRatioParameter, newRatio)
        if abs(newRatio / steering.lastLoggedRatio - 1) >= 0.05 or newRatio in steering.slopeRatioRange:
            steering.lastLoggedRatio = newRatio
            drLogger.log_info(f"CCS bias {steering.varIndex} (SMS): slope refitted to {steering.current_slope():.0f} A^3 "
                              f"({newRatio:.2f}x the starting slope) from {len(samples)} CCS values"
                              + (" (at the limit allowed by the grid / slopeRatioRange)" if newRatio in steering.slopeRatioRange else ""),
                              True)

    def _check_prediction_drift(self, steering: CCSSteering, predictedCCS: float) -> None:
        """SMS proxy: warn if the predicted CCS is in the window but the ShadowScreen CCS keeps falling outside it."""
        predictedInside: bool = steering.minCCS <= predictedCCS <= steering.maxCCS
        if not predictedInside or steering.direction == 0:
            steering.nDrift = 0
            return
        steering.nDrift += 1
        if steering.nDrift == 5 or steering.nDrift % 50 == 0:
            drLogger.log_info(f"WARNING: CCS bias {steering.varIndex} (SMS): predicted CCS = {predictedCCS:.1f} A^2 is in the "
                              f"window but ShadowScreen CCS = {steering.ccs:.1f} A^2 is not ({steering.nDrift} CCS updates in a row). "
                              + ("The slope is being refitted; if this persists give calibrationPdbs."
                                 if steering.adaptive else
                                 "Calibrate the predictor: set ccsInfo slope (see the summary at the end of the step), give "
                                 "calibrationPdbs, or turn on adaptiveSlope."), True)

    def _check_cv_limit(self, steering: CCSSteering, cv: float) -> None:
        """Warn if the bias is pushing the CV against the edge of its range while CCS is still outside the window."""
        if steering.direction == 0:
            return
        variable = self.variables[steering.varIndex]
        margin: float = 0.02 * (variable.maxValue - variable.minValue)
        atLimit: bool = (cv - variable.minValue < margin) if steering.direction < 0 else (variable.maxValue - cv < margin)
        if not atLimit:
            return
        steering.nAtLimit += 1
        if steering.nAtLimit == 1 or steering.nAtLimit % 100 == 0:
            edge: str = "minValue" if steering.direction < 0 else "maxValue"
            drLogger.log_info(f"WARNING: CCS bias {steering.varIndex} ({steering.proxy}) is at its {edge} but CCS = "
                              f"{steering.ccs:.1f} A^2 is outside [{steering.minCCS:.1f}, {steering.maxCCS:.1f}] "
                              f"({steering.nAtLimit} CCS updates so far). The proxy cannot move CCS further"
                              f"{': switch to proxy RG' if steering.proxy == 'CN' else ': widen the range'}.", True)

    def ccs_free_energy(self, freeEnergy: np.ndarray) -> np.ndarray:
        """
        SMS, single bias variable: the free energy against the current predicted CCS, as (CCS, free energy) rows.
        The grid is along the starting predictor y; with a refitted slope it maps linearly onto CCS.
        Returns None for other cases.
        """
        if len(self.variables) != 1 or len(self.ccsSteerings) != 1 or self.ccsSteerings[0].steer:
            return None
        steering: CCSSteering = self.ccsSteerings[0]
        variable = self.variables[0]
        freeEnergy = np.asarray(freeEnergy.value_in_unit(unit.kilojoules_per_mole) if unit.is_quantity(freeEnergy) else freeEnergy)
        gridValues: np.ndarray = np.linspace(variable.minValue, variable.maxValue, len(freeEnergy))
        return np.column_stack([[steering.predicted_ccs(value) for value in gridValues], freeEnergy])

    def write_ccs_calibration_summary(self, outCsv: str) -> None:
        """
        SMS proxy: compare the predicted CCS with ShadowScreen over the run, write the samples to outCsv and log the
        error. With adaptiveSlope the final refitted slope is reported (and recorded in the bias dictionary with the
        CCS axis of the free energy); otherwise a refitted slope is suggested for the next run.
        """
        rows: list = []
        for steering in self.ccsSteerings:
            if steering.steer or len(steering.samples) == 0:
                continue
            full: dict = steering.predictor["full"]
            xValues, actual = (np.array(values, dtype=float) for values in zip(*steering.samples))
            startPredicted: np.ndarray = full["ccsRef"] + full["slope"] * xValues
            finalPredicted: np.ndarray = full["ccsRef"] + steering.current_slope() * xValues
            rows.extend((steering.varIndex, x, startPred, finalPred, act)
                        for x, startPred, finalPred, act in zip(xValues, startPredicted, finalPredicted, actual))

            def error_text(predicted: np.ndarray) -> str:
                relativeError: np.ndarray = (predicted - actual) / actual
                return f"{100 * np.mean(relativeError):+.1f}% mean, {100 * np.sqrt(np.mean(relativeError ** 2)):.1f}% RMS"

            message: str = (f"CCS bias {steering.varIndex} (SMS): {len(actual)} ShadowScreen checks, "
                            f"{100 * np.mean((actual >= steering.minCCS) & (actual <= steering.maxCCS)):.0f}% in the window. "
                            f"Predicted - ShadowScreen CCS with the starting slope ({full['slope']:.0f} A^3): {error_text(startPredicted)}")
            hasFragments: bool = steering.predictor.get("fragments") is not None
            if steering.adaptive:
                message += (f"; with the final refitted slope ({steering.current_slope():.0f} A^3, {steering.nRefits} refits): "
                            f"{error_text(finalPredicted)}. Set ccsInfo slope: {steering.current_slope():.0f} to start "
                            "from it next time")
            elif not hasFragments:
                ## a slope fitted to a few samples close to the starting CCS is noise: only suggest one with enough spread
                spread: bool = len(actual) >= 10 and np.ptp(actual) > ADAPTIVE_MIN_SPREAD * full["ccsRef"] and np.sum(xValues ** 2) > 0
                if not spread:
                    message += (". Too little spread in CCS (fewer than 10 checks, or spanning less than 5% of the starting CCS) "
                                "to refit the slope")
                else:
                    refitSlope: float = float(np.sum(xValues * (actual - full["ccsRef"])) / np.sum(xValues ** 2))
                    message += (f". Refitted slope = {refitSlope:.0f} A^3 ({error_text(full['ccsRef'] + refitSlope * xValues)}): "
                                f"set ccsInfo slope: {refitSlope:.0f} to use it in the next run")
            drLogger.log_info(message, True)
            if steering.bias is not None:
                variable = self.variables[steering.varIndex]
                steering.bias["finalSlope"] = round(steering.current_slope(), 1)
                ## the free energy grid is along the starting predictor: its range in current predicted CCS
                steering.bias["ccsAxisRange"] = [round(steering.predicted_ccs(variable.minValue), 1),
                                                 round(steering.predicted_ccs(variable.maxValue), 1)]
        if rows:
            np.savetxt(outCsv, np.array(rows), delimiter=",", comments="", fmt=["%d", "%.6f", "%.2f", "%.2f", "%.2f"],
                       header="BiasIndex,X,PredictedCCS_StartSlope,PredictedCCS_FinalSlope,ShadowScreenCCS")

########################################################################################################
def gen_rmsd_bias_variable(bias: dict, atomCoords: np.ndarray, atomIndexes: list) -> metadynamics.BiasVariable:
    """
    Generate a RMSD (Root Mean Square Deviation) bias variable.

    Parameters
    ----------
    bias : dict
        The bias dictionary containing the RMSD parameters.
    atomCoords : np.ndarray
        The coordinates of all atoms in the system.
    atomIndexes : list
        The indexes of the atoms involved in the RMSD calculation.

    Returns
    -------
    rmsdBiasVariable : openmm.RMSDForce
        The RMSD bias variable.
    """

    # Generate a RMSD bias force
    rmsdForce: openmm.RMSDForce = openmm.RMSDForce(atomCoords, atomIndexes)
    
    # Create a RMSD bias variable
    rmsdBiasVariable: metadynamics.BiasVariable = metadynamics.BiasVariable(
        force=rmsdForce,
        minValue = bias["minValue"] * unit.angstrom,
        maxValue = bias["maxValue"] * unit.angstrom,
        biasWidth = bias["biasWidth"] * unit.angstrom,
        periodic=False)
    bias.update({"periodic": False})
    bias.update({"energy": "RMSD"})
    return rmsdBiasVariable, bias


########################################################################################################
