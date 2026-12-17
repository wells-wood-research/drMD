## BASIC PYTHON LIBRARIES
import os
from os import path as p
import numpy as np

## OPENMM LIBRARIES
import openmm.app as app
import openmm as openmm
import  openmm.unit  as unit
from UtilitiesCloset import drImaging
## MDTRAJ LIBRARIES // DISABLE WARNINGS
import mdtraj 
import warnings
from mdtraj.utils.validation import TypeCastPerformanceWarning
warnings.filterwarnings("ignore", category=TypeCastPerformanceWarning)

## drMD LIBRARIES
from Surgery import drRestraints
from ExaminationRoom import drLogger, drCheckup
from UtilitiesCloset import drFixer, drSelector, drMethodsWriter

## CLEAN CODE
from typing import Optional, Dict, List, Any
from UtilitiesCloset.drCustomClasses import FilePath, DirectoryPath

###########################################################################################
def kelvin_number(temperature: Any) -> float:
    """Plain number of kelvin (for the methods log), whether temperature is a Quantity or a number"""
    value = temperature.value_in_unit(unit.kelvin) if unit.is_quantity(temperature) else temperature
    return int(value) if isinstance(value, float) and value.is_integer() else value
###########################################################################################
def initialise_simulation(prmtop: app.AmberPrmtopFile,
                           inpcrd: app.AmberInpcrdFile,
                             sim: Dict,
                               saveFile: FilePath,
                                 refPdb: FilePath,
                                   platform: str,
                                     hardwareInfo: Dict) -> openmm.System:
    """
    Create an openmm.System from a prmtop.

    Parameters
    ----------
    prmtop : app.Topology
        The topology of the system.

    Returns
    -------
    system : openmm.System
        The initialized system.

    """

    # Define the nonbonded method and cutoff.
    nonbondedMethod: openmm.NonbondedForce = app.PME
    nonbondedCutoff: unit.Quantity = 1 * unit.nanometer


    drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "nonbondedMethod", "PME")
    drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "nonbondedCutoff", nonbondedCutoff.value_in_unit(unit.nanometer))


    ## deal with heavy protons
    heavyProtons = sim.get("heavyProtons", False)
    if heavyProtons:
        drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "heavyProtons", True)
        protonMass = 1.00784 * 4 * unit.amu
        ## check to see if a large timestep has been used
        ## (energy minimisation steps have no timestep)
        timestep = sim.get("timestep")
        if unit.is_quantity(timestep) and timestep.value_in_unit(unit.femtoseconds) <= 2:
            drLogger.log_info("WARNING: Timestep is too small for heavy protons", True, True)
            drLogger.log_info("WARNING: Use more than 2 fs to get a faster simulation", True, True)

    else:
        protonMass = 1.00784 * unit.amu
        drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "heavyProtons", False)
 

    # Create the system.

    system: openmm.System = prmtop.createSystem(nonbondedMethod=nonbondedMethod,
                                                    nonbondedCutoff=nonbondedCutoff,
                                                    constraints=app.HBonds,
                                                    hydrogenMass=protonMass)
        
    
    ## use static temperature if specified, or use first value in temperatureRange to start with
    if "temperature" in sim:
        initailSimulationTemp = sim["temperature"]
        drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "temperature", kelvin_number(initailSimulationTemp))
    elif "temperatureRange" in sim:
        initailSimulationTemp = sim["temperatureRange"][0]
        drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "temperatureRange", f"{kelvin_number(sim['temperatureRange'][0])}-{kelvin_number(sim['temperatureRange'][-1])}")

    ## deal with any restraints
    system: openmm.System = drRestraints.restraints_handler(system, prmtop, inpcrd, sim, saveFile, refPdb)
    # add constant pressure force to system (makes this an NpT simulation)    
    if sim["simulationType"].upper() in ["NPT","META"]:
        ## starts at the first temperature; step_simulation updates it for temperatureRange steps
        system.addForce(openmm.MonteCarloBarostat(1*unit.bar, initailSimulationTemp))
        drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "barostat", "MonteCarloBarostat")

    ## setup an integrator
    if sim["simulationType"].upper() == "EM":
        integrator: openmm.Integrator = openmm.LangevinMiddleIntegrator(initailSimulationTemp,
                                                                  1/unit.picosecond,
                                                                  4*unit.femtosecond)
        drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "integrator", "LangevinMiddleIntegrator")
        drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "timeStep", "4 fs")
        drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "friction", "1 ps^-1")
    else:
        integrator: openmm.Integrator = openmm.LangevinMiddleIntegrator(initailSimulationTemp,
                                                                         1/unit.picosecond,
                                                                           sim["timestep"])
        drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "integrator", "LangevinMiddleIntegrator")
        drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "timeStep", f"{sim['timestep']}")
        drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "friction", "1 ps^-1")


    simulation: app.simulation.Simulation = app.simulation.Simulation(prmtop.topology, system, integrator, platform)
    

    return simulation , integrator

###########################################################################################
def process_sim_data(sim: Dict) -> Dict:
    """
    Reads simulation variables from config file and processes them.

    Parameters
    ----------
    sim : Dict
        Dictionary containing simulation variables.

    Returns
    -------
    sim : Dict
        Updated dictionary with processed simulation variables.
    """

    if "processed" in sim:
        return sim

    # Set up unit translator (units accepted by drConfigTriage.check_time_input, plus "us")
    timescale: Dict = {"fs":unit.femtoseconds,
                 "ps":unit.picoseconds,
                 "ns":unit.nanoseconds,
                 "us":unit.microseconds,
                 "ms":unit.milliseconds}

    def read_time(key: str) -> unit.Quantity:
        ## config problems raise ConfigError (not ValueError) so firstAid does not treat them as a crash
        try:
            value = sim[key]
            if unit.is_quantity(value):
                return value
            timeData = str(value).split()
            return float(timeData[0]) * timescale[timeData[1]]
        except (KeyError, IndexError, ValueError, TypeError) as error:
            raise drRestraints.ConfigError(
                f"Could not read '{key}' ({sim.get(key)!r}) in simulation step {sim.get('stepName')}: "
                f"expected the format \"10 ps\" with a unit in {list(timescale.keys())}") from error

    # Read timestep data and process it
    timestep: unit.Quantity = read_time("timestep")
    sim["timestep"] = timestep

    # Read duration data and process it
    duration: unit.Quantity = read_time("duration")
    sim["duration"] = duration

    # Read log interval data and process it (at least one step between reports)
    logInterval: unit.Quantity = read_time("logInterval")
    logIntervalInSteps: int = max(1, int(round(logInterval / timestep)))
    sim["logInterval"] = logIntervalInSteps

    # Calculate number of steps
    nSteps: int = int(round(duration / timestep))
    if nSteps < 1:
        raise drRestraints.ConfigError(f"duration {duration} is shorter than one timestep ({timestep}) in simulation step {sim.get('stepName')}")
    sim["nSteps"] = nSteps

    # Calculate number of log steps (every 500 steps)
    nLogSteps: int = round(nSteps / 500)
    sim["nLogSteps"] = nLogSteps

    # Process temperature (config gives plain numbers in kelvin)
    try:
        if "temperature" in sim:
            if not unit.is_quantity(sim["temperature"]):
                sim["temperature"] = float(sim["temperature"]) * unit.kelvin
        elif "temperatureRange" in sim:
            temperatures = [val if unit.is_quantity(val) else float(val) * unit.kelvin for val in sim["temperatureRange"]]
            if len(temperatures) == 0:
                raise ValueError("temperatureRange is empty")
            sim["temperatureRange"] = temperatures
    except (ValueError, TypeError) as error:
        raise drRestraints.ConfigError(f"Could not read temperature/temperatureRange in simulation step {sim.get('stepName')}: {error}") from error

    sim["processed"] = True
    return sim
###########################################################################################
def init_reporters(simDir: str,
                    nSteps: int,
                      reportInterval: int,
                        simulation: app.Simulation,
                          dcdAtomSelections: List[Dict],
                            refPdb: FilePath) -> app.Simulation:
    """
    Creates the simulation's reporters and attaches them to the simulation.
    Uses OpenMM StateDataReporter for temperature, volume and density and energies
    Uses mdtraj DCDReporter for trajectories (this enables atom selection to lower file sizes)

    Args:
        simDir (str): The directory where the simulation files will be saved.
        nSteps (int): The total number of simulation steps.
        reportInterval (int): The interval at which the reporters will report.
        simulation (app.Simulation): The simulation object the reporters are attached to.
        dcdAtomSelections (List[Dict]): Atom selections whose coordinates are written to the DCD trajectory.
        refPdb (FilePath): The reference PDB file used to resolve the atom selections.

    Returns:
        app.Simulation: The simulation object with the vitals, progress, trajectory and checkpoint reporters appended.

    The vitals and progress CSVs, the DCD trajectory (of the selected atoms only) and the checkpoint
    are all written to simDir every reportInterval steps.
    """
    ## as well as temperature, volume and density
    vitalsCsv = p.join(simDir, "vitals_report.csv")
    vitalsStateReporter: app.StateDataReporter = app.StateDataReporter(file = vitalsCsv, reportInterval = reportInterval, step = True,
                                            time = True, potentialEnergy = True, kineticEnergy = True,
                                            totalEnergy = True, temperature = True, volume = True,
                                            density = True)
    ## progresCsv gives you information on how long the simulation has been running and
    ## how long is left
    progressCsv: str = p.join(simDir, "progress_report.csv")
    progressStateReporter: app.StateDataReporter = app.StateDataReporter(file = progressCsv, progress = True, remainingTime = True,
                                            speed = True, elapsedTime = True, totalSteps = nSteps,
                                            reportInterval = reportInterval)
    ## dcdFile is the trajectory of the simulation
    dcdFile: str = p.join(simDir, "trajectory.dcd")
    ## get an subset of atoms that will have their trajectory saved
    dcdAtomIndexes = []
    for selection in dcdAtomSelections:
        dcdAtomIndexes.extend(drSelector.get_atom_indexes(selection["selection"], refPdb))
    # convert to numpy array
    dcdAtomIndexes = np.array(dcdAtomIndexes)
    ## create a mdtraj trajectory reporter
    dcdTrajectoryReporter: mdtraj.reporters.DCDReporter = mdtraj.reporters.DCDReporter(dcdFile,
                                                              reportInterval,
                                                              dcdAtomIndexes)
    ## chkFile works as a checkpoint so that the simulation can be resumed if something goes wrong
    chkFile: str = p.join(simDir, "checkpoint.chk")
    chkReporter: app.CheckpointReporter = app.CheckpointReporter(file = chkFile, reportInterval = reportInterval, writeState = False)
    reporters: dict = {"vitals":[vitalsStateReporter,vitalsCsv],
                        "progress": [progressStateReporter,progressCsv],
                        "trajectory": [dcdTrajectoryReporter, dcdFile],
                        "checkpoint": [chkReporter, chkFile]}
    for rep in reporters:
        simulation.reporters.append(reporters[rep][0])

    return  simulation
###########################################################################################
def load_simulation_state(simulation: app.Simulation, saveFile: FilePath,
                          inpcrd: Optional[app.AmberInpcrdFile] = None,
                          resetStepCount: bool = False) -> app.Simulation:
    """
    Load the simulation state from a checkpoint or XML file.

    Args:
        simulation (app.Simulation): The simulation object.
        saveFile (str): The path to the checkpoint or XML file.
        inpcrd (Optional[app.AmberInpcrdFile]): The input coordinates, used for positions and box vectors when no saveFile is given.
        resetStepCount (bool): If True, reset time and step count to zero after loading a .chk file.

    Returns:
        app.Simulation: The modified simulation object.

    This function loads the simulation state from a checkpoint or XML file.
    The function determines the file extension of the `saveFile` and calls
    the appropriate method to load the state.

    If the file extension is ".chk", the function calls the `loadCheckpoint`
    method of the simulation object.

    If the file extension is ".xml", the function calls the `loadState`
    method of the simulation object.
    """
    # Determine the file extension of the saveFile
    ## no saveFile (e.g. the first step is not an EM): start from the input coordinates
    if not saveFile:
        if inpcrd is None:
            raise ValueError("No saveFile or input coordinates given to load the simulation state from")
        simulation.context.setPositions(inpcrd.positions)
        if inpcrd.boxVectors is not None:
            simulation.context.setPeriodicBoxVectors(*inpcrd.boxVectors)
        simulation.context.setTime(0.0)
        simulation.context.setStepCount(0)
        return simulation
    saveFileExt: str = p.splitext(saveFile)[1]

    # Load the simulation state from a checkpoint file
    ## keep the time and step count so a resumed step only runs its remaining steps
    if saveFileExt == ".chk":
        simulation.loadCheckpoint(saveFile)
        ## a fresh step (e.g. firstAid EM from an exploded checkpoint) starts its own count at zero
        if resetStepCount:
            simulation.context.setTime(0.0)
            simulation.context.setStepCount(0)
    # Load the simulation state from an XML file
    ## this is the end of the previous step, so reset time and step count to zero
    elif saveFileExt == ".xml":
        simulation.loadState(saveFile)
        simulation.context.setTime(0.0)
        simulation.context.setStepCount(0)
    else:
        raise ValueError(f"Cannot load simulation state from {saveFile}: expected a .chk or .xml file")

    # Return the modified simulation object
    return simulation
###########################################################################################
@drLogger.monitor_progress_decorator()
# @drFirstAid.first_aid_handler()
@drCheckup.check_up_handler()
def run_molecular_dynamics(prmtop: app.AmberPrmtopFile,
                           inpcrd: app.AmberInpcrdFile,
                             sim: Dict,
                               saveFile: FilePath,
                                 outDir: FilePath,
                                   platform: openmm.Platform,
                                     refPdb: FilePath,
                                       config: Dict) -> FilePath:
    """
    Sets up and runs a molecular dynamics simulation
    Using either the isothermal-isobaric (NpT) or canonical (NVT) ensembles

    Args:
        prmtop (app.Topology): The topology of the system.  
        inpcrd (app.Topology): The coordinates of the system.
        sim (Dict): dictionary containing simulation parameters
        saveFile (str): The path to the checkpoint or XML file.
        outDir (str): The path to the output directory.
        platform (openmm.Platform): The simulation platform.
        refPdb (str): The path to the reference PDB file.
        config (Dict): Dictionary containing information for all simulations in this run
    """
    
    stepName = sim["stepName"]
    drLogger.log_info(f"Running {stepName} for {config['proteinInfo']['proteinName']}")
    protName = config["proteinInfo"]["proteinName"]
    sim = process_sim_data(sim)
    ## create simulation directory
    simDir: str = p.join(outDir, sim["stepName"])
    os.makedirs(simDir, exist_ok=True)

    drMethodsWriter.add_simulation_step_to_log(sim["stepName"])
    drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "simulationType", sim["simulationType"])
    drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "duration", str(sim["duration"]))

    ## initialise a new system from parameters
    hardwareInfo = config["hardwareInfo"]
    simulation, integrator = initialise_simulation(prmtop, inpcrd, sim, saveFile, refPdb, platform, hardwareInfo)
    # set up integrator and system
    # load state from previous simulation (or continue from checkpoint)
    simulation: app.Simulation = load_simulation_state(simulation, saveFile, inpcrd)
    ## when resuming from a checkpoint, currentStep is the number of steps already run
    stepsDone: int = min(simulation.currentStep, sim["nSteps"])
    if stepsDone > 0:
        drLogger.log_info(f"-->{' '*4}Resuming {stepName} at step {stepsDone} of {sim['nSteps']}", True)
    totalSteps: int = sim["nSteps"]
    reportInterval: int = sim["logInterval"]

    simulation: app.Simulation = init_reporters(simDir=simDir,
                                nSteps=totalSteps,
                                reportInterval=reportInterval,
                                simulation=simulation,
                                dcdAtomSelections= config["miscInfo"]["trajectorySelections"],
                                refPdb=refPdb
                                )
    # run NVT / NPT simulation
    simulation: app.Simulation = step_simulation(simulation, integrator, sim, stepsDone)
    drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "totalSteps", str(totalSteps))
    drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "reportInterval", str(reportInterval))


    # find name to call outFiles
    protName: str = p.basename(p.dirname(simDir))
    # save result as pdb - reset chain and residue Ids
    endPointPdb: str = p.join(simDir, f"{protName}.pdb")
    write_pdb(endPointPdb, simulation)

    drFixer.reset_chains_residues(refPdb, endPointPdb, config)

    ## create a PDB file with the same atoms as the trajectory
    trajectoryPdb = p.join(simDir, "trajectory.pdb")
    drSelector.slice_pdb_file(config["miscInfo"]["trajectorySelections"], endPointPdb, trajectoryPdb)
    # save simulation as XML
    saveXml: str = p.join(simDir, f"{stepName}.xml")
    simulation.saveState(saveXml)

    return saveXml


##########################################################################################

def step_simulation(simulation: app.Simulation, integrator: openmm.Integrator, sim: Dict, stepsDone: int = 0) ->  app.Simulation:
    ## an NpT barostat must follow the integrator temperature
    ## (loading a previous step's XML state also restores that step's barostat temperature)
    hasBarostat: bool = any(isinstance(force, openmm.MonteCarloBarostat) for force in simulation.system.getForces())
    def set_barostat_temperature(temperature) -> None:
        if hasBarostat:
            kelvin = temperature.value_in_unit(unit.kelvin) if unit.is_quantity(temperature) else float(temperature)
            simulation.context.setParameter(openmm.MonteCarloBarostat.Temperature(), kelvin)
    ## for simulations with constant temperature
    if "temperature" in sim:
        try:
            set_barostat_temperature(sim["temperature"])
            simulation.step(sim["nSteps"] - stepsDone)
            return simulation
        except Exception as e:
            raise e
    ## for simulations with stepped temperature
    ## split nSteps over the temperatures so the stages add up to exactly nSteps
    nTempSteps = len(sim["temperatureRange"])
    baseSteps, extraSteps = divmod(sim["nSteps"], nTempSteps)
    try:
        stageEnd = 0
        for i, temperature in enumerate(sim["temperatureRange"]):
            stageStart = stageEnd
            stageEnd = stageStart + baseSteps + (1 if i < extraSteps else 0)
            ## skip the parts of temperature stages that were run before a resume
            stepsLeftInStage = stageEnd - max(stepsDone, stageStart)
            if stepsLeftInStage <= 0:
                continue
            integrator.setTemperature(temperature)
            set_barostat_temperature(temperature)
            simulation.step(stepsLeftInStage)
        return simulation
    except Exception as e:
        raise e
###########################################################################################
def run_energy_minimisation(prmtop: app.AmberPrmtopFile,
                           inpcrd: app.AmberInpcrdFile,
                             sim: Dict,
                               saveFile: FilePath,
                                 outDir: DirectoryPath,
                                   platform: openmm.Platform,
                                     refPdb: FilePath,
                                       config: Dict) -> FilePath:

    """
    Run energy minimisation on a system.

    Args:
        prmtop (str): The path to the topology file.
        inpcrd (str): The path to the coordinates file.
        sim (dict): The simulation parameters.
        saveFile (FilePath): The checkpoint or XML file to start from; if empty, the input coordinates are used.
        outDir (DirectoryPath): The output directory; the step's simulation directory is created inside it.
        platform (openmm.Platform): The simulation platform.
        refPdb (str): The path to the reference PDB file.
        config (Dict): The per-system configuration dictionary.

    Returns:
        str: The path to the XML file containing the final state of the simulation.

    This function runs energy minimisation on a system. The function initializes the
    system, sets up the integrator and simulation, runs the energy minimisation, saves
    the result as a PDB file, resets the chain and residue Ids, saves the simulation
    state as an XML file, and returns the path to the XML file.
    """

    stepName: str = sim["stepName"]
    protName: str = config["proteinInfo"]["proteinName"]

    drMethodsWriter.add_simulation_step_to_log(sim["stepName"])
    drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "maxIterations", sim["maxIterations"])
    drMethodsWriter.add_parameter_to_simulation_log(sim["stepName"], "simulationType", "EM")

    drLogger.log_info(f"Running {stepName} Step for: {protName} {' '*10}", True)
    ## create simulation directory
    simDir: str = p.join(outDir, sim["stepName"])
    os.makedirs(simDir, exist_ok=True)

    ## initialise a new system from parameters
    hardwareInfo: Dict = config["hardwareInfo"]
    simulation, _ = initialise_simulation(prmtop, inpcrd, sim, saveFile, refPdb, platform, hardwareInfo)

    ## if needed, convert temperature to kelvin (EM steps may only have a temperatureRange)
    if isinstance(sim.get("temperature"), (int, float)):
        sim["temperature"] = sim["temperature"] * unit.kelvin
    ## set coordinates (and box vectors) of simulation: from saveFile if given (e.g. firstAid minimises the
    ## exploded state), otherwise from the input coordinates. EM is a fresh step, so step count and time start at zero
    if not saveFile and inpcrd.boxVectors is None:
        raise ValueError("Box vectors are not provided in the input coordinates file.")
    simulation = load_simulation_state(simulation, saveFile, inpcrd, resetStepCount=True)

    # Run energy minimisation
    if sim["maxIterations"] == -1:
        simulation.minimizeEnergy(maxIterations=0)
    else:   
        simulation.minimizeEnergy(maxIterations=sim['maxIterations'])


    # save result as pdb - reset chain and residue Ids
    minimisedPdb: str = p.join(simDir, f"{protName}.pdb")
    write_pdb(minimisedPdb, simulation)

    drFixer.reset_chains_residues(refPdb, minimisedPdb, config)

    # Save simulation as XML
    saveXml: str = p.join(simDir, f"{stepName}.xml")
    simulation.saveState(saveXml)

    return saveXml

#########################################################################################
def write_pdb(endpointPdb: FilePath, simulation: app.Simulation) -> None:
    state: openmm.State = simulation.context.getState(getPositions=True, enforcePeriodicBox=True)

    ## OpenMM keeps each molecule whole but can put chains / ligands in different periodic images:
    ## move them into the same image, so the endpoint PDB (also the next operation's input) stays together
    positionsNm = np.array(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    boxNm = np.array(state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer))
    topologyAtoms = list(simulation.topology.atoms())
    groups = drImaging.solute_groups([atom.residue.chain.id for atom in topologyAtoms],
                                     [atom.residue.name for atom in topologyAtoms])
    positions = drImaging.image_groups_together(positionsNm, boxNm, groups) * unit.nanometer

    with open(endpointPdb, 'w') as output:
        app.pdbfile.PDBFile.writeFile(simulation.topology, positions, output, keepIds=True)


#########################################################################################

#########################################################################################
