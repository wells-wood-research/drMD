## BASIC PYTHON LIBRARIES
import os
from os import path as p
from functools import wraps

## OPENMM LIBRARIES
import openmm
from openmm import app
from openmm import OpenMMException
import  openmm.unit  as unit

## drMD LIBRARIES
from Surgery import drSim
from UtilitiesCloset import drSplash, drSplicer, drMethodsWriter
from ExaminationRoom import drLogger

## CLEAN CODE
from typing import Tuple, Union, Dict, List
from os import PathLike


#########################################################################################################################
def first_aid_handler():
    """
    A decorator that handles firstAid retries.

    Applied in drOperator.py to every simulation step except energy minimisation:
        simulationFunction = drFirstAid.first_aid_handler()(simulationFunction)

    How it works:

        1. Run the target simulation function
            - If the simulation succeeds first time round, return the saveFile

        2. If the simulation fails giving a ValueError or OpenMMException:

            a) Rename the output files in the failed simulation directory to the next free _partial_<N> number

            b) Find the checkpoint file of the failed simulation and work out how many steps ran before it crashed

            c) Run an energy minimisation and a short NpT simulation, starting from the exploded checkpoint

            d) Reduce the target simulation's number of steps by the steps from b)
               (not needed if firstAid failed and the checkpoint itself is used, as it keeps its step count)

            e) Run the target simulation function again, starting from the output of c)

        3. Step 2 repeats until the target simulation succeeds or config["miscInfo"]["firstAidMaxRetries"] retries have been used

    Returns:
        decorator (function): The decorator to apply to a simulation function
    """
    def decorator(simulationFunction):
        @wraps(simulationFunction)
        def wrapper(*args, **kwargs):
            retries: int = 0
            maxRetries: int = kwargs["config"]["miscInfo"].get("firstAidMaxRetries", 10)
            lastError = None
            ## the first attempt plus up to maxRetries firstAid retries
            while True:
                try:
                    saveFile: Union[str, PathLike] = simulationFunction(*args, **kwargs)
                    if retries > 0:
                        drLogger.log_info(f"Success after {retries} tries.", True)
                        runOutDir: Union[str, PathLike] = kwargs["outDir"]
                        simDir: Union[str, PathLike] = p.join(runOutDir, kwargs["sim"]["stepName"])
                        ## check_up_handler normally merges the partial outputs already;
                        ## merging again with nothing left to merge would raise a ValueError and trigger another firstAid attempt
                        leftoverPartials = [file for file in os.listdir(simDir) if "_partial_" in file and file.endswith(".dcd")]
                        if leftoverPartials:
                            drSplicer.merge_partial_outputs(simDir=simDir,
                                                            pdbFile=kwargs["refPdb"],
                                                            simInfo=kwargs["sim"],
                                                            config=kwargs["config"])
                    return saveFile
                except (OpenMMException, ValueError) as errorOpenMM:
                    lastError = errorOpenMM
                    if retries >= maxRetries:
                        break
                    ## run_first_aid_protocol increments retries
                    saveFile, retries = run_first_aid_protocol(retries, maxRetries, *args, **kwargs)
                    ## resume from the rescued state, not from the step's original saveFile
                    kwargs["saveFile"] = saveFile
                except Exception as error:
                    drLogger.log_info(f"Unexpected Error for {kwargs['sim']['stepName']}:\n{error}", True, True)
                    raise error
            
            # If max retries are reached, raise the last caught OpenMMException or ValueError
            drLogger.log_info("Max retries reached. Stopping.", True, True)
            drSplash.print_first_aid_failed("Particle coordinate NaN")
            if lastError:
                raise lastError
            else:
                raise OpenMMException("firstAid failed with an unknown error")

        return wrapper
    return decorator


#########################################################################################################################

def run_first_aid_protocol(retries: int, maxRetries: int, *args, **kwargs):
    retries += 1
    ## let user know whats going on
    if retries == 1:
        drSplash.print_performing_first_aid()

    drLogger.log_info(f"Attempting simulation firstAid, try {retries} of {maxRetries}", True)
    ## find simulation output directory
    runOutDir: Union[PathLike, str] = kwargs["outDir"]
    simDir: Union[PathLike, str] = p.join(runOutDir, kwargs["sim"]["stepName"])
    ## look for checkpoint file of exploded simulation
    ## if none found, simulation has exploded on first step, try simulation again
    firstAidDir, explodedCheckpoint = pre_first_aid_processing(simDir, retries)
    ## if no checkpoint file is found, simulation has exploded on first step
    ## in this case, reload from the original saveFile from the preceding run
    if explodedCheckpoint is None:
        explodedCheckpoint = kwargs["saveFile"]

    ## get current timestep of simulation
    currentNsteps: int = get_nsteps_at_crash(explodedCheckpoint, kwargs["prmtop"])
    ## record the rescue in the methods log
    drMethodsWriter.add_decision_to_log(
        "simulation",
        f"The simulation crashed at step {currentNsteps}; first aid attempt {retries} of {maxRetries} ran an energy "
        f"minimisation (firstAid_step_EM_{retries}) and a short low-temperature NpT simulation "
        f"(firstAid_step_NpT_{retries}) before the step was resumed.",
        madeBy="drMD",
        subject=f"{p.basename(str(runOutDir))} / {kwargs['sim']['stepName']}",
    )
    ## prepare arguments for firstAid simulation
    kwargs: Dict = prepare_arguments_for_first_aid(kwargs, firstAidDir, explodedCheckpoint, retries)
    ## run firstAid simulation using modified keyword arguments
    ## if it fails, fall back to resuming from where the simulation crashed
    saveFile: Union[PathLike, str] = explodedCheckpoint
    try:
        saveFile = run_energy_minimisation_then_npt(*args, **kwargs)
    except Exception as e:
        drLogger.log_info(e, True,True)
    ## a firstAid XML restarts the step count at zero, so the resumed simulation is shortened by the steps already run;
    ## a checkpoint keeps its step count, and run_molecular_dynamics skips those steps itself
    if p.splitext(str(saveFile))[1] == ".chk":
        currentNsteps = 0
    ## reset keyword arguments so simulation can be resumed
    reset_keyword_arguments(kwargs, runOutDir, currentNsteps)

    return saveFile, retries

#######################################################################
def get_nsteps_at_crash(explodedCheckpoint: Union[PathLike, str], prmtop: app.AmberPrmtopFile) -> int:
    """
    Gets the current number of steps that have been run in the simulation
    Later on we will use this to modify the number of steps we need when we restart the simulation

    Args:
        explodedCheckpoint (Union[PathLike, str]): The path to the exploded checkpoint file
        prmtop (app.AmberPrmtopFile): The prmtop file

    Returns:
        int: The number of steps that have been run in the simulation
    """
    try:
        ## create a system, integrator and simulation using prmtop
        system: openmm.System = prmtop.createSystem()
        integrator: openmm.Integrator = openmm.VerletIntegrator(1.0 * unit.femtoseconds)
        simulation: app.Simulation = app.Simulation(prmtop.topology, system, integrator)
        ## load the checkpoint file
        with open(explodedCheckpoint, 'rb') as f:
            simulation.context.loadCheckpoint(f.read())
        ## get the number of steps from the context
        stepCount: int = simulation.context.getStepCount()
    except:
        stepCount = 0
    return stepCount    

#######################################################################
def reset_keyword_arguments(kwargs: dict, outDir: Union[PathLike, str], currentNsteps: int):
    """
    Before resuming our simulation, we need to reset the keyword arguments
    so that the simulation can be resumed correctly

    Args:
        kwargs (dict): The keyword arguments
        outDir (Union[PathLike, str]): The original output directory to restore in kwargs
        currentNsteps (int): The number of steps already run before the crash, subtracted from kwargs["sim"]["nSteps"]
    
    """
    ## reset outDir to the original output directory
    kwargs["outDir"] = outDir
    ## remove firstAidTries argument
    del kwargs["firstAidTries"]
    ## reduce the number of steps in the resumed simulation
    ## by th enumber of steps that were performed prior to the crash
    kwargs["sim"]["nSteps"] = kwargs["sim"]["nSteps"] - currentNsteps

    return kwargs
#######################################################################
def prepare_arguments_for_first_aid(kwargs: dict,
                                  firstAidDir: Union[PathLike, str],
                                    explodedCheckpoint: Union[PathLike, str],
                                      retries: int) -> dict:
    """
    Before running the firstAid energy minimisation, we need to modify the keyword arguments 

    Args:
        kwargs (dict): The keyword arguments
        firstAidDir (Union[PathLike, str]): The path to the firstAid directory
        explodedCheckpoint (Union[PathLike, str]): The path to the exploded checkpoint file
        retries (int): The number of retries

    Returns:
        dict: The modified keyword arguments
    """
    ## set outDir to the firstAid directory, within the simulation directory
    kwargs["outDir"] = firstAidDir
    ## charge the saveFile to the checkpoint of the crashed simulation 
    kwargs["saveFile"] = explodedCheckpoint
    ## pass firstAidTries argument to the firstAid function
    kwargs["firstAidTries"] = retries

    return kwargs

#######################################################################
def pre_first_aid_processing(simDir: Union[PathLike, str],
                           retries: int) -> Tuple[Union[PathLike, str], Union[PathLike, str]]:
    """
    A simulation has just crashed, probably due to a numerical error!
    This function looks for the checkpoint file of the exploded simulation
    If no checkpoint file is found, it raises a FileNotFoundError
    This will result in the simulation being restarted
    This function also renames the output files in the exploded directory so they don't get overwritten
    This function also creates a firstAid directory for firstAid steps to be run in

    Args:
        simDir (Union[PathLike, str]): The path to the simulation directory
        retries (int): The number of retries

    Returns:
        firstAidDir (Union[PathLike, str]): The path to the firstAid directory
        explodedCheckpoint (Union[PathLike, str]): The path to the exploded checkpoint file
    """
    ## make a firstAid directory - this will be where each firstAid step is performed
    firstAidDir = p.join(simDir, "firstAid")
    os.makedirs(firstAidDir, exist_ok=True)

    ## rename output files in exploded directory
    partialNumber: int = rename_output_files(simDir, retries)

    ## find renamed checkpoint
    explodedCheckpoint = p.join(simDir, f"checkpoint_partial_{str(partialNumber)}.chk")
    if not p.isfile(explodedCheckpoint):
        explodedCheckpoint = None
    return firstAidDir, explodedCheckpoint
#######################################################################

def rename_output_files(outDir: Union[PathLike, str], retries: int) -> int:
    """
    Renames reporter .csv and trajectory .dcd files in the output directory
    such that they have _partial_[retries].csv and _partial_[retries].dcd suffixes
    this ensures that they are not overwritten by the next simulation

    Args:
        outDir (Union[PathLike, str]): The path to the output directory
        retries (int): The number of retries

    Returns:
        int: The partial number used. This is the next free one, so partial files left by
             an earlier resume or firstAid attempt are not overwritten
    """
    ## pick a partial number that has not been used yet
    usedNumbers: List[int] = [0, retries - 1]
    for file in os.listdir(outDir):
        stem = p.splitext(file)[0]
        if "_partial_" in stem and stem.rsplit("_partial_", 1)[1].isdigit():
            usedNumbers.append(int(stem.rsplit("_partial_", 1)[1]))
    partialNumber: int = max(usedNumbers) + 1
    ## look for reporter.csv and trajectory.dcd files
    extensions: List[str] = [".dcd", ".csv", ".chk"]
    for file in os.listdir(outDir):
        ## skip files with "partial" in the name
        if "partial" in file:
            continue

        ## rename files
        if p.splitext(file)[1] in extensions:
            os.rename(p.join(outDir, file),
                       p.join(outDir,f"{p.splitext(file)[0]}_partial_{str(partialNumber)}{p.splitext(file)[1]}"))
    return partialNumber
#######################################################################
def run_first_aid_energy_minimisation(prmtop: str,
                                      inpcrd: str,
                                        sim: dict,
                                          saveFile: str,
                                            outDir: str,
                                              platform: openmm.Platform,
                                                refPdb: str,
                                                  firstAidTries: int,
                                                    config: dict) -> str:
    """
    Run a firstAid simulation

    Args:
        prmtop (str): The path to the topology file.
        inpcrd (str): The path to the coordinates file.
        sim (dict): The simulation parameters.
        saveFile (str): The path to the checkpoint or XML file.
        outDir (str): The output directory the firstAid step directory is created in.
        platform (openmm.Platform): The simulation platform.
        refPdb (str): The path to the reference PDB file.
        firstAidTries (int): The firstAid attempt number, used to name the step (firstAid_step_EM_{firstAidTries}).
        config (dict): The config dictionary, passed on to drSim.run_energy_minimisation.

    Returns:
        str: The path to the XML file containing the final state of the simulation.

    This function runs a firstAid simulation. 
    First, it makes a simulation dictionary containing parameters to be passed to drSim.run_energy_minimisation

    """
    firstAidSimInfo =  {
        "stepName" : f"firstAid_step_EM_{firstAidTries}",
        "simulationType": "EM",
        "duration" : "10 ps",
        "timestep" : "0.5 ps",
        "temperature" : 300,
        "logInterval" : "2 ps",
        "maxIterations" : 1000
        }
    firstAidSimInfo = drSim.process_sim_data(firstAidSimInfo)

    ## run firstAid energy minimisation
    firstAidSaveFile = drSim.run_energy_minimisation(prmtop = prmtop,
                                                   inpcrd = inpcrd,
                                                   sim = firstAidSimInfo,
                                                    saveFile= saveFile,
                                                     outDir = outDir,
                                                     platform = platform,
                                                      refPdb= refPdb,
                                                      config= config)
    return firstAidSaveFile
#######################################################################
def run_first_aid_npt_simulation(prmtop: str, inpcrd: str, sim: dict, saveFile: str, outDir: str, platform: openmm.Platform, refPdb: str, firstAidTries: int, config: dict) -> str:

    firstAidSimInfo =  {
        "stepName" : f"firstAid_step_NpT_{firstAidTries}",
        "simulationType": "NPT",
        "duration" : "100 ps",
        "timestep" : "0.1 fs",
        "temperature" : 10,
        "logInterval" : "1 ps",
        }
    
    firstAidSimInfo = drSim.process_sim_data(firstAidSimInfo)

    firstAidSaveFile = drSim.run_molecular_dynamics(prmtop = prmtop,
                                                inpcrd = inpcrd,
                                                sim = firstAidSimInfo,
                                                saveFile= saveFile,
                                                    outDir = outDir,
                                                    platform = platform,
                                                    refPdb= refPdb,
                                                    config=config)


    return firstAidSaveFile

#######################################################################
def run_energy_minimisation_then_npt(prmtop: str, inpcrd: str, sim: dict, saveFile: str, outDir: str, platform: openmm.Platform, refPdb: str, firstAidTries: int, config: dict) -> str:


    emFailed: bool = False
    try:
        firstAidSaveFileEnergyMinimisation = run_first_aid_energy_minimisation(prmtop = prmtop,
                                                                            inpcrd = inpcrd,
                                                                              sim = sim,
                                                                                outDir = outDir,
                                                                                  platform = platform,
                                                                                    refPdb = refPdb,
                                                                                      saveFile = saveFile,
                                                                                        firstAidTries=firstAidTries,
                                                                                          config=config)
    ## if em step fails, just run npt
    except Exception:
        emFailed = True
    if emFailed:
        firstAidSaveFileEnergyMinimisation  = saveFile
    nptFailed = False
    try:
        firstAidSaveFileNptSimulation = run_first_aid_npt_simulation(prmtop = prmtop,
                                                                  inpcrd = inpcrd,
                                                                    sim = sim,
                                                                      outDir = outDir,
                                                                        platform = platform,
                                                                          refPdb = refPdb,
                                                                            saveFile = firstAidSaveFileEnergyMinimisation,
                                                                              firstAidTries=firstAidTries,
                                                                                config=config)
    ## if npt step fails, return em savefile
    except Exception:
        nptFailed = True
               
    ## depending on what step worked, return appropriate savefile
    if nptFailed and emFailed:
        return saveFile
    elif nptFailed:
        return firstAidSaveFileEnergyMinimisation
    else:
        return firstAidSaveFileNptSimulation
    
