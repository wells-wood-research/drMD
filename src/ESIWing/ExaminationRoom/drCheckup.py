## BASIC PYTHON LIBRARIES
import os
from os import path as p
import pandas as pd
from functools import wraps
import sys
from shutil import move
import warnings
from scipy.stats import linregress
import re

## PLOTTING LIBRARIES
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use("Agg")
import plotly.graph_objects as go

## PDF LIBS
from jinja2 import Environment, FileSystemLoader

## MDTRAJ AND MDANALYSIS LIBRARIES
import MDAnalysis as mda

## drMD LIBRARIES
from ExaminationRoom import drLogger, drReportAssets
from UtilitiesCloset import drSplicer, drMethodsWriter
from ExaminationRoom.drRMSD import main as drRMSD


## CLEAN CODE
from typing import Dict, Tuple
from UtilitiesCloset.drCustomClasses import FilePath, DirectoryPath

## PDB // DATAFRAME UTILS

## DISABLE WARNINGS
warnings.filterwarnings('ignore')

REPORT_PLOT_HEIGHT = 780

######################################################################

## Channel colours for each vitals metric, like the traces on a patient monitor
VITALS_TRACE_COLORS: dict = {
    "Potential Energy (kJ/mole)": "#39ff7a",
    "Kinetic Energy (kJ/mole)": "#33e6ff",
    "Total Energy (kJ/mole)": "#ffe14d",
    "Temperature (K)": "#ffa53d",
    "Box Volume (nm^3)": "#ff5cf0",
    "Density (g/mL)": "#ff7f50",
    "Backbone RMSD (Angstrom)": "#ff9ecf",
}


def check_vitals(simDir: DirectoryPath,
                  vitalsFiles: Dict[str, FilePath]) -> None:
    """
    Looks at the following properties of the simulation:
        - RMSD
        - Energies (Potential, Kinetic, Total)
        - Properties (Temperature, Volume, Density)
    Checks that each of these properties have converged
    
    
    Also gathers time data for the simulation
    Plots these data and creates a report PDF

    Args:
        simDir (DirectoryPath): The directory of the simulation
        vitalsFiles (Dict[str, FilePath]): A dictionary of the vitals files
    """
    drLogger.log_info("Checking vitals...", True)
    ## read OpenMM reporters into dataframes
    vitalsDf: pd.DataFrame = pd.read_csv(vitalsFiles["vitals"])
    progressDf: pd.DataFrame = pd.read_csv(vitalsFiles["progress"])

    ## make energy values relative to start of simulation
    for colName in vitalsDf.columns:
        if "Energy" in colName:
            vitalsDf[colName] = vitalsDf[colName] - vitalsDf[colName][0]


    ## use mdtraj to calculate RMSD for non water and ions, get that data into a dataframe
    rmsdDf: pd.DataFrame = calculate_rmsd_mda(trajectoryDcd = vitalsFiles["trajectory"],
                                                trajectoryPdb = vitalsFiles["pdb"])
    
    ## join the dataframes 
    vitalsDf: pd.DataFrame = pd.concat([rmsdDf, vitalsDf],axis=1)

    smoothedDf: pd.DataFrame = smooth_data(vitalsDf)

    ## chunk dataframes into 1 ns blocks
    chunkedDfs: pd.DataFrame = chunk_dataframe_by_timestep(smoothedDf, 1000)
    ## check for convergence for each chunk
    propertiesConvergedInfo, plottingData = check_convergance_chunks(chunkedDfs)
    ## decide whether a property has converged
    converganceDiagnosis: Dict[str, str] = diagnose_convergance(propertiesConvergedInfo)
    ## tidy up reporters first, so the report links to each CSV where it will stay
    tidy_up(simDir)
    ## plot all traces with line-of-best-fit for each property
    create_vitals_html(
        simDir=simDir,
        vitalsDf=vitalsDf,
        progressDf=progressDf,
        smoothedDf=smoothedDf,
        plottingData=plottingData,
        converganceDiagnosis=converganceDiagnosis,
    )

    drRMSD(simDir)

    drMethodsWriter.add_analysis_step_to_log("vitals")
    drMethodsWriter.add_parameter_to_analysis_log("vitals", "stepName", "all")
    drMethodsWriter.add_parameter_to_analysis_log("vitals", "convergedProperties", vitalsDf.columns.tolist())

###############################################################################################
###############################################################################################
def create_vitals_html(simDir, vitalsDf, progressDf, smoothedDf, plottingData, converganceDiagnosis):
    """
    Uses Jinja2 and Plotly to create an interactive vitals report HTML.

    Args:
        simDir (DirectoryPath): The directory of the simulation
        vitalsDf (pd.DataFrame): The raw vitals dataframe (RMSD, energies and properties over time)
        progressDf (pd.DataFrame): The progress reporter dataframe, used to extract time data
        smoothedDf (pd.DataFrame): The smoothed vitals dataframe, plotted alongside the raw data
        plottingData (dict): Per-metric plotting data from the convergence check; its keys set which metrics are plotted
        converganceDiagnosis (Dict[str, str]): The convergence diagnosis for each metric
    """
    ## get the instruments directory path
    instrumentsDir: DirectoryPath = p.dirname(__file__)
    env: Environment = Environment(loader=FileSystemLoader(instrumentsDir), autoescape=True)
    template = env.get_template("vitals_template.html")

    stepName: str = p.basename(simDir)
    systemName: str = p.basename(p.dirname(simDir))

    metricOrder = list(plottingData.keys())
    plotDir = p.join(simDir, "00_plotly_plots")
    os.makedirs(plotDir, exist_ok=True)
    assetsDir = drReportAssets.assets_dir_for_step(simDir)
    cssHref = drReportAssets.copy_report_css(simDir)
    metricPlots = []
    for metric_name in metricOrder:
        metricFigure = build_vitals_metric_figure(
            vitalsDf=vitalsDf,
            smoothedDf=smoothedDf,
            plottingData=plottingData,
            metricName=metric_name,
            diagnosis=converganceDiagnosis.get(metric_name, "N/A"),
        )
        safeMetricName = re.sub(r"[^A-Za-z0-9_.-]+", "_", metric_name).strip("_") or "metric"
        plotPath = p.join(plotDir, f"vitals_{safeMetricName}_plot.html")
        drReportAssets.write_plotly_figure(metricFigure, plotPath, assetsDir)

        metricPlots.append({
            "label": metric_name,
            "diagnosis": converganceDiagnosis.get(metric_name, "N/A"),
            "plotPath": p.relpath(plotPath, simDir),
            "color": VITALS_TRACE_COLORS.get(metric_name, "#39ff7a"),
        })

    timeDataDf = extract_time_data(vitalsDf, progressDf)
    timeSummaryRows = [
        {
            "label": row["index"],
            "value": row["Value"],
        }
        for _, row in timeDataDf.iterrows()
    ]

    vitalsCsvPath = drReportAssets.find_reporter_file(simDir, "vitals_report.csv")
    vitalsCsvLink = p.relpath(vitalsCsvPath, simDir).replace(os.sep, "/") if vitalsCsvPath else None

    context = {
        "cssHref": cssHref,
        "vitals_data": {
            "systemName": systemName,
            "stepName": stepName,
            "nFrames": len(vitalsDf),
            "reportCsvLink": vitalsCsvLink,
            "metricPlots": metricPlots,
            "timeSummaryRows": timeSummaryRows,
        }
    }
    rendered_html = template.render(context)
    
    outHtml = p.join(simDir, "vitals_report.html")
    with open(outHtml, "w", encoding="utf-8") as reportFile:
        reportFile.write(rendered_html)

    drLogger.log_info(f"Created vitals report HTML: {outHtml}", True)


def build_vitals_metric_figure(vitalsDf: pd.DataFrame,
                              smoothedDf: pd.DataFrame,
                              plottingData: dict,
                              metricName: str,
                              diagnosis: str):
    """Build a separate Plotly figure for one vitals metric."""
    traceColors: dict = VITALS_TRACE_COLORS

    fig = go.Figure()
    timeValues = vitalsDf["Time (ps)"]
    traceColor = traceColors.get(metricName, "#00FF00")

    fig.add_trace(
        go.Scatter(
            x=timeValues,
            y=vitalsDf[metricName],
            mode="lines",
            line=dict(color=traceColor, width=1),
            opacity=0.35,
            name=f"{metricName} raw",
            hovertemplate=f"{metricName} raw<br>Time: %{{x:.2f}} ps<br>Value: %{{y:.2f}}<extra></extra>",
            showlegend=False,
        )
    )

    fig.add_trace(
        go.Scatter(
            x=timeValues,
            y=smoothedDf[metricName],
            mode="lines",
            line=dict(color=traceColor, width=2.5),
            name=f"{metricName} smoothed",
            hovertemplate=f"{metricName} smoothed<br>Time: %{{x:.2f}} ps<br>Value: %{{y:.2f}}<extra></extra>",
            showlegend=False,
        )
    )

    for bestFitLine in plottingData.get(metricName, {}).values():
        bestFitTrace = bestFitLine["dy/dx"] * bestFitLine["Time (ps)"] + bestFitLine["intercept"]
        fig.add_trace(
            go.Scatter(
                x=bestFitLine["Time (ps)"],
                y=bestFitTrace,
                mode="lines",
                line=dict(color="#F5F5F5", width=1, dash="dash"),
                opacity=0.55,
                hoverinfo="skip",
                showlegend=False,
            )
        )

    fig.update_layout(
        template="plotly_dark",
        title=f"{metricName}<br>{diagnosis}",
        xaxis_title="Time (ps)",
        yaxis_title=metricName,
        height=REPORT_PLOT_HEIGHT,
        margin=dict(l=60, r=30, t=60, b=60),
        hovermode="x unified",
        showlegend=False,
    )
    return fig


###############################################################################################

def smooth_data(vitalsDf: pd.DataFrame, windowSize = 1000) -> pd.DataFrame:
    """
    Smooths the data in the dataframe

    Args:
        vitalsDf (pd.DataFrame): The dataframe to smooth
        windowSize (int, optional): The window size for the rolling average. Defaults to 10.

    Returns:
        pd.DataFrame: The smoothed dataframe
    """
    ## initialise data column names
    dataColumnNames: list = ["Total Energy (kJ/mole)", "Potential Energy (kJ/mole)", "Kinetic Energy (kJ/mole)",
                    "Temperature (K)", "Box Volume (nm^3)", "Density (g/mL)", "Backbone RMSD (Angstrom)"]
    ## copy the dataframe
    smoothedDf = vitalsDf.copy()
    ## smooth the data
    for columnName in dataColumnNames:
        smoothedDf[columnName] = smoothedDf[columnName].rolling(window=windowSize, min_periods=1).median()

    return smoothedDf
###############################################################################################
###############################################################################################
def diagnose_convergance(propertiesConvergedInfo) -> Dict[str, str]:
    """
    Decides whether properties of the simulation have converged
    Creates a dict of ticks, crosses and "converged in last N ns"

    Args:
        propertiesConvergedInfo (dict): A dictionary of the properties that have converged

    Returns:
        converganceDiagnosis (dict): A dictionary of the properties that have converged
    """

    ## init an empty dictionary
    converganceDiagnosis: dict = {}

    ## check if all properties converged
    for columnName in propertiesConvergedInfo:
        ## check for all converged - give this a tick ✔
        if all(converged for converged in propertiesConvergedInfo[columnName].values()):
            converganceDiagnosis[columnName] = "✔"
        ## check for all not converged - give this a cross ✘
        elif all(not converged for converged in propertiesConvergedInfo[columnName].values()):
            converganceDiagnosis[columnName] = "✘"
        ## for a property that has not converged, check if it has converged in the last N nanoseconds
        else:
            n = len(propertiesConvergedInfo[columnName].values())
            while True:
                n -= 1
                if n == 0:
                    converganceDiagnosis[columnName] = "✘"
                    break
                if all(converged for converged in list(propertiesConvergedInfo[columnName].values())[-n:]):
                    converganceDiagnosis[columnName] = f"Converged\n in last \n{str(n)} ns"
                    break

    return converganceDiagnosis

###############################################################################################
def check_convergance_chunks(chunkedDfs: list) -> Tuple[dict,dict]:
    """
    Loops through each dataframe in chunkedDfs and checks if the properties have converged

    Args:
        chunkedDfs (list): A list of dataframes

    Returns:
        converganceDiagnosis (dict): A dictionary of the properties that have converged
        plottingData (dict): A dictionary of the plotting data
    """


    ## initiate a dict of gradient tolerances for simulation properties
    ##TODO: maybe tweak these...
    columnToleranceInfo: dict = {
                "Potential Energy (kJ/mole)": {"gradientTol": 1000, "unit": "kJ/mole"},
                "Kinetic Energy (kJ/mole)": {"gradientTol": 1000, "unit": "kJ/mole"},
                "Total Energy (kJ/mole)": {"gradientTol": 1000, "unit": "kJ/mole"},
                "Temperature (K)": {"gradientTol": 1, "unit": "K"},
                "Box Volume (nm^3)": {"gradientTol": 1, "unit": "nm^3"},
                "Density (g/mL)": {"gradientTol": 0.1, "unit": "g/mL"},
                "Backbone RMSD (Angstrom)": {"gradientTol": 1, "unit": "A"},
                  }

    ## init some empty dicts to store data
    propertiesConvergedInfo: dict = {}
    plottingData: dict = {}
    ## look through each property
    for columnName in columnToleranceInfo:
        ## make a new entries to store data
        propertiesConvergedInfo[columnName] = {}
        plottingData[columnName] = {}
        ## loop through chunked dataframes
        for chunkIndex, chunkedDf in enumerate(chunkedDfs):
            ## calculate the line of best fit
            slope, intercept, r_squared = calculate_line_of_best_fit(chunkedDf["Time (ps)"], chunkedDf[columnName])
            ## add results to the plotting data dictionary
            plottingData[columnName][chunkIndex] = {"dy/dx": slope,
                                                     "intercept": intercept,
                                                       "r_squared": r_squared,
                                                       "Time (ps)": chunkedDf["Time (ps)"]}
            ## get slope per nanosecond
            slopePerNs = slope * 1000
            ## check if the slope is within the tolerance
            if abs(slopePerNs) > columnToleranceInfo[columnName]["gradientTol"]:
                chunkConverged = False
            else:
                chunkConverged = True
            ## add result to the propertiesConvergedInfo dictionary
            propertiesConvergedInfo[columnName][chunkIndex] = chunkConverged

    return propertiesConvergedInfo, plottingData
###############################################################################################
def chunk_dataframe_by_timestep(vitalsDf: pd.DataFrame, timeChunkSize: int = 1000) -> list[pd.DataFrame]:
    """
    Chops a dataframe into chunks based on time columns (use 1 ns chunks as default)

    Args:
        vitalsDf (pd.DataFrame): The vitals dataframe
        timeChunkSize (int, optional): The size of the time chunk. Defaults to 1000.

    Returns:
        chunkedDfs (list[pd.DataFrame]): A list of dataframes
    
    """


    ## init an empty list to store the chunked dataframes
    chunkedDfs = []
    ## copy timeChunkSize to timeChunkIncrement
    timeChunkIncrement = timeChunkSize
    ## init a counter to keep track chunk location
    lastTimeChunk = 0
    ## chop dataframe into chunks
    while True:
        chunkDf = vitalsDf[(vitalsDf["Time (ps)"] <= timeChunkSize) & (vitalsDf["Time (ps)"] > lastTimeChunk)]
        if len(chunkDf) == 0:
            break
        chunkedDfs.append(chunkDf)
        lastTimeChunk = timeChunkSize
        timeChunkSize += timeChunkIncrement
    return chunkedDfs

###############################################################################################
def calculate_line_of_best_fit(x, y):
    """
    Calculates the line of best fit for a set of x and y values

    Args:
        x (list): The x values
        y (list): The y values

    Returns:
        slope (float): The slope of the line of best fit
        intercept (float): The intercept of the line of best fit
        r_squared (float): The r squared value
    """
    ## calculate the line of best fit
    slope, intercept, r_value, p_value, std_err = linregress(x, y)
    ## calculate r squared
    r_squared = r_value**2
    return slope, intercept, r_squared


######################################################################
def tidy_up(simDir: DirectoryPath):
    """
    Tidies up the reporters in the simulation directory

    Args:
        simDir (DirectoryPath): The directory of the simulation
    """
    ## make a new directory to tidy up reporters and png files
    tidyDir: DirectoryPath = p.join(simDir, "00_reporters_and_plots")
    os.makedirs(tidyDir, exist_ok=True)
    ## move all reporters and png files to the new directory
    for file in os.listdir(simDir):
        if p.splitext(file)[1] in [".csv", ".png"]:
            move(p.join(simDir, file), p.join(tidyDir, file))

    plt.close("all")
######################################################################
def run_step_reports(simDir: DirectoryPath, sim: Dict, config: Dict) -> None:
    """
    Runs the step-specific reports once the vitals check has finished:
        - Free energy report for metadynamics (META) steps
        - CCS report for steps listed in aftercareInfo -> ccsReporterInfo -> steps

    Args:
        simDir (DirectoryPath): The directory of the simulation
        sim (Dict): The simulationInfo entry for this step
        config (Dict): The per-protein config dictionary
    """
    stepName: str = sim["stepName"]

    ## free energy report for metadynamics steps
    if str(sim.get("simulationType", "")).upper() == "META":
        from ExaminationRoom.drFreeEnergyReport import create_free_energy_report
        create_free_energy_report(simDir, sim)

    ## CCS report, if this step is listed under aftercareInfo -> ccsReporterInfo -> steps
    ccsReporterInfo: Dict = config.get("aftercareInfo", {}).get("ccsReporterInfo", {})
    if ccsReporterInfo and stepName in ccsReporterInfo.get("steps", []):
        from ExaminationRoom import drCollision
        proteinDir: DirectoryPath = p.dirname(simDir)
        drCollision.calculate_ccs_for_protein((
            p.basename(proteinDir),
            config,
            p.dirname(proteinDir),
            ccsReporterInfo["model"],
            ccsReporterInfo["gas"],
            ccsReporterInfo["stride"],
            [stepName],
            ccsReporterInfo.get("visualiseRepresentation"),
        ))
        drCollision.log_ccs_to_methods(ccsReporterInfo, ccsReporterInfo["steps"])
######################################################################
def check_up_handler():
    """
    Decorator for the check_up function

    Returns:
        decorator (function): The decorated function
    """
    def decorator(simulationFunction):
        @wraps(simulationFunction)
        def wrapper(*args, **kwargs):
            saveFile: FilePath = simulationFunction(*args, **kwargs)
            ## merge partial outputs from firstAid / resumed runs
            ## NOTE: errors here must propagate - drFirstAid relies on the merged outputs
            merge_partial_trajectories(simInfo=kwargs["sim"],
                                       outDir=kwargs["outDir"],
                                       pdbFile=kwargs["refPdb"],
                                       config=kwargs["config"])
            ## the simulation itself has finished successfully:
            ## failures in the post-simulation checkup / analysis are logged, never raised,
            ## so that drFirstAid does not mistake them for a crash and re-run the simulation
            try:
                vitalsFiles, simDir = find_vitals_files(simInfo=kwargs["sim"],
                                                     outDir=kwargs["outDir"], 
                                                     pdbFile=kwargs["refPdb"],
                                                     config=kwargs["config"])

                check_vitals(simDir = simDir,
                            vitalsFiles = vitalsFiles)
            except FileNotFoundError as e:
                drLogger.log_info(f"Error running checkup: File not found: {e}", True, True)
                return saveFile
            except Exception as e:
                drLogger.log_info(f"Error running checkup: {e}", True,True)
            ## reports should never trigger a firstAid retry of the simulation
            try:
                run_step_reports(simDir = p.join(kwargs["outDir"], kwargs["sim"]["stepName"]),
                                 sim = kwargs["sim"],
                                 config = kwargs["config"])
            except Exception as e:
                drLogger.log_info(f"Error running step reports: {e}", True, True)
            return saveFile
        return wrapper
    return decorator
######################################################################
def merge_partial_trajectories(simInfo: Dict,
                               outDir: DirectoryPath,
                               pdbFile: FilePath,
                               config: Dict) -> DirectoryPath:
    """
    Merges partial outputs (from firstAid retries / resumed runs) if more than one trajectory exists.
    Errors are NOT caught here: drFirstAid relies on this merge.
    """
    simDir: DirectoryPath = p.join(outDir, simInfo["stepName"])
    ## check to see if multiple partial trajectories exist
    trajectoryDcds: list = [p.join(simDir, file) for file in os.listdir(simDir) if file.endswith(".dcd")]
    ## if more than one trajectory is found, merge partial outputs before running the health check
    if len(trajectoryDcds) > 1:
        drSplicer.merge_partial_outputs(simDir = simDir,
                                            pdbFile=pdbFile,
                                            config=config,
                                            simInfo = simInfo)
    return simDir
######################################################################
def find_vitals_files(simInfo: Dict,
                       outDir: DirectoryPath,
                       pdbFile: FilePath,
                       config: Dict) -> Tuple[Dict[str, FilePath], DirectoryPath]:
    """
    Looks through the simulation directory to find the vitals reporter files

    Args:
        simInfo (Dict): The simulation info
        outDir (DirectoryPath): The output directory
        pdbFile (FilePath): The reference pdb file
        config (Dict): The config dictionary

    Returns:
        vitalsFiles (Dict[str, FilePath]): A dictionary of the vitals files
        simDir (DirectoryPath): The simulation directory        
    
    """
    
    ## get the simulation directory
    ## NOTE: partial outputs are merged beforehand by merge_partial_trajectories
    simDir: DirectoryPath= p.join(outDir, simInfo["stepName"])

    ## find vitals reporter file
    vitalsReport: FilePath = p.join(simDir, "vitals_report.csv")
    if not p.isfile(vitalsReport):
        raise FileNotFoundError(f"->\tReporter file not found at {vitalsReport}")
    ## find progress reporter file
    progressReport: FilePath = p.join(simDir, "progress_report.csv")
    if not p.isfile(progressReport):
        raise FileNotFoundError(f"->\tReporter file not found at {progressReport}")
    ## find trajectory file
    trajectoryDcd: FilePath = p.join(simDir, "trajectory.dcd")
    if not p.isfile(trajectoryDcd):
        raise FileNotFoundError(f"--> Trajectory file not found at {trajectoryDcd}")
    
    ## find the pdb file
    pdbFile = p.join(simDir, "trajectory.pdb")
    if not p.isfile(pdbFile):
        raise FileNotFoundError(f"->\tPDB file not found at {simDir}")
    
    ## collect files into a dictionary
    vitalsFiles = {"vitals": vitalsReport, "progress": progressReport, "trajectory": trajectoryDcd, "pdb": pdbFile}
    
    return vitalsFiles, simDir
######################################################################
def convert_seconds(seconds: int) -> str:
    """
    Converts seconds as an int to HH:MM:SS format

    Args:
        seconds (int): The number of seconds
    """
    hours, remainder = divmod(seconds, 3600)
    minutes, seconds = divmod(remainder, 60)
    return "{:02}:{:02}:{:02}".format(int(hours), int(minutes), int(seconds))
######################################################################
def extract_time_data(vitalsDf: pd.DataFrame, progressDf: pd.DataFrame) -> pd.DataFrame:
    """
    Reads vitals and progress data to extract key time-related data
    
    Args:
        vitalsDf (pd.DataFrame): The vitals dataframe
        progressDf (pd.DataFrame): The progress dataframe

    Returns:
        timeDf (pd.DataFrame): The time dataframe
    """

    # get elapsed time
    timeElapsed: int = progressDf["Elapsed Time (s)"].tail(1).values[0]
    timeElapsed: str = convert_seconds(timeElapsed)
    # get average speed
    averageSpeed = str(round(progressDf["Speed (ns/day)"].mean(),0))
    # get nSteps
    nSteps = str(round(vitalsDf["#\"Step\""].tail(1).values[0], 0))
    # get simulation duration
    duration = str(round(vitalsDf["Time (ps)"].tail(1).values[0], 0))
    # create a DataFrame
    timeDf = pd.DataFrame({'Elapsed Time (HH:MM:SS)': [timeElapsed],
                            'Average Speed (ns/day)': [averageSpeed],
                            'Total Steps': [nSteps],
                            'Simulation Duration (ps)': [duration]})

    timeDf: pd.DataFrame = timeDf.transpose()
    timeDf.columns = ['Value']  # rename the column
    timeDf.reset_index(level=0, inplace=True)  # reset the index

    return timeDf

######################################################################
#########################################################################################################
def calculate_rmsd_mda(trajectoryDcd: FilePath, trajectoryPdb: FilePath) -> pd.DataFrame:
    """
    Uses MDAnalysis to calculate backbone RMSD

    Args:
        trajectoryDcd (FilePath): The trajectory DCD file
        trajectoryPdb (FilePath): The trajectory PDB file

    Returns:
        rmsdDf (pd.DataFrame): The RMSD dataframe
    """


    universe: mda.Universe = mda.Universe(trajectoryPdb, trajectoryDcd)

    rmsdCalculation = mda.analysis.rms.RMSD(universe, select="backbone")

    rmsdCalculation.run()


    rmsdDf = pd.DataFrame(rmsdCalculation.rmsd)
    rmsdDf.columns = ["Frame Index", "Timestep (ps)", "Backbone RMSD (Angstrom)"]

    ## the time column comes from the DCD header, which drMD's DCDReporter leaves without timing; vitals_report.csv has the real times
    rmsdDf.drop(columns=["Frame Index", "Timestep (ps)"], inplace=True)
    rmsdDf['Backbone RMSD (Angstrom)'] = rmsdDf['Backbone RMSD (Angstrom)'].round(2)

    return rmsdDf
#########################################################################################################
#########################################################################################################

######################################################################
if __name__ == "__main__":

    ## get current working directory and import it
    cwd = os.getcwd()
    sys.path.append(cwd)


    apoDir = "/home/esp/scriptDevelopment/drAnalysis/PETase_MD_for_drMD_paper/04_PET_proj_outputs/6eqe_PET-tetramer_1"
    holoDirs = "/home/esp/scriptDevelopment/drAnalysis/PETase_MD_for_drMD_paper/04_PET_proj_outputs/6eqe_1"

    apoRunDirs = sorted([p.join(apoDir, dir) for dir in os.listdir(apoDir) if not "energy" in dir and not "prep" in dir])

    holoDirs = sorted([p.join(holoDirs, dir) for dir in os.listdir(holoDirs) if not "energy" in dir and not "prep" in dir])

    allRunDirs = apoRunDirs + holoDirs

    for simDir in allRunDirs:

        ## find reporter csv files
        tidyDir = p.join(simDir, "00_reporters_and_plots")
        if p.isdir(tidyDir):
            vitalsCsv = p.join(tidyDir, "vitals_report.csv")
            progressCsv = p.join(tidyDir, "progress_report.csv")
        else:
            vitalsCsv = p.join(simDir,"vitals_report.csv")
            progressCsv = p.join(simDir,"progress_report.csv")
        ## find structure files
        trajectoryDcd = p.join(simDir,"trajectory.dcd")
        pdbFile = p.join(simDir,"trajectory.pdb")

        vitals = {"vitals": vitalsCsv, "progress": progressCsv, "trajectory": trajectoryDcd, "pdb": pdbFile}

        check_vitals(simDir,
                    vitals)


