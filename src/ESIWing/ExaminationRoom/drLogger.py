## BASIC PYTHON LIBRARIES
import logging
import sys
import time
import pandas as pd
from functools import wraps
import threading
import shutil
from os import path as p

## CLEAN CODE
from typing import Tuple
from UtilitiesCloset.drCustomClasses import FilePath

#################################################################################################
class OverwriteStreamHandler(logging.StreamHandler):
    """
    Class used to for printing logging information to the terminal and to a log file.
    Messages will be overwritten in the terminal every time they are logged.    
    """
    ## Used to print to the terminal and write to the log file
    def emit(self, record):
        try:
            terminalWidth = shutil.get_terminal_size().columns
            msg = self.format(record)
            stream = self.stream
            stream.write('\r' + msg + " "*(terminalWidth-len(msg)))
            stream.flush()
        except Exception:
            self.handleError(record)
#################################################################################################
def setup_logging(logFile):
    """
    Set up logging configuration to write to the specified log file.
    """
    # Get the root logger
    rootLogger = logging.getLogger()
    rootLogger.setLevel(logging.INFO)
    
    # Create the file handler
    fileHandler = logging.FileHandler(logFile)
    fileFormatter = logging.Formatter('%(message)s')
    fileHandler.setFormatter(fileFormatter)
    
    # Remove any existing handlers
    for handler in rootLogger.handlers[:]:
        rootLogger.removeHandler(handler)
    
    # Add the file handler to the root logger
    rootLogger.addHandler(fileHandler)
#################################################################################################
def log_info(message: str, printToTerminal: bool = False, persist: bool = False):
    """
    Log an info message to the log file and optionally print to the terminal.
    """

    message = f"-->{' '*4}{message}"
    # Log to the file
    # Set up logging format
    logging.basicConfig(format='%(message)s', level=logging.INFO)

    # Log to the file
    logging.info(message)    
    # Optionally print to the terminal
    if printToTerminal:
        if persist:
            streamHandler = logging.StreamHandler(sys.stdout)
        else:
            streamHandler = OverwriteStreamHandler(sys.stdout)
        streamFormatter = logging.Formatter('%(message)s')
        streamHandler.setFormatter(streamFormatter)
        streamHandler.emit(logging.LogRecord(name='',
                                              level=logging.INFO,
                                                pathname='',
                                                  lineno=0, 
                                                  msg=message,
                                                    args=(),
                                                      exc_info=None))
#################################################################################################
def close_logging():
    """
    Close and remove all handlers from all loggers.
    """
    # Get the root logger
    rootLogger = logging.getLogger()
    
    # Remove and close all handlers associated with the root logger
    for handler in rootLogger.handlers[:]:
        rootLogger.removeHandler(handler)
        handler.close()
    
    # Also remove and close handlers from all other loggers
    for loggerName in logging.root.manager.loggerDict:
        logger = logging.getLogger(loggerName)
        for handler in logger.handlers[:]:
            logger.removeHandler(handler)
            handler.close()

#################################################################################################
def read_simulation_progress(progressReporterCsv: FilePath) -> Tuple[str, str, str]:
    try:
        progressDf: pd.DataFrame = pd.read_csv(progressReporterCsv)
        ## header written but no rows yet
        if progressDf.empty:
            return "N/A", "N/A", "N/A"
        progressPercent: str = str(progressDf['#"Progress (%)"'].iloc[-1])
        timeRemaining: str = str(progressDf["Time Remaining"].iloc[-1])
        averageSpeed: str = str(round(progressDf["Speed (ns/day)"].mean()))
        return progressPercent, timeRemaining, averageSpeed
    ## the csv may be missing, empty or half-written while the simulation is running
    except (FileNotFoundError, pd.errors.EmptyDataError, pd.errors.ParserError, KeyError, IndexError, ValueError):
        return "N/A", "N/A", "N/A"
    
#################################################################################################
def monitor_progress_decorator(checkInterval: int = 3):
    """
    Decorator used to monitor the progress of a simulation.
    Prints key simulation monitoring information to the terminal.
    
    Args:
        checkInterval (int): The number of seconds between each check of the progress
    """

    teal = "\033[38;5;37m" 
    reset = "\033[0m"
    coral = "\033[38;5;203m"       # Soft red-orange
    gold = "\033[38;5;220m"        # Warm yellow
    violet = "\033[38;5;135m"      # Purple

    def decorator(func):
        @wraps(func)
        def wrapper(*args, **kwargs):
            monitoring = threading.Event()

            def monitor_progress():
                """
                Function used to monitor the progress of a simulation.
                """
                stepName: str = kwargs["sim"]["stepName"]
                protName: str = kwargs["config"]["proteinInfo"]["proteinName"]
                outDir: str = kwargs["outDir"]
                simDir: str = p.join(outDir, stepName)
                progressReporterCsv: str = p.join(simDir, "progress_report.csv")
                cachedProgress: str = "N/A"
                while not monitoring.is_set():
                    progressPercent, timeRemaining, averageSpeed = read_simulation_progress(progressReporterCsv)
                    if progressPercent != cachedProgress:
                        log_info(f"Running {teal}{stepName}{reset} Step for: "
                                 f"{teal}{protName}{reset} | Progress: {violet}{progressPercent}{reset} | "
                                 f"Time Remaining: {coral}{timeRemaining}{reset} | "
                                 f"Average Speed: {gold}{averageSpeed} ns/day {reset}", True)
                    cachedProgress = progressPercent
                    time.sleep(checkInterval)

            monitorThread = threading.Thread(target=monitor_progress)
            monitorThread.start()

            try:
                saveFile = func(*args, **kwargs)
                return saveFile
            finally:
                monitoring.set()
                monitorThread.join()

        return wrapper
    return decorator
#################################################################################################
