from __future__ import annotations

import argparse
from pathlib import Path
import yaml
from ExaminationRoom.drRMSD import main as run_rmsd_report
from ExaminationRoom.drCollision import calculate_ccs_shadow as run_collision_report
from UtilitiesCloset import drMethodsWriter

def create_combined_report(operationDir: Path, batchConfig: dict) -> Path:
    
    if batchConfig is None:
        print("No config given (--config), cannot make the combined report")
        return
    ## this runs outside a wing's simulation run, so give the combined analysis its own methods log
    drMethodsWriter.create_methods_log(str(operationDir))
    inputDir= batchConfig["pathInfo"]["inputDir"]
    ## trajectory.pdb is the DCD topology, not an input structure
    pdbNames = [p.stem for p in Path(inputDir).glob("*.pdb") if p.name != "trajectory.pdb"]
    for pdbName in pdbNames:
        simulation_dir = Path(operationDir) / pdbName / "00_combined_simulation"
        print(simulation_dir)


        # Reuse the existing RMSD/RMSF analysis and report generator.
        run_rmsd_report(str(simulation_dir))


    ## CCS is only calculated if it was asked for in aftercareInfo
    ccsReporterInfo = (batchConfig.get('aftercareInfo') or {}).get('ccsReporterInfo')
    if not ccsReporterInfo:
        return
    batchConfig['simulationInfo'][-1]['stepName'] = "00_combined_simulation"
    ccsReporterInfo['steps'] = ["00_combined_simulation"]
    batchConfig['pathInfo']['outputDir'] = str(operationDir)
    run_collision_report(batchConfig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate a report for combined simulation output."
    )
    parser.add_argument("simulation_dir", type=Path)
    parser.add_argument("--config", type=Path)
    args = parser.parse_args()

    batchConfig = None
    if args.config:
        with open(args.config, "r") as f:
            batchConfig: dict = yaml.safe_load(f)

    create_combined_report(args.simulation_dir, batchConfig)


if __name__ == "__main__":
    main()