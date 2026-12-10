"""
-----------------------------------------------------------------------------------------
submit_resample_job.py
-----------------------------------------------------------------------------------------
Goal of the script:
Submit the resample from 170k to 91k scripts to SLURM queue
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (corresponds to directory)
sys.argv[3]: group (e.g. 327)
sys.argv[4]: server project (e.g. b327)
sys.argv[5]: resampling type: "label" (-label-resample) or "metric" (-metric-resample -largest)
sys.argv[6]: runtime (e.g. 1:00:00)
-----------------------------------------------------------------------------------------
Output(s):
.sh file to execute in server
-----------------------------------------------------------------------------------------
Note:
The resampling method (adap-bary or bary) is set with METHOD inside each .sh script
-----------------------------------------------------------------------------------------
Example:
cd projects/pRF_analysis/RetinoMaps/rest/resampling
python submit_resample_job.py /scratch/mszinte/data RetinoMaps 327 b327 label 0:30:00
-----------------------------------------------------------------------------------------
Written by Marco Bedini (marco.bedini@univ-amu.fr)
"""

# Stop warnings
import warnings
warnings.filterwarnings("ignore")

# General imports
import os
import sys

# Inputs
main_dir = sys.argv[1]
project_dir = sys.argv[2]
group = sys.argv[3]
server_project = sys.argv[4]
resample_type = sys.argv[5]   # "label" or "metric"
proc_time = sys.argv[6]

# Define which way you want to resample
# Label resampling is recommended: area-weighted label vote, discrete values by construction
# Metric resampling applies -largest inside the script to keep discrete values
if resample_type == "label":
    script_name = "resample_to_fsLR91k_label.sh"
elif resample_type == "metric":
    script_name = "resample_to_fsLR91k_metric.sh"
else:
    raise ValueError(
        "Invalid resampling type. Use either 'label' or 'metric'. "
        f"Got: {resample_type}"
    )

memory_val = 20 # GB
nb_procs = 16 # number of CPUs
cluster_name = 'genoa'
job_suffix = f"workbench_{resample_type}"

# Make directories
logs_dir = f'{main_dir}/{project_dir}/derivatives/pp_data/log_outputs'
os.makedirs(logs_dir, exist_ok=True)

job_dir = f'{main_dir}/{project_dir}/derivatives/pp_data/jobs'
os.makedirs(job_dir, exist_ok=True)

# SLURM header
slurm_cmd = f"""#!/bin/bash
#SBATCH -p {cluster_name}
#SBATCH -A {server_project}
#SBATCH --nodes=1
#SBATCH --mem={memory_val}gb
#SBATCH --cpus-per-task={nb_procs}
#SBATCH --time={proc_time}
#SBATCH -e {logs_dir}/job_%N_%j_%a.err
#SBATCH -o {logs_dir}/job_%N_%j_%a.out
#SBATCH -J all_{job_suffix}
"""

# Assuming scripts are in the same directory as this Python script
script_dir = os.path.dirname(os.path.abspath(__file__))
your_script_path = os.path.join(script_dir, script_name)

# Permissions are set inside the .sh script, only on the seed and target output folders
main_cmd = "bash {}".format(your_script_path)

# Create job script
sh_fn = f"{job_dir}/resample_to_91k_all_{job_suffix}.sh"
with open(sh_fn, 'w') as of:
    of.write(f"{slurm_cmd}\n{main_cmd}\n")

# Submit job
print("Submitting {} to queue".format(sh_fn))
os.system("sbatch {}".format(sh_fn))