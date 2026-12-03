"""
-----------------------------------------------------------------------------------------
ncsf_stats_sbatch.py
-----------------------------------------------------------------------------------------
Goal of the script:
Run computation of nCSF stats (compute_ncsf_stats.py)
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (correspond to directory)
sys.argv[3]: subject name (e.g. sub-01)
sys.argv[4]: group (e.g. 327)
sys.argv[5]: server project number (e.g. b327)
-----------------------------------------------------------------------------------------
Output(s):
sh file for running batch command
-----------------------------------------------------------------------------------------
To run:
1. cd to function
>> cd ~/projects/pRF_analysis/nCSF/postproc/nCSF/postfit
2. run python command
>> python ncsf_stats_sbatch.py [main directory] [project] [subject] [group] [server]
-----------------------------------------------------------------------------------------
Exemple:
cd ~/projects/pRF_analysis/nCSF/postproc/nCSF/postfit
python ncsf_stats_sbatch.py /scratch/mszinte/data nCSF sub-01 327 b327
-----------------------------------------------------------------------------------------
Written by Martin Szinte (martin.szinte@gmail.com)
Edited by Uriel Lascombes (uriel.lascombes@laposte.net)
-----------------------------------------------------------------------------------------
"""

# Stop warnings
import warnings
warnings.filterwarnings("ignore")

# Debug
import ipdb
deb = ipdb.set_trace

# General imports
import os
import sys

# Inputs
main_dir = sys.argv[1]
project_dir = sys.argv[2]
subject = sys.argv[3]
group = sys.argv[4]
server_project = sys.argv[5]

# Personal imports
# [NCSF-PRFMODEL] AVANT : sys.path.append("{}/../../../utils".format(os.getcwd()))  (path of analysis_code/postproc/prf/postfit)
sys.path.append("{}/../../../../analysis_code/utils".format(os.getcwd()))
from pycortex_utils import set_pycortex_config_file
from settings_utils import load_settings

# Load settings
base_dir = os.path.abspath(os.path.join(os.getcwd(), "../../../../"))
settings_path = os.path.join(base_dir, project_dir, "settings.yml")
prf_settings_path = os.path.join(base_dir, project_dir, "prf-analysis.yml")
settings = load_settings([settings_path, prf_settings_path])
analysis_info = settings[0]

# Define cluster/server specific parameters
cluster_name  = analysis_info['cluster_name']
nb_procs = 1
memory_val = 48
hour_proc = 1

# Set pycortex db and colormaps
cortex_dir = "{}/{}/derivatives/pp_data/cortex".format(main_dir, project_dir)
set_pycortex_config_file(cortex_dir)

# Set folders
log_dir = "{}/{}/derivatives/pp_data/{}/log_outputs/".format(
    main_dir, project_dir, subject)
job_dir = "{}/{}/derivatives/pp_data/{}/jobs/".format(
    main_dir, project_dir, subject)
os.makedirs(log_dir, exist_ok=True)
os.makedirs(job_dir, exist_ok=True)

# define permission cmd
chmod_cmd = "chmod -Rf 771 {}/{}".format(main_dir, project_dir)
chgrp_cmd = "chgrp -Rf {} {}/{}".format(group, main_dir, project_dir)

slurm_cmd = """\
#!/bin/bash
#SBATCH -p {cluster_name}
#SBATCH -A {server_project}
#SBATCH --nodes=1
#SBATCH --mem={memory_val}gb
#SBATCH --cpus-per-task={nb_procs}
#SBATCH --time={hour_proc}:00:00
#SBATCH -e {log_dir}/{subject}_ncsf_stats_%N_%j_%a.err
#SBATCH -o {log_dir}/{subject}_ncsf_stats_%N_%j_%a.out
#SBATCH -J {subject}_ncsf_stats
""".format(server_project=server_project, cluster_name=cluster_name,
           nb_procs=nb_procs, hour_proc=hour_proc, 
           subject=subject, memory_val=memory_val, log_dir=log_dir)

# [NCSF-PRFMODEL] AVANT : compute_stats_cmd = "python compute_css_stats.py {} {} {} {}".format(
compute_stats_cmd = "python compute_ncsf_stats.py {} {} {} {}".format(
    main_dir, project_dir, subject, group)

# Create sh fn
sh_fn = "{}/{}_ncsf_stats.sh".format(job_dir, subject)

of = open(sh_fn, 'w')
of.write("{} \n{} \n{} \n{}".format(slurm_cmd, compute_stats_cmd, 
                                    chmod_cmd, chgrp_cmd))
of.close()

# Submit jobs
print("Submitting {} to queue".format(sh_fn))
os.system("sbatch {}".format(sh_fn))