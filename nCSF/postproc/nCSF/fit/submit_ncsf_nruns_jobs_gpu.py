"""
-----------------------------------------------------------------------------------------
submit_ncsf_nruns_jobs_gpu.py
-----------------------------------------------------------------------------------------
Goal of the script:
Create and submit ONE GPU job per subject running ncsf_fit_nruns_gpu.py (simulated
k-run experiments: fits on runs 1..k, leave-one-run-out inside runs 1..k and fits on
runs k+1..n, for every k, both hemispheres). One job keeps the queue short.
Same structure as submit_ncsf_jobs_gpu.py.
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (correspond to directory)
sys.argv[3]: subject name (e.g. sub-01)
sys.argv[4]: analysis name (e.g. nCSF, loads nCSF-analysis.yml)
sys.argv[5]: group (e.g. 327)
sys.argv[6]: server project (e.g. b327)
sys.argv[7]: (optional) values of k, e.g. "2-9" (default) or "2,3,4,6,8"
-----------------------------------------------------------------------------------------
Output(s):
.sh file to execute in server, logs in {output_folder}_nruns/log_outputs
-----------------------------------------------------------------------------------------
To run:
0. use a python environment where prfmodel is installed (https://github.com/popylar-org/prfmodel);
   the job runs with the same python interpreter as this script
1. cd to function
>> cd ~/projects/pRF_analysis/nCSF/postproc/nCSF/fit
2. run python command
python submit_ncsf_nruns_jobs_gpu.py [main directory] [project name] [subject]
                                     [analysis name] [group] [server project] [k values]
-----------------------------------------------------------------------------------------
Exemple:
cd ~/projects/pRF_analysis/nCSF/postproc/nCSF/fit
python submit_ncsf_nruns_jobs_gpu.py /scratch/mszinte/data nCSF sub-01 nCSF 327 b327 2-9
-----------------------------------------------------------------------------------------
Written by Martin Szinte (martin.szinte@gmail.com)
and Uriel Lascombes (uriel.lascombes@laposte.net)
-----------------------------------------------------------------------------------------
"""
# Stop warnings
import warnings
warnings.filterwarnings("ignore")

# General imports
import os
import sys
from importlib.util import find_spec

PRFMODEL_URL = "https://github.com/popylar-org/prfmodel"
missing_packages = [package for package in ['prfmodel', 'keras', 'torch'] if find_spec(package) is None]
if missing_packages:
    raise ImportError(
        "Missing python package(s) for the GPU nCSF fit: {}\n"
        "Please install prfmodel and its dependencies in the python environment used to run this script,\n"
        "see {}\n"
        "(current python: {})".format(', '.join(missing_packages), PRFMODEL_URL, sys.executable))

# Personal imports
script_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.abspath(os.path.join(script_dir, "../../../../analysis_code/utils")))
from settings_utils import load_settings
from pycortex_utils import set_pycortex_config_file

# Inputs
main_dir = sys.argv[1]
project_dir = sys.argv[2]
subject = sys.argv[3]
analysis_name = sys.argv[4]
group = sys.argv[5]
server_project = sys.argv[6]
k_arg = sys.argv[7] if len(sys.argv) > 7 else "2-9"

# GPU job settings
cluster_name = 'hopper'     # GPU
nb_gpus = 1
nb_procs = 4
memory_val = 64             # RAM (GB): the 10 runs of one hemisphere are kept in memory
hour_proc = 8               # ~120 fits of ~1 min for k = 2-9; finished fits are skipped if resubmitted
fit_script = 'ncsf_fit_nruns_gpu.py'

# Load settings (same order as ncsf_fit_gpu.py)
base_dir = os.path.abspath(os.path.join(script_dir, "../../../../"))
settings_fns = [os.path.join(base_dir, project_dir, "settings.yml"),
                os.path.join(base_dir, project_dir, "prf-analysis.yml"),
                os.path.join(base_dir, project_dir, f"{analysis_name}-analysis.yml")]
analysis_info = load_settings([fn for fn in settings_fns if os.path.isfile(fn)])[0]
output_folder = analysis_info['output_folder']

# pycortex config set once here, before the job starts (avoids the config file race seen with parallel jobs)
set_pycortex_config_file("{}/{}/derivatives/pp_data/cortex".format(main_dir, project_dir))

# Define directories
nruns_dir = "{}/{}/derivatives/pp_data/{}/fsnative/{}_nruns".format(main_dir, project_dir, subject, output_folder)
logs_dir = "{}/log_outputs".format(nruns_dir)
os.makedirs("{}/jobs".format(nruns_dir), exist_ok=True)
os.makedirs(logs_dir, exist_ok=True)

# define permission cmd
chmod_cmd = "chmod -Rf 771 {}/{}".format(main_dir, project_dir)
chgrp_cmd = "chgrp -Rf {} {}/{}".format(group, main_dir, project_dir)

env_cmd = """\
cd {script_dir}
echo "python: {python}"
nvidia-smi""".format(script_dir=script_dir, python=sys.executable)

job_name = "{}_{}-ncsf_nruns_gpu_fit".format(subject, analysis_name)
slurm_cmd = """\
#!/bin/bash
#SBATCH -p {cluster_name}
#SBATCH -A {server_project}
#SBATCH --nodes=1
#SBATCH --gres=gpu:{nb_gpus}
#SBATCH --mem={memory_val}gb
#SBATCH --cpus-per-task={nb_procs}
#SBATCH --time={hour_proc}:00:00
#SBATCH -e {log_dir}/{job_name}_%N_%j.err
#SBATCH -o {log_dir}/{job_name}_%N_%j.out
#SBATCH -J {job_name}
""".format(server_project=server_project, cluster_name=cluster_name, nb_gpus=nb_gpus, nb_procs=nb_procs,
           hour_proc=hour_proc, memory_val=memory_val, log_dir=logs_dir, job_name=job_name)

fit_cmd = "{} {} {} {} {} {} {}".format(sys.executable, fit_script, main_dir, project_dir, subject,
                                        analysis_name, k_arg)

sh_fn = "{}/jobs/{}.sh".format(nruns_dir, job_name)
with open(sh_fn, 'w') as of:
    of.write("{} \n{} \n{} \n{} \n{}".format(slurm_cmd, env_cmd, fit_cmd, chmod_cmd, chgrp_cmd))

# Submit job
print("Submitting {} to queue".format(sh_fn))
os.system("sbatch {}".format(sh_fn))
