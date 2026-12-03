"""
-----------------------------------------------------------------------------------------
copy_events_and_matfiles.py
-----------------------------------------------------------------------------------------
Goal of the script:
Copy events files and matlab files from the pRF experiment data folder (prfexp7t) to the
sourcedata of the BIDS dataset. Experiment subjects (e.g. sub-1773_30), sessions and task
(pRF) are renamed with the BIDS names (e.g. sub-3242715, ses-01, task-RETINO_dir-PA, run-1)
(adapted from CRASH/preproc/bids/copy_events_and_matfiles.py)
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: pRF experiment data directory
sys.argv[2]: BIDS dataset directory
sys.argv[3]: server group (e.g. 327)
-----------------------------------------------------------------------------------------
Output(s):
sourcedata/{subject}/{session}/func/*_events.tsv and *_matFile.mat
-----------------------------------------------------------------------------------------
To run:
1. cd to function
>> cd ~/projects/pRF_analysis/bio7/preproc/bids
2. run python command
python copy_events_and_matfiles.py [pRF data dir] [BIDS dataset dir] [group]
-----------------------------------------------------------------------------------------
Example:
cd ~/projects/pRF_analysis/bio7/preproc/bids
python copy_events_and_matfiles.py ~/projects/prfexp7t/data/BIO7 /scratch/ulascombes/data/bio7 327
-----------------------------------------------------------------------------------------
Written by Uriel Lascombes (uriel.lascombes@laposte.net)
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
import re
import sys
import glob
import subprocess

# Personal imports
sys.path.append("{}/../../../analysis_code/utils".format(os.getcwd()))
from settings_utils import load_settings, get_bids_subject_sessions

# Inputs
prf_dir = sys.argv[1]
bids_dir = sys.argv[2]
group = sys.argv[3]

# Load settings
base_dir = os.path.abspath(os.path.join(os.getcwd(), "../../../"))
settings_path = os.path.join(base_dir, "bio7", "settings.yml")
settings = load_settings([settings_path])
analysis_info = settings[0]
subjects = analysis_info['subjects']
experiment_subject_names = analysis_info.get('experiment_subject_names') or {}
experiment_session_names = analysis_info['experiment_session_names']
experiment_tasks = analysis_info['experiment_tasks']
bids_to_experiment_subject = {bids_sub: exp_sub for exp_sub, bids_sub in experiment_subject_names.items()}
bids_to_experiment_session = {bids_ses: exp_ses for exp_ses, bids_ses in experiment_session_names.items()}

for subject_pp in subjects:
    # BIDS subject and sessions
    subject, sessions = get_bids_subject_sessions(subject_pp, analysis_info)
    exp_subject = bids_to_experiment_subject.get(subject, subject)
    for session in sessions:
        exp_session = bids_to_experiment_session[session]

        # Find experiment files
        func_dir = '{}/{}/{}/func'.format(prf_dir, exp_subject, exp_session)
        add_dir = '{}/{}/{}/add'.format(prf_dir, exp_subject, exp_session)
        events_fn = sorted(glob.glob('{}/*events.tsv'.format(func_dir)))
        adds_fn = sorted(glob.glob('{}/*_matFile.mat'.format(add_dir)))
        if not events_fn:
            print("Warning: no events file in {}".format(func_dir))

        files_to_copy = []
        for src_file in events_fn + adds_fn:

            # Rename with BIDS subject, session, task, direction and run
            dst_filename = os.path.basename(src_file)
            dst_filename = dst_filename.replace(
                "{}_{}_".format(exp_subject, exp_session), "{}_{}_".format(subject, session))
            for exp_task, task_info in experiment_tasks.items():
                dst_filename = dst_filename.replace(
                    "task-{}_".format(exp_task),
                    "task-{}_dir-{}_".format(task_info['bids_task'], task_info['scan_direction']))
            dst_filename = re.sub(r"_run-0*(\d+)_", r"_run-\1_", dst_filename)

            dst_file = "{}/sourcedata/{}/{}/func/{}".format(
                bids_dir, subject, session, dst_filename)
            files_to_copy.append((src_file, dst_file))

        for src, dst in files_to_copy:
            print("copying {} -> {}".format(src, dst))
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            subprocess.run(["rsync", "-azv", src, dst], check=True)

# Define permission cmd
print('Changing files permissions in {}'.format(bids_dir))
os.system("chmod -Rf 771 {}".format(bids_dir))
os.system("chgrp -Rf {} {}".format(group, bids_dir))
