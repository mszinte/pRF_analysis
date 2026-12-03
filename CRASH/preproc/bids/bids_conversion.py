"""
-----------------------------------------------------------------------------------------
bids_conversion.py
-----------------------------------------------------------------------------------------
Goal of the script:
Copy the events files from sourcedata to the BIDS dataset and create the subject/session
task events json (screen settings read from the experiment matFile of the session and
description of the events columns)
(adapted from nCSF/preproc/bids/bids_conversion.py; CRASH BIDS converted with BIDScoin,
no anat/fmap/func bidsification needed)
-----------------------------------------------------------------------------------------
Input(s):
sys.argv[1]: main project directory
sys.argv[2]: project name (correspond to directory)
sys.argv[3]: server group (e.g. 327)
-----------------------------------------------------------------------------------------
Output(s):
{subject}/{session}/func/*_events.tsv
{subject}/{session}/{subject}_{session}_task-{task}_events.json
-----------------------------------------------------------------------------------------
To run:
1. cd to function
>> cd ~/projects/pRF_analysis/CRASH/preproc/bids
2. run python command
python bids_conversion.py [main directory] [project name] [group]
-----------------------------------------------------------------------------------------
Example:
cd ~/projects/pRF_analysis/CRASH/preproc/bids
python bids_conversion.py /scratch/ulascombes/data CRASH 327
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
import sys
import glob
import shutil

# Personal imports
sys.path.append("{}/../../../analysis_code/utils".format(os.getcwd()))
from settings_utils import load_settings, get_bids_subject_sessions
sys.path.append("{}/../../utils".format(os.getcwd()))
from json_task_utils import create_subject_task_events_json

# Inputs
main_dir = sys.argv[1]
project_dir = sys.argv[2]
group = sys.argv[3]

# Load settings
base_dir = os.path.abspath(os.path.join(os.getcwd(), "../../../"))
settings_path = os.path.join(base_dir, project_dir, "settings.yml")
settings = load_settings([settings_path])
analysis_info = settings[0]
subjects = analysis_info["subjects"]
tasks = analysis_info["task_names"]
experiment_tasks = analysis_info['experiment_tasks']

bids_dir = "{}/{}".format(main_dir, project_dir)
for subject_pp in subjects:
    # BIDS subject and session (pipeline subject sub-XX_ses-YY if session_as_subject)
    subject, sessions = get_bids_subject_sessions(subject_pp, analysis_info)
    for session in sessions:

        # Copy events files from sourcedata to BIDS func folder
        events_fns = sorted(glob.glob("{}/sourcedata/{}/{}/func/*_events.tsv".format(
            bids_dir, subject, session)))
        for events_fn in events_fns:
            dst = "{}/{}/{}/func/{}".format(bids_dir, subject, session, os.path.basename(events_fn))
            print("copying {} -> {}".format(events_fn, dst))
            shutil.copyfile(events_fn, dst)

        # Create subject/session task events json
        for task in tasks:
            scan_direction = [task_info['scan_direction'] for task_info in experiment_tasks.values()
                              if task_info['bids_task'] == task][0]
            create_subject_task_events_json(bids_dir, subject, session, task,
                                            run="1", direction=scan_direction)

print("BIDS correction done.")

# Define permission cmd
print("Changing files permissions in {}/{}".format(main_dir, project_dir))
os.system("chmod -Rf 771 {}/{}".format(main_dir, project_dir))
os.system("chgrp -Rf {} {}/{}".format(group, main_dir, project_dir))
