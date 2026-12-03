"""
-----------------------------------------------------------------------------------------
json_task_utils.py
-----------------------------------------------------------------------------------------
Goal of the script:
Utility functions to create the task events json of bio7 (pRF experiment prfexp7t)
(adapted from CRASH/utils/json_task_utils.py)
-----------------------------------------------------------------------------------------
Written by Uriel Lascombes (uriel.lascombes@laposte.net)
-----------------------------------------------------------------------------------------
"""

import json
import scipy.io
import os

def pRF_jsonn(const):
    pRF_metadata = {

        "onset": {
            "LongName": "Onset time",
            "Description": "Time at which the event occurred, relative to the start of the scan",
            "Units": "s"
        },

        "duration": {
            "LongName": "Duration",
            "Description": "Duration of the event",
            "Units": "s"
        },

        "run_number": {
            "LongName": "Run number",
            "Description": "Indicates the number of the run"
        },

        "trial_number": {
            "LongName": "Trial number",
            "Description": "Indicates the number of the trial"
        },

        "att_task": {
            "LongName": "Type of attentional task",
            "Description": "Indicates the type of attentional task performed during the run",
            "Levels": {
                "1": "task on fixation stimulus",
                "2": "task on bar stimulus"
            }
        },

        "bar_direction": {
            "LongName": "Direction of the bar movement",
            "Description": "Indicates the direction of the bar movement",
            "Units": "degrees",
            "Levels": {
                "1": "180 deg - left",
                "3": "270 deg - down",
                "5": "000 deg - right",
                "7": "090 deg - up",
                "9": "blank"
            }
        },

        "bar_period": {
            "LongName": "Bar pass period",
            "Description": "Period index of the bar pass within the run (1–9)"
        },

        "bar_step": {
            "LongName": "Bar step",
            "Description": (
                "Step number within a period: "
                "horizontal full screen (1–32), "
                "vertical full screen (1–18), "
                "aperture (1–18), or blank (1–10)"
            )
        },

        "stim_noise_ori": {
            "LongName": "Bar noise orientation",
            "Description": "Orientation of the bar noise",
            "Levels": {
                "1": "clockwise",
                "2": "counter-clockwise",
                "3": "none"
            }
        },

        "stim_stair_val": {
            "LongName": "Probe staircase kappa value",
            "Description": (
                "Staircase level (MATLAB index, 1-15) of the kappa value of the von Mises "
                "distribution used to filter the bar orientation noise (const.noise_kappa)"
            ),
            "Levels": {str(level): ("noise" if kappa == 0 else str(kappa))
                       for level, kappa in enumerate(const['noise_kappa'][0], start=1)}
        },

        "response_val": {
            "LongName": "Response correctness",
            "Description": "Indicates whether the participant response was correct",
            "Levels": {
                "0": "incorrect",
                "1": "correct",
                "n/a": "no response"
            }
        },

        "probe_time": {
            "LongName": "Probe onset time",
            "Description": "Time at which the oriented noise probe appeared",
            "Units": "s"
        },

        "reaction_time": {
            "LongName": "Reaction time",
            "Description": "Time from probe onset to participant response",
            "Units": "s"
        }
    }

    return pRF_metadata


def create_subject_task_events_json(base_dir, subject, session, task, run="1", direction="PA"):
    """
    Create the events JSON file of a subject, session and task (BIDS names).
    Combines screen metadata (read from the experiment matFile of the run, screen differs
    between sessions) and pRF task metadata into a single JSON file.

    Input:
        base_dir (str): BIDS dataset directory
        subject (str): BIDS subject (e.g. sub-2586443)
        session (str): BIDS session (e.g. ses-01)
        task (str): BIDS task (e.g. RETINO)
        run (str): run of the matFile used for the screen settings
        direction (str): phase encoding direction of the run
    """

    # Load the MATLAB file
    mat_file_fn = os.path.join(
        base_dir, "sourcedata", subject, session, "func",
        "{}_{}_task-{}_dir-{}_run-{}_matFile.mat".format(subject, session, task, direction, run))
    mat = scipy.io.loadmat(mat_file_fn)
    config = mat["config"][0, 0]
    scr = config["scr"][0, 0]
    const = config['const'][0, 0]

    # Task metadata (pRF experiment)
    task_metadata = pRF_jsonn(const)

    # Screen metadata
    screen_metadata = {
        "StimulusPresentation": {
            "ScreenDistance": float(scr["dist"][0][0] / 100),
            "ScreenOrigin": ["top", "left"],
            "ScreenRefreshRate": int(scr["hz"][0][0]),
            "ScreenSize": [
                float(scr["disp_sizeX"][0][0] / 1000),
                float(scr["disp_sizeY"][0][0] / 1000)
            ],
            "ScreenResolution": [
                int(scr["scr_sizeX"][0][0]),
                int(scr["scr_sizeY"][0][0])
            ]
        },
        "TaskName": task,
        "SoftwareName": "Psychtoolbox",
        "SoftwareVersion": ""
    }

    # Merge the two dictionaries into a single JSON
    full_metadata = screen_metadata.copy()
    full_metadata.update(task_metadata)

    # JSON file name
    task_json_fn = os.path.join(
        base_dir, subject, session,
        "{}_{}_task-{}_events.json".format(subject, session, task))

    # Write to the JSON file
    with open(task_json_fn, "w") as f:
        json.dump(full_metadata, f, indent=4)

    print("JSON created: {}".format(task_json_fn))
