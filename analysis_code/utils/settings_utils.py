import yaml

def load_settings(file_paths):
    """
    Loads and merges settings from one or more YAML configuration files.

    Input:
        file_paths (list of str): List of paths to YAML configuration files.

    Output:
        values (dict): Merged 'value' entries from all YAML files.
        descriptions (dict): Merged 'description' entries from all YAML files.
        levels (dict): Merged 'levels' entries from all YAML files.
        level_descriptions (dict): Merged 'level-description' entries from all YAML files.
    """
    # Initialize dictionaries
    values = {}
    descriptions = {}
    levels = {}
    level_descriptions = {}

    for file_path in file_paths:
        with open(file_path, 'r') as file:
            settings = yaml.safe_load(file)

        for key in settings:
            values[key] = settings[key]['value']

            if 'description' in settings[key]:
                descriptions[key] = settings[key]['description']

            if 'levels' in settings[key]:
                levels[key] = settings[key]['levels']

            if 'level-description' in settings[key]:
                level_descriptions[key] = settings[key]['level-description']

    return values, descriptions, levels, level_descriptions


def get_bids_subject_sessions(subject, analysis_info):
    """
    Returns the BIDS/fMRIPrep subject and the sessions to process for a pipeline subject.

    Input:
        subject (str): subject name used in pp_data and pycortex (e.g. sub-01 or sub-01_ses-01)
        analysis_info (dict): settings values

    Output:
        bids_subject (str): subject name in BIDS/fMRIPrep folders (e.g. sub-01)
        sessions (list): sessions to process

    If the setting 'session_as_subject' is True (e.g. longitudinal design with one anatomy
    per session processed sessionwise by fMRIPrep) and subject is 'sub-XX_ses-YY', each
    session is a separate pipeline subject: returns ('sub-XX', ['ses-YY']).
    Otherwise (setting absent or False): returns (subject, analysis_info['sessions']).
    """
    if analysis_info.get('session_as_subject', False) and '_ses-' in subject:
        bids_subject, session = subject.split('_ses-', 1)
        return bids_subject, ['ses-{}'.format(session)]
    return subject, analysis_info['sessions']
