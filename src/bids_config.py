from pathlib import Path
from typing import Dict, Tuple

READMETEXT = [
    "Longitudinal Multitask Wireless ECoG Data from Two Fully Implanted Macaca fuscata — README",
    "",
    "## Overview",
    "This repository contains a wireless subdural ECoG (iEEG) dataset from *Macaca mulatta* monkeys,",
    "organized in compliance with the iEEG-BIDS specification.",
    "Recordings were acquired daily using a wireless, inductively powered implant;",
    "data are curated and exported into BIDS to support reproducible neuroscience.",
    "",
    "Keywords: wireless subdural ECoG, iEEG, Macaca mulatta, BIDS-compliant dataset,",
    "longitudinal recordings, task-based neurophysiology",
    "",
    "## BIDS Organization",
    "- dataset_description.json",
    "- participants.tsv, participants.json",
    "- README.md, CHANGES.md",
    "- sub-<id>/ses-<index>/ieeg/ (with *_ieeg.edf, *_ieeg.json, *_channels.tsv, *_events.tsv, *_scans.tsv, *_electrodes.tsv, *_electrodes.json, *_coordsystem.json)",
    "",
    "## Tasks",
    "Tasks include rest, pressing, reaching, listening, sep.",
    "Only curated and validated tasks are exported.",
    "",
    "## Signals and Channels",
    "- Uniform sampling rate per file.",
    "- channels.tsv lists physiological (ECoG), trigger (TRIGGER) and auxiliary channels (MISC).",
    "",
    "## Usage",
    "This dataset can be loaded with BIDS-compatible toolboxes such as MNE-Python, FieldTrip, or EEGLAB.",
    "Inspect *_events.tsv for task timing and *_channels.tsv for channel information.",
    "",
    "## Participants",
    "Each subject corresponds to an individual monkey (e.g., sub-monkeyb, sub-monkeyc).",
    "",
    "## Ethics",
    "All animal procedures complied with Japanese laws and institutional regulations, including the Science Council of Japan Guidelines for Proper Conduct of Animal Experiments and national standards on pain relief and euthanasia, and were approved by the Animal Experiment Committee — The University of Osaka (approval FBS-25-002). ",
    "",
    "## License and Citation",
    "License: CC BY 4.0",
    "Citation: [Authors], “[Dataset Title],” [Repository/DOI], [Year].",
    "",
    "## Contact",
    "Maintainer: Huixiang Yang, The University of Osaka, yanghuixiang@bci.med.osaka-u.ac.jp",
    "For issues, please use the repository issue tracker."
]

dataset_description = {
    "Name": "Longitudinal Multitask Wireless ECoG Data from Two Fully Implanted Macaca fuscata",
    "BIDSVersion": "1.9.0",
    "DatasetType": "raw",
    "GeneratedBy": [
    {
      "Name": "custom-bids-converter",
      "Version": "1.0",
      "Description": "Python script that converts raw .bin recordings to BIDS iEEG structure"
    }
    ],
    "Authors": ["Huixiang Yang", "Ryohei Fukuma", "Kotaro Okuda", "Takufumi Yanagisawa"],
    "HowToAcknowledge": "Please cite our Scientific Data article once available. Provisional citation: []",
    "Funding": ["Grant JPMJER1801 from JST, JPMJMS2012 (TY) from Moonshot R&D, JPMJCR18A5 (TY) from CREST, JPMJCR24U2 (TY) from AIP"],
    "ReferencesAndLinks": [""],
    "DatasetDOI": "",
    "License": " CC BY 4.0",
    "SourceDatasets": [
    {
      "Name": "In-house raw recordings",
      "URL": "n/a",
      "Version": "2024-12-27",
      "Notes": "This dataset was derived directly from in-house raw .bin recordings acquired with a custom acquisition system (not publicly released)."
    }
  ]
}
participants_data = [
    ["participant_id", "species", "sex", "age"],      # table header
    ["sub-monkeyb", "Macaca fuscata", "F", "9"],      # Boss
    ["sub-monkeyc", "Macaca fuscata", "F", "8"]       # Carol
]

participants_json_content = {
    "participant_id": {
        "LongName": "Participant (monkey) ID",
        "Description": "Unique participant ID following BIDS conventions."
    },
    "species": {
        "LongName": "Species",
        "Description": "Monkey species."
    },
    "sex": {
        "LongName": "Sex",
        "Description": "Biological sex of the subject (M/F)."
    },
    "age": {
        "LongName": "Age (in years)",
        "Description": "Age of the monkey at the start of experiment."
    }
}

# Mapping from subject name to BIDS ID
MAP_SUB_NAME_TO_ID = {
    "Carol": "monkeyc",
    "Boss": "monkeyb"
}
MONKEY_NAMES = ["Boss", "Carol"]

# Task mapping information
TASK_MAPPING_INFO = {
    "association": {
        "use_flag": False,
        "mapped_name": "association",
        "description": "",
    },
    "association_electric": {
        "use_flag": False,
        "mapped_name": "association_electric",
        "description": "",
    },
    "piano": {
        "use_flag": True,
        "mapped_name": "listening",
        "description": "The monkeys passively listened to auditory stimuli presented through speakers positioned 1 meter in front of them while maintaining a stable posture.",
    },
    "pressing": {
        "use_flag": True,
        "mapped_name": "pressing",
        "description": "The monkey pressed one of two target buttons after receiving a start command, freely choosing between the left or right button while maintaining initial stillness on a central home button.",
    },
    "reaching": {
        "use_flag": True,
        "mapped_name": "reaching",
        "description": "The monkeys reached toward a food item placed 30 cm from a central home button using the instructed hand.",
    },
    "rest": {
        "use_flag": True,
        "mapped_name": "rest",
        "description": "Resting-state recordings captured spontaneous neural activity while the monkeys were awake and restrained to minimize movement.",
    },
    "SEP": {
        "use_flag": True,
        "mapped_name": "sep",
        "description": "Cortical responses to median nerve stimulation were recorded as electrical pulses were delivered to the left or right wrist via surface electrodes.",
    },
    "word": {
        "use_flag": False,
        "mapped_name": "word",
        "description": "",
    }
}
templates = {
    "rest": {
        "onset":        {"Description": "Event onset time relative to run start", "Units": "s"},
        "duration":     {"Description": "Event duration", "Units": "s"},
        "trial_type":   {"Description": "Type of event",
                         "Levels": {"rest_start": "Beginning of eyes-open resting state block (single row event)"}},
        "stim_file":    {"Description": "Associated stimulus file name if any, else 'n/a'"},
        "response_type":{"Description": "Response effector or button label if any, else 'n/a'"},
        "response_time":{"Description": "Latency between stimulus and response when applicable", "Units": "s"},
    },
    "sep": {
        "onset":      {"Description": "Pulse onset", "Units": "s"},
        "duration":   {"Description": "Pulse duration", "Units": "s"},
        "trial_type": {"Description": "Type of event",
                       "Levels": {"ssep_stim": "Somatosensory electrical pulse on"}},
        "stim_side":  {"Description": "Side of stimulation",
                       "Levels": {"Left": "Left wrist stimulation", "Right": "Right wrist stimulation"}},
        "amplitude_mA": {"Description": "Stimulation current amplitude", "Units": "mA"},
        "response_type":{"Description": "Response effector/button if present, else 'n/a'"},
        "response_time":{"Description": "Response latency if present", "Units": "s"},
    },
    "listening": {
        "onset":      {"Description": "Stimulus onset", "Units": "s"},
        "duration":   {"Description": "Stimulus duration", "Units": "s"},
        "trial_type": {"Description": "Type of event",
                       "Levels": {"stimulus_on": "Auditory stimulus onset"}},
        "stim_file":  {"Description": "Presented audio file name (e.g., 'DoMi.wav')"},
        "response_type":{"Description": "Participant response effector if any, else 'n/a'"},
        "response_time":{"Description": "Response latency if present", "Units": "s"},
    },
    "word": {
        "onset":      {"Description": "Stimulus onset", "Units": "s"},
        "duration":   {"Description": "Stimulus duration", "Units": "s"},
        "trial_type": {"Description": "Type of event",
                       "Levels": {"stimulus_on": "Auditory stimulus onset"}},
        "stim_file":  {"Description": "Presented audio file name"},
        "response_type":{"Description": "Participant response effector if any, else 'n/a'"},
        "response_time":{"Description": "Response latency if present", "Units": "s"},
    },
    "pressing": {
        "onset":      {"Description": "Detected movement/press onset", "Units": "s"},
        "duration":   {"Description": "Not applicable for discrete keypress events", "Units": "s"},
        "trial_type": {"Description": "Type of event",
                       "Levels": {"movement_start": "Onset of button press from start-button-referenced parsing",
                                  "movement_done":  "Response button press when there is no start-button reference"}},
        "stim_file":  {"Description": "Task has no external stimulus; set to 'n/a'"},
        "response_type":{"Description": "Which response button was pressed",
                         "Levels": {"left_button": "Left-side button",
                                    "right_button":"Right-side button"}},
        "response_time":{"Description": "Latency if defined by paradigm; 'n/a' in current script", "Units": "s"},
    },
    "reaching": {
        "onset":      {"Description": "Detected reach movement onset", "Units": "s"},
        "duration":   {"Description": "Not applicable for discrete movement onset events", "Units": "s"},
        "trial_type": {"Description": "Type of event",
                       "Levels": {"movement_start": "Reach movement onset",
                                  "movement_done":  "Reach movement done (= response button) when no start-button"}},
        "stim_file":  {"Description": "No external stimulus; 'n/a'"},
        "response_type":{"Description": "Effector used for the reach",
                         "Levels": {"left_hand": "Left hand reach",
                                    "right_hand":"Right hand reach"}},
        "response_time":{"Description": "Latency if defined by paradigm; 'n/a' in current script", "Units": "s"},
    },
}

coord_description = {
    "iEEGCoordinateSystem": "Other",
    "iEEGCoordinateSystemDescription": "Relative 2D sheet-based coordinate system. The monkeys were implanted with one ECoG electrodes sheet for each hemisphere (left: CH01-CH16; right: CH17-CH32). As no MRI, CT or intraoperative images were available, X and Y coordinates of each electrode were derived from the manufacturer's sheet design drawing, where z coordinates were set to 0. The origin was set at the first channel of each sheet (CH01 and CH17). Notably, because the relative position of the left and right sheets are unavailable, the coordinate systems for the left and right sheets are independent. The sheets were implanted so that CH01 and CH17 lie most posterior within their respective sheets. In essence, an increase in x and y values on the left sheet corresponds to an anterior and antero-left location in the brain, respectively. On the other hand, an increase in x and y values for the right sheet indicates more posterior and antero-left locations, respectively.",
    "iEEGCoordinateUnits": "mm",
    "iEEGCoordinateProcessingDescription": "The electrode positions (x, y) were computed from the ECoG sheet design. The left and right sheets were handled independently, each with its own origin and coordinate axes. No coregistration with the subject's MRI/CT or standard space was performed.",
    "iEEGCoordinateProcessingReference": "n/a"
}

electrodes_description = {
        "x": {
            "Description": "Electrode x-coordinate in the coordinate system defined in coordsystem.json",
            "Units": "mm"
        },
        "y": {
            "Description": "Electrode y-coordinate in the coordinate system defined in coordsystem.json",
            "Units": "mm"
        },
        "z": {
            "Description": "Electrode z-coordinate in the coordinate system defined in coordsystem.json",
            "Units": "mm"
        },
        "material": {
            "Description": "Electrode contact material (e.g., Pt/Ir 90/10)"
        },
        "type": {
            "Description": "Electrode type (e.g., ECoG, SEEG, EEG). "
                           "Note: official BIDS requires type in channels.tsv; "
                           "here we keep it as an extra column for clarity."
        },
        "group": {
            "Description": "Electrode group/array label (e.g., Left_Sheet, Right_Sheet, Left_Ref, Right_Ref)"
        },
        "hemisphere": {
            "Description": "Hemisphere label",
            "Levels": {
                "L": "Left hemisphere",
                "R": "Right hemisphere"
            }
        },
        "impedance": {
        "Description": "Electrode impedance measured prior to recording.",
        "Units": "kOhm"
        },
    }

COORDINATE = {
  "defaults": {
    "size": 2.0,
    "material": "Pt/Ir 90/10",
    "type": "ECoG"
  },
  "group_defaults": {
    "Left_Sheet": { "hemisphere": "L" },
    "Right_Sheet": { "hemisphere": "R" },
    "Left_Ref": { "hemisphere": "L" },
    "Right_Ref": { "hemisphere": "R" }
  },
  "electrodes": [
    {"name":"CH01","x":0.0,"y":0.0,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH02","x":0.0,"y":7.0,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH03","x":0.0,"y":14.0,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH04","x":0.0,"y":21.0,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH05","x":5.0,"y":1.5,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH06","x":5.0,"y":6.5,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH07","x":5.0,"y":11.5,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH08","x":5.0,"y":16.5,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH09","x":5.0,"y":23.5,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH10","x":5.0,"y":30.5,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH11","x":0.5,"y":25.0,"z":0.0,"group":"Left_Ref"},
    {"name":"CH12","x":10.0,"y":3.0,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH13","x":10.0,"y":8.0,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH14","x":10.0,"y":13.0,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH15","x":10.0,"y":18.0,"z":0.0,"group":"Left_Sheet"},
    {"name":"CH16","x":10.0,"y":25.0,"z":0.0,"group":"Left_Sheet"},

    {"name":"CH17","x":0.0,"y":0.0,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH18","x":0.0,"y":7.0,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH19","x":0.0,"y":14.0,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH20","x":0.0,"y":21.0,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH21","x":-5.0,"y":1.5,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH22","x":-5.0,"y":6.5,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH23","x":-5.0,"y":11.5,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH24","x":-5.0,"y":16.5,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH25","x":-5.0,"y":23.5,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH26","x":-5.0,"y":30.5,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH27","x":-0.5,"y":25.0,"z":0.0,"group":"Right_Ref"},
    {"name":"CH28","x":-10.0,"y":3.0,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH29","x":-10.0,"y":8.0,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH30","x":-10.0,"y":13.0,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH31","x":-10.0,"y":18.0,"z":0.0,"group":"Right_Sheet"},
    {"name":"CH32","x":-10.0,"y":25.0,"z":0.0,"group":"Right_Sheet"}
  ]
}

# Data and output directories
DATA_DIR_PATH = Path("/work/project/ECoG_Monkey/01_Data")
BIDS_DATA_DIR_PATH = Path("/work/project/ECoG_Monkey/BIDS_test_clean")
# DATA_CONFIG_FILE_PATH = Path("..") / "config.json"
# SAMPLES_FILE_DEFAULT = Path("..") / "samples.json"

script_path = Path(__file__)
script_dir = script_path.absolute().parent
project_dir = script_dir.parent
DEFAULT_BIDS_ROOT = project_dir / "BIDS_data"
DATA_CONFIG_FILE_PATH = project_dir / "config.json"
SAMPLES_FILE_DEFAULT = project_dir / "samples.json"
