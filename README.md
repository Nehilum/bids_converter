# bids_converter

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![Python](https://img.shields.io/badge/python-3.11%2B-blue)](https://www.python.org/downloads/)
[![pip](https://img.shields.io/badge/pip-supported-blue)](https://pip.pypa.io/)
[![uv](https://img.shields.io/badge/uv-supported-blue)](https://github.com/astral-sh/uv)


## Project Introduction

**bids_converter** is a community-driven Python tool designed to facilitate the conversion of neuroimaging data into the BIDS format. Whether you’re a researcher, developer, or enthusiast, you’re invited to extend, adapt, and apply this project to your needs—all under the permissive MIT License.

[//]: # (TODO: Human to fill in project introduction with your project's actual details and goals.)
Project Introduction: To convert wireless subdural ECoG recordings from *Macaca fuscata* into the iEEG-BIDS standard.

**What it does**
- Parses curated session metadata from `Condition/` and task-specific events from `Events/`
- Converts `CortecData/*.bin` (+ `.hdr`) into BIDS `ieeg/*.edf` with sidecars
- Auto-generates `channels.tsv`, `events.tsv`, 'electrodes.tsv', 'electrodes.json', 'coordsystem.json', session-level `scans.tsv`
- Creates dataset-level files: `dataset_description.json`, `participants.tsv`, `participants.json`, 'README.md', 'CHANGES.md'
- Handles daily recordings, session/run indexing, and basic interpolation for brief data gaps

---

## Getting Started

### Prerequisites

- **Python 3.11 or higher**
- **[uv](https://github.com/astral-sh/uv)** (optional, but recommended) or **pip**

### Installation

1. **Clone the repository:**
    ```
    git clone <repository-url>
    cd bids_converter
    ```

2. **Set up a virtual environment:**
    ```
    python -m venv venv
    source venv/bin/activate
    ```
    **Or with `uv`:**
    ```
    uv venv
    uv activate
    ```

3. **Install dependencies:**
    **With `uv`:**
    ```
    uv pip install .
    ```
    **Or as a package:**
    ```
    uv sync
    ```
    **With `pip`:**
    ```
    pip install .
    ```

## Usage
Just run two scripts to generate all.

```
cd src
python generate_global_files.py
python generate_bids.py
```

## Open Source & License

**bids_converter** is released under the [MIT License](https://opensource.org/licenses/MIT). This means:

- You **can** use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software.
- You **must** include the original copyright and license notices in all copies or substantial portions of the Software.
- The Software is provided **“AS IS”**, without warranty of any kind.
- The authors and copyright holders will **not** be liable for any claims, damages, or liabilities.

**If you use this project in your work, please consider citing it. Contributions and feedback are always welcome!**

---
