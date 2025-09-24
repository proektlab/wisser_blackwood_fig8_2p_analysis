# Figure 8 Code

Reproduces Figure 8 from Wisser, Blackwood et al., 2025 (iScience)

## Python (Motion correction/source extraction using CaImAn and session alignment/cell matching)

### Installation

Required data: Figure8.zip from https://zenodo.org/records/17117612. Download and unzip, preferably to the same folder containing Figure8_code.

Note: data files prior to CNMF results are not publically available due to size limitations.
When the CNMF results are available, this code by default just loads them and does alignment. 
The code to do file conversion, motion correction, and CNMF is provided as documentation,
but is not runnable without raw data files.

Dependencies (download and install using `pip install <path>`):
- [CaImAn version 1.11.4-dev.wisserblackwood2025](https://github.com/proektlab/CaImAn/tree/v1.11.4-dev.wisserblackwood2025)
    - If using conda: install dependencies first using `mamba env create -f environment.yml -n caiman; conda activate caiman`. See the CaImAn [installation page (development-mode install)](https://github.com/flatironinstitute/CaImAn/blob/main/docs/source/Installation.rst#section-1b-development-mode-install) for more details.
- [Mesmerize-core version 0.4.0-dev.wisserblackwood2025](https://github.com/proektlab/mesmerize-core/tree/v0.4.0-dev.wisserblackwood2025)
- cmcode located in this archive under `Figure8_code/python`

### To run:

1. Activate the Python environment containing cmcode
2. (Optional) If Figure8 is not a sibling directory to Figure8_code, set the path to it by doing one of the following:

    - Set the environment variable FIGURE8_ROOT_DATA_PATH
    - In `Figure8_code/scripts/extract_traces_and_align.py`, on line 20, set `root_data_path` to your actual path.

3. Run `Figure8_code/scripts/extract_traces_and_align`.

## MATLAB (Loading traces and matching data and producing the figure)

### Installation

Required data: Figure8.zip from https://zenodo.org/records/17117612. Download and unzip, preferably to the same folder containing Figure8_code.

If Figure8 is not a sibling directory to Figure8_code, set the path to it by doing one of the following:
- Set the environment variable FIGURE8_ROOT_DATA_PATH
- In `Figure8_code/scripts/plot_traces.m`, on line 23, set `root_dir` to your actual path.


Required: A Python environment that includes pandas (to load .pkl files).
- An environment created to run the Python code, as detailed above, is sufficient.
- Set the path to the Python executable by doing one of the following:
    - Initialize Python in MATLAB using `pyenv` before running the script
    - Set the environment variable FIGURE8_PYTHON_PATH
    - Set the path to Python on line 11 of `Figure8_code/scripts/plot_traces.m`

Add `Figure8_code/matlab` to your MATLAB path, including subdirectories.

### To run:

Run `Figure8_code/scripts/plot_traces.m`.