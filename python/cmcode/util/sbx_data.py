"""Miscellaneous imaging data utilities"""
import glob
import os
import re
import logging
from typing import Optional, Sequence, Union

import numpy as np

from cmcode.util import paths


def get_trial_numbers_from_files(sbx_files: list[str]) -> tuple[np.ndarray, list[bool]]:
    """
    Extract trial numbers from SBX filenames (with or without file extension)
    1st output is the extracted numbers (int array)
    2nd output is the boolean mask of which files had a trial number
    """
    filenames = [os.path.split(filepath)[1] for filepath in sbx_files]
    trial_number_maybe_matches = [re.search(r'^[^_]+_\d+_(\d+)', fn) for fn in filenames]
    trial_number_matches = [m for m in trial_number_maybe_matches if m is not None]
    trial_numbers = np.array([int(match.group(1)) for match in trial_number_matches])
    return trial_numbers, [m is not None for m in trial_number_maybe_matches]


def find_sess_sbx_files(mouse_id: Union[int, str], sess_id: int, trials_to_include: Optional[Sequence[int]] = None,
                        trials_to_exclude: Optional[Sequence[int]] = None,
                        rec_type: str = 'learning_ppc', remove_ext: bool = False) -> list[str]:
    """Gets a list of SBX files for the given mouse, session, etc. Removes the ".sbx" if remove_ext is true."""
    image_dir = paths.get_raw_dir(mouse_id, rec_type)
    sbx_files = sorted(glob.glob(
        os.path.join(image_dir, f'{mouse_id}_{sess_id:03d}_*.sbx')))

    # remove any files that don't have a trial number for some reason
    trial_numbers, b_valid = get_trial_numbers_from_files(sbx_files)
    sbx_files = [f for f, bv in zip(sbx_files, b_valid) if bv]
    if not all(b_valid):
        logging.warning(f'Ignoring {sum(~np.array(b_valid))} .sbx files with no trial number')

    # apply trials_to_include
    if trials_to_include is not None:
        b_include = np.in1d(trial_numbers, trials_to_include)
    else:
        b_include = np.ones(trial_numbers.shape, dtype=bool)

    if trials_to_exclude is not None:
        b_include = b_include & ~np.in1d(trial_numbers, trials_to_exclude)

    trial_numbers = trial_numbers[b_include]
    if trials_to_include is not None and any(~np.in1d(trials_to_include, trial_numbers)):
        logging.warning('Not all requested trials were found')
    sbx_files = [f for f, bi in zip(sbx_files, b_include) if bi]

    # strip off extension if requested
    if remove_ext:
        sbx_files = [os.path.splitext(f)[0] for f in sbx_files]

    return sbx_files