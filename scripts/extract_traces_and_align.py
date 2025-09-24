"""
Process sessions 18 (P167) and 38 (P194) with caiman, align the movies and match cells.

Note: data files prior to CNMF results are not publically available due to size limitations.
When the CNMF results are available, this code by default just loads them and does alignment. 
The code to do file conversion, motion correction, and CNMF is provided as documentation,
but is not runnable without raw data files.
"""
from dataclasses import dataclass
import os
from pathlib import Path
from typing import Optional, Sequence

import numpy as np

from cmcode import caiman_analysis as cma, alignment, set_root_data_path

# SET TO ACTUAL FIGURE8 DATA PATH (or set environment variable FIGURE8_ROOT_DATA_PATH):
if (root_data_path := os.environ.get('FIGURE8_ROOT_DATA_PATH')) is None:
    root_data_path = Path(__file__).resolve().parent.parent.parent / 'Figure8'
mouse_id = 517
rec_type = 'learning_ppc'
align_options = {'max_shifts': (10, 10), 'max_deviation_rigid': 3}

# class to hold info about each session
@dataclass
class SessionInfo:
    sess_id: int  # identifier for imaging session
    tag: Optional[str] = None  # additional disambiguating identifier (optional)

    # scanning mode is bidirectional; set pixel offset of odd rows from even rows to be corrected during conversion
    # (determined by manual examination)
    odd_row_offset: int = 0
    
    # manually accepted/rejected cell IDs (overriding automatic criterion, originally done in GUI)
    manual_accepted: Sequence[int] = ()
    manual_rejected: Sequence[int] = ()

    # estimate of relative position of FOV, in pixels, to help with alignment
    # can get this manually or with alignment.guess_yx_positions_multiple
    yx_position_guess: tuple[int, int] = (0, 0)


sessions = [
    SessionInfo(
        sess_id=18,
        odd_row_offset=2,
        manual_accepted=[],
        manual_rejected=[1080, 161, 1109],
        yx_position_guess=(-10, 40)
    ),
    SessionInfo(
        sess_id=38,
        odd_row_offset=3,
        manual_accepted=[857, 1230, 574],
        manual_rejected=[751],
        yx_position_guess=(0, 0)
    )
]


if __name__ == '__main__':
    set_root_data_path(root_data_path)

    try:
        for sess in sessions:
            try:
                sessinfo = cma.load_latest(mouse_id=mouse_id, sess_id=sess.sess_id, rec_type=rec_type)
                # make sure we are using the latest run
                sessinfo.select_cnmf_run(index=-1)

            except (RuntimeError, FileNotFoundError) as e:
                # NOTE: this code branch will not run without raw data files.
                sessinfo = cma.SessionAnalysis(mouse_id=mouse_id, sess_id=sess.sess_id, rec_type=rec_type)
                sessinfo.odd_row_offset = sess.odd_row_offset

                # convert to TIF (will just use provided TIF files in processed/learning_ppc/517/conversion unless force is True)
                sessinfo.convert_to_tif(
                    channel=0
                    # , force=True  # uncomment to overwrite results     
                )

                # saves to processed/learning_ppc/517/mcorr
                sessinfo.do_motion_correction(
                    # , force=True  # uncomment to overwrite results
                )

                # saves to processed/learning_ppc/517/cnmf
                sessinfo.do_cnmf(
                    # , force=True  # uncomment to overwrite results                
                )

                # apply manual acceptances/rejections
                assert sessinfo.cnmf_fit is not None, 'CNMF should be complete here'
                sessinfo.cnmf_fit.estimates.accepted_list = np.array(sess.manual_accepted, dtype=int)
                sessinfo.cnmf_fit.estimates.rejected_list = np.array(sess.manual_rejected, dtype=int)
                sessinfo.save(save_cnmf=True)

                # document the params that were used
                params_filename = str(Path(sessinfo.data_dir) / f'params_{sess.sess_id}.json')
                sessinfo.cnmf_fit.params.to_jsonfile(params_filename)

            # export so we can access in MATLAB (to processed/learning_ppc/517/export)
            sessinfo.save_estimates(format='.mat')
        
        # do multisession alignment (saves to processed/learning_ppc/517/export)
        sess_ids = [s.sess_id for s in sessions]
        yx_position_guesses = [s.yx_position_guess for s in sessions]
        grouptag = f'{sess_ids[0]}and{sess_ids[1]}'
        align_res = alignment.register_ROIs_multisession(
            mouse_id, sess_ids, use_accepted_only=False, align_options=align_options,
            thresh_cost=0.8, yx_position_guesses=yx_position_guesses, grouptag=grouptag
            # , force=True  # uncomment to overwrite results
        )

        # save thumbnail images (along left margin of fluoresence plots in Figure 8D)
        # these indices into the union of both sessions' cells were determined 
        # post-hoc from MATLAB figure code and simply pasted here
        # saves to processed/learning_ppc/517/export/thumbnails
        cells_to_highlight = np.array([610, 584, 717, 734, 693, 661, 692, 625, 694, 636]) - 1
        alignment.save_matched_thumbnails(align_res, cells_to_highlight, box_size=25)

    finally:
        # close cluster
        cma.setup_cluster(backend='single')