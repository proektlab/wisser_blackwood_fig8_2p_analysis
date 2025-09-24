from copy import deepcopy
from dataclasses import dataclass
from datetime import date
from itertools import pairwise
import logging
import math
import os
import pickle
from typing import Optional, Sequence, Union

from caiman.base.rois import com, distance_masks, find_matches
from caiman.motion_correction import tile_and_correct, get_patch_centers, interpolate_shifts
import cv2
import numpy as np
from numpy.typing import ArrayLike
import pandas as pd
from pandas._libs.missing import NAType
from scipy import sparse, ndimage

from cmcode import caiman_analysis as cma
from cmcode.cmcustom import compute_matching_performance
from cmcode.util import footprints
from cmcode.util.image import BorderSpec, remap_points
from cmcode.util.naming import make_sess_names
from cmcode.util.paths import get_processed_dir, make_timestamped_filename, get_latest_timestamped_file
from cmcode.util.types import NoMultisessionResults, MaybeSparse


# ----------- Main alignment / ROI registration functions ---------- #
# - align_templates: just align 2 recordings based on provided template images
# - register_ROIs: optionally align and then match ROIs between 2 recordings
# - align_templates_multiple: like align_templates but for N >= 2 recordings
# - register_ROIs_multiple: like register_ROIs but for N >= 2 recordings
# - align_templates_multisession: like align_templates_multisession but loading from SessionAnalysis objects
# - register_ROIs_multisession: like register_ROIs_multiple but loading from SessionAnalysis objects


def align_templates(template1: np.ndarray, template2: np.ndarray, use_opt_flow=False,
                    align_options: Optional[dict] = None, n_planes=1, border: Union[BorderSpec, int] = 0,
                    template2_shift_guess: tuple[float, float] = (0, 0)) -> tuple[np.ndarray, np.ndarray]:
    """
    Do just the template alignment step of registerROIs. This is just a single iteration of the
    motion-correction algorithm (or optical flow, if use_opt_flow is True) with some defaults
    that help align images that are not highly similar. Does not require CNMF results.
    The direction is template2 is aligned to fit template1. Return values are x_remap, y_remap
    to be fed into cv2.remap in order to warp session 2 images or ROIs to fit session 1.
    n_planes (positive int): If != 1, separate planes along x axis before aligning.
    border: border to exclude when doing alignment
    template2_shift_guess: (Y, X) amount to shift each plane of template 2 before attempting alignment.
        The resulting remaps will include this shift.
    
    Ouptupt: (x_remap, y_remap) to be used in remap_image, etc.
    """
    dims = template1.shape
    if template2.shape != dims:
        raise ValueError('Templates must have matching dimensions')
    
    if dims[1] % n_planes != 0:
        raise ValueError('Template width is not a multiple of the # of planes')

    if isinstance(border, int):
        border = BorderSpec.equal(border)
    
    x_plane_remaps = []
    y_plane_remaps = []
    planes1 = np.split(template1, n_planes, axis=1)
    planes2 = np.split(template2, n_planes, axis=1)
    for k_plane, (plane1, plane2) in enumerate(zip(planes1, planes2)):
        plane_dims = plane1.shape
        plane_inds = tuple(np.arange(0., dim).astype(np.float32) for dim in plane_dims)

        guess_y, guess_x = template2_shift_guess
        if guess_y != 0 or guess_x != 0:
            # shift plane2 based on shift guess and adjust borders
            plane2 = ndimage.shift(plane2, template2_shift_guess)
            if guess_y > 0:
                border.top += math.ceil(guess_y)
            else:
                border.bottom += math.ceil(-guess_y)
            if guess_x > 0:
                border.left += math.ceil(guess_x)
            else:
                border.right += math.ceil(-guess_x)

        # get just non-blacked out center to compute transform
        center_slices = border.slices(plane_dims)
        center1 = plane1[center_slices].copy()  # necessary to avoid mutating original array
        center2 = plane2[center_slices].copy()
        center_dims = center1.shape
        center_inds = (plane_inds[0][center_slices[0]], plane_inds[1][center_slices[1]])

        # scale center to range from 0 to 1
        center1 -= center1.min()
        center1 /= center1.max()
        center2 -= center2.min()
        center2 /= center2.max()

        if use_opt_flow:
            # don't think this is necessary
            # center1_norm = np.uint8(center1 * (center1 > 0) * 255)
            # center2_norm = np.uint8(center2 * (center2 > 0) * 255)
            flow = np.empty(center1.shape + (2,), dtype=np.float32)
            cv2.calcOpticalFlowFarneback(center1, center2, flow, 0.5, 3, 128, 3, 7, 1.5, 0)
            shifts_x_center = flow[:, :, 0]
            shifts_y_center = flow[:, :, 1]

            # repeat edge values to fill in border
            shifts_x_full = interpolate_shifts(shifts_x_center, center_inds, plane_inds)
            shifts_y_full = interpolate_shifts(shifts_y_center, center_inds, plane_inds)
        else:
            align_defaults = {
                "strides": (16, 16),
                "overlaps": (16, 16),
                "max_shifts": (10, 10),
                "shifts_opencv": True,
                "upsample_factor_grid": 4,
                "shifts_interpolate": True,
                "max_deviation_rigid": 2
                # any other argument to tile_and_correct can also be used in align_options
            }

            if align_options is not None:
                # override defaults with input options
                align_defaults.update(align_options)
            align_options = align_defaults

            shifts = tile_and_correct(center2, center1, **align_options)[1]

            if align_options["max_deviation_rigid"] == 0:
                # repeat rigid shifts to size of the image
                assert isinstance(shifts, tuple)
                shifts_x_center = np.full(center_dims, -shifts[1])
                shifts_y_center = np.full(center_dims, -shifts[0])

                # repeat edge values to fill in border
                shifts_x_full = interpolate_shifts(shifts_x_center, center_inds, plane_inds)
                shifts_y_full = interpolate_shifts(shifts_y_center, center_inds, plane_inds)
            else:
                # piecewise - interpolate from patches to get shifts per pixel
                patch_centers = get_patch_centers(
                    center_dims, overlaps=align_options["overlaps"], strides=align_options["strides"],
                    shifts_opencv=align_options["shifts_opencv"],
                    upsample_factor_grid=align_options["upsample_factor_grid"])
                # account for border
                patch_centers = (np.array(patch_centers[0]) + border.top,
                                 np.array(patch_centers[1]) + border.left)
                patch_grid = tuple(len(centers) for centers in patch_centers)
                _sh_ = np.stack(shifts, axis=0)

                # reshape each shift vector to (Y, X) shape
                shifts_x = np.reshape(_sh_[:, 1], patch_grid, order='C').astype(np.float32)
                shifts_y = np.reshape(_sh_[:, 0], patch_grid, order='C').astype(np.float32)

                # interpolate, also filling in edge values
                shifts_x_full = interpolate_shifts(-shifts_x, patch_centers, plane_inds)
                shifts_y_full = interpolate_shifts(-shifts_y, patch_centers, plane_inds)

        y_grid, x_grid = np.meshgrid(*plane_inds, indexing='ij')
        x_grid += k_plane * plane_dims[1]  # account for the fact that we're on the nth plane
        x_remap = (shifts_x_full + x_grid - guess_x).astype(np.float32)
        y_remap = (shifts_y_full + y_grid - guess_y).astype(np.float32)
        
        x_plane_remaps.append(x_remap)
        y_plane_remaps.append(y_remap)
    
    x_remap = np.concatenate(x_plane_remaps, axis=1)
    y_remap = np.concatenate(y_plane_remaps, axis=1)
    return x_remap, y_remap


def align_templates_multiple(
        templates: Sequence[np.ndarray], borders: Optional[Sequence[Union[BorderSpec, int]]] = None,
        use_opt_flow=False, align_options: Optional[dict] = None, n_planes=1,
        yx_position_guesses: Union[Sequence, np.ndarray, None] = None) -> list[tuple[np.ndarray, np.ndarray]]:
    """
    Align a series of templates in an iterative fashion (1 to 2, 2 to 3, ..., n-1 to n).
    Returns a list of n-1 tuples (x_remap, y_remap) which can be passed on to register_ROIs_multiple.
    yx_position_guesses: relative position of each template in (y, x) image coordinates, used as a hint for alignment.
        Shape should be n_templates x 2.
    """
    n_templates = len(templates)

    if borders is None:
        borders = [0] * n_templates
    
    if yx_position_guesses is None:
        yx_position_guesses = np.zeros((n_templates, 2))
    else:
        yx_position_guesses = np.array(yx_position_guesses)
        if yx_position_guesses.shape[0] != n_templates:
            raise ValueError('Height of position guesses matrix does not match number of templates')
        if yx_position_guesses.shape[1] != 2:
            raise ValueError('Width of position guesses matrix should be 2 (y, x)')
    
    # align each pair of sessions
    xy_remaps: list[tuple[np.ndarray, np.ndarray]] = []

    # always warp the first session, so it should be 'template2'
    for (template2, border2, pos2), (template1, border1, pos1) in pairwise(zip(templates, borders, yx_position_guesses)):
        border = BorderSpec.max(border1, border2)
        # the guess is how to shift template 2, so we want to subtract its current position and add the position of template 1
        template2_shift_guess = (pos1[0] - pos2[0], pos1[1] - pos2[1])
        xy_remaps.append(align_templates(
            template1, template2, use_opt_flow=use_opt_flow, align_options=align_options,
            n_planes=n_planes, border=border, template2_shift_guess=template2_shift_guess))
    return xy_remaps


def align_templates_multisession(
        mouse_id: int, sess_ids: Sequence[int], rec_type='learning_ppc',
        tags: Union[None, str, Sequence[Optional[str]]] = None,
        align_options: Optional[dict] = None, template_params: Optional[dict] = None,
        yx_position_guesses: Union[Sequence, np.ndarray, None] = None) -> list[tuple[np.ndarray, np.ndarray]]:
    """
    Just align templates (projections) from the given sessions, in an iterative fashion (1 to 2, 2 to 3, ..., n-1 to n).
    Does not require CNMF results. Returns a list of n-1 tuples (x_remap, y_remap) which can be passed on to register_ROIs_multiple.
    template_params defaults to {'type': 'mean', 'norm_medw': 25}.
    yx_position_guesses: relative position of each session in (y, x) image coordinates, used as a hint for alignment.
        Shape should be n_sessions x 2.
    """
    if not isinstance(tags, Sequence):
            tags = [tags] * len(sess_ids)
        
    if template_params is None:
        template_params = {'type': 'mean', 'norm_medw': 25}
    
    if align_options is not None and 'use_opt_flow' in align_options:
        use_opt_flow = align_options.pop('use_opt_flow')
    else:
        use_opt_flow = False

    # make template for each session
    templates: list[np.ndarray] = []
    n_planes = None
    borders: list[int] = []

    for sess_id, tag in zip(sess_ids, tags):
        # load existing analysis object
        info = cma.load_latest(mouse_id=mouse_id, sess_id=sess_id, rec_type=rec_type, tag=tag)
        if n_planes is None:
            n_planes = info.metadata['num_planes']
        elif n_planes != info.metadata['num_planes']:
            raise RuntimeError(f'Mismatch in number of planes in session {sess_id}{tag if tag else ""}')
        
        if info.mc_result is None:
            raise RuntimeError(f'Motion correction not done in session {sess_id}{tag if tag else ""}')
        borders.append(info.mc_result.border_to_0)
        templates.append(info.get_projection_for_seed(**template_params)[0])
    assert n_planes is not None, 'No sessions processed'

    return align_templates_multiple(
        templates, borders, use_opt_flow=use_opt_flow, align_options=align_options, n_planes=n_planes,
        yx_position_guesses=yx_position_guesses)


def guess_yx_positions_multiple(templates: Sequence[np.ndarray], n_planes=1, max_shift=50,
                                borders: Optional[Sequence[Union[BorderSpec, int]]] = None) -> np.ndarray:
    """
    Use rigid correction with generous max shift to get an initial estimate of relative X/Y 
    offsets of a sequence of templates. The output is a len(templates) x 2 matrix of relative
    positions (in pixels) that can be used as an input to align_templates_multiple, etc.
    """
    align_options = {'max_shifts': (max_shift, max_shift), 'max_deviation_rigid': 0}
    xy_remaps = align_templates_multiple(templates, borders, use_opt_flow=False, align_options=align_options,
                                         n_planes=n_planes)

    # collect results into matrix; take advantage of the fact that the remap matrices are uniform except for the offset
    # and the entry at (0, 0) has no offset.
    pos_guesses = [np.array([0., 0.])]
    for x_remap, y_remap in xy_remaps:
        # subtract guessed offset of last one relative to next one from position of last one
        pos_guesses.append(pos_guesses[-1] - np.array([y_remap[0, 0], x_remap[0, 0]]))
    
    return np.stack(pos_guesses)


@dataclass
class RegisterROIsResults:
    """Return value type for register_ROIs"""
    matched1: list[int]    # ROIs in first set that matched with other set
    unmatched1: list[int]  # ROIs in first set that did not match
    matched2: list[int]
    unmatched2: list[int]
    performance: dict[str, float] 
    A1: sparse.csc_matrix  # First set of ROIs (unchanged)
    A2: sparse.csc_matrix  # Second set of ROIs after mapping to first image (if align_flag==True)
    # in x_remap and y_remap, None indicates that there was no remapping done, while NA means the data is missing.
    x_remap: Union[Optional[np.ndarray], NAType] = pd.NA  # x-values of pixel remap function
    y_remap: Union[Optional[np.ndarray], NAType] = pd.NA  # y-values of pixel remap function
    A2_orig: Optional[sparse.csc_matrix] = None  # Second set of ROIs (unchanged)
    components_used: Optional[np.ndarray]  = None  # which of original components were used for registration


def threshold_masks(A: sparse.csc_matrix, max_thr: float):
    """Modify masks to apply given threshold (fraction of max value in each mask)"""
    remove_rows = np.array([], dtype=np.int32)
    remove_cols = np.array([], dtype=np.int32)
    for k in range(A.shape[1]):
        roi = A[:, [k]].toarray()
        below_thr = np.flatnonzero(np.squeeze(roi) < roi.max() * max_thr)
        remove_rows = np.concatenate((remove_rows, below_thr))
        remove_cols = np.concatenate((remove_cols, np.repeat(k, len(below_thr))))
    remove_data = np.repeat(True, len(remove_rows))
    remove_mask = sparse.coo_matrix((remove_data, (remove_rows, remove_cols)), shape=A.shape)
    A[remove_mask] = 0


def register_ROIs(
        A1: MaybeSparse,
        A2: MaybeSparse,
        dims: tuple[int, int],
        template1: Optional[np.ndarray] = None,
        template2: Optional[np.ndarray] = None,
        align_flag=True,
        xy_remap: Optional[tuple[np.ndarray, np.ndarray]] = None,
        com1: Optional[np.ndarray] = None,
        com2: Optional[np.ndarray] = None,
        D: Optional[list[np.ndarray]] = None,
        D_pow: Optional[np.ndarray] = None,
        max_thr: float = 0,
        use_opt_flow=False,
        thresh_cost=.7,
        max_dist=10.,
        enclosed_thr: Optional[float] = None,
        print_assignment=False,
        align_options: Optional[dict] = None,
        n_planes=1,
        border: Union[BorderSpec, int] = 0,
        template2_shift_guess: tuple[float, float] = (0, 0)) -> RegisterROIsResults:
    """
    See caiman.base.rois.register_ROIs for documentation
    Modified to return both A1 (filtered taking max_thr into account) and A2.
    xy_remap: tuple of (x_remap, y_remap) to map template2 onto template1.
        If provided, skips registration step but uses these to map A2.
    n_planes (positive int): if not equal to 1, separate planes along x axis before doing registration.
    border: border to exclude when doing registration
    D_pow_A2: if specified, raise distances (which are in range [0, 1]) to this power (should broadcast with D)
    """

    A1 = sparse.csc_matrix(A1)
    A2 = sparse.csc_matrix(A2)
    
    if xy_remap is None and align_flag and (template1 is not None and template2 is not None):
        if template1 is None or template2 is None:
            logging.warning('Templates not provided - skipping alignment')
        else:
            # first align ROIs from session 2 to the template from session 1
            xy_remap = align_templates(template1, template2, use_opt_flow=use_opt_flow,
                                        align_options=align_options, n_planes=n_planes, border=border,
                                        template2_shift_guess=template2_shift_guess)

    if xy_remap is not None:
        # Build new A2 by remapping each ROI
        A2_aligned = footprints.map_footprints(A2, xy_remap)
    else:
        A2_aligned = A2

    # apply max_thr
    for A in [A1, A2_aligned]:
        threshold_masks(A, max_thr)

    if D is None:
        if com1 is None:
            com1 = com(A1, *dims)
    
        if com2 is None:
            com2 = com(A2_aligned, *dims)
        elif xy_remap is not None:
            com2 = remap_points(com2, *xy_remap)

        A1_tr = (A1 > 0).astype(float)
        A2_tr = (A2_aligned > 0).astype(float)
        D = distance_masks([A1_tr, A2_tr], [com1, com2], max_dist, enclosed_thr=enclosed_thr)  # type: ignore

    if D_pow is not None:
        D = [d ** D_pow for d in D]

    # find best matches between A1 and A2 by solving linear sum assignment problem
    matches, costs = find_matches(D, print_assignment=print_assignment)
    matches = matches[0]
    costs = costs[0]

    # store indices
    idx_tp = np.flatnonzero(np.array(costs) < thresh_cost)
    matched_ROIs1 = list(matches[0][idx_tp])     # ground truth
    matched_ROIs2 = list(matches[1][idx_tp])     # algorithm - comp
    non_matched1 = list(np.setdiff1d(range(D[0].shape[0]), matches[0][idx_tp]))
    non_matched2 = list(np.setdiff1d(range(D[0].shape[1]), matches[1][idx_tp]))

    # compute precision and recall
    performance = compute_matching_performance(D[0].shape[0], D[0].shape[1], len(idx_tp))

    return RegisterROIsResults(
        matched1=matched_ROIs1,
        matched2=matched_ROIs2,
        unmatched1=non_matched1,
        unmatched2=non_matched2,
        performance=performance,
        A1=A1,
        A2_orig=A2,
        A2=A2_aligned,
        x_remap=xy_remap[0] if xy_remap else None,
        y_remap=xy_remap[1] if xy_remap else None
    )

def register_ROIs_multiple(
        A: Sequence[MaybeSparse],
        dims: tuple[int, int],
        templates: Optional[Sequence[np.ndarray]] = None,
        align_flag=True,
        max_thr: float = 0,
        use_opt_flow=False,
        thresh_cost=.7,
        max_dist=10,
        enclosed_thr=None,
        align_options: Optional[dict] = None,
        xy_remaps: Optional[Sequence[tuple[np.ndarray, np.ndarray]]] = None,
        n_planes=1,
        borders: Optional[Sequence[Union[BorderSpec, int]]] = None,
        yx_position_guesses: Union[Sequence, np.ndarray, None] = None
        ) -> tuple[MaybeSparse, np.ndarray, list[np.ndarray], list[dict[str, float]], list[tuple]]:
    """
    Register ROIs across multiple sessions using an intersection over union metric
    and the Hungarian algorithm for optimal matching. Registration occurs by 
    aligning session 1 to session 2, keeping the union of the matched and 
    non-matched components to register with session 3 and so on.

    Args:
        A: list of ndarray or csc_matrix matrices # pixels x # of components
           ROIs from each session

        dims: list or tuple
            dimensionality of the FOV

        templates: list of ndarray matrices of size dims
            templates from each session

        align_flag: bool
            align the templates before matching (false if templates are not provided)

        max_thr: scalar
            max threshold parameter before binarization    

        use_opt_flow: bool
            use dense optical flow to align templates

        thresh_cost: scalar
            maximum distance considered

        max_dist: scalar
            max distance between centroids

        enclosed_thr: float
            if not None set distance to at most the specified value when ground 
            truth is a subset of inferred
        
        align_options: Optional[dict]
            motion correction options to override defaults for alignment in register_ROIs
            (only used if use_opt_flow is false)
        
        xy_remaps: Optional[list[tuple[ndarray, ndarray]]]
            list of pre-computed alignment maps, should be 1 less than the number of sessions, to
            bypass computing alignment
        
        n_planes: int
            number of planes for each session, used to divide images along X axis before registration
        
        borders: Sequence[Union[BorderSpec, int]]
            size of borders to ignore around each plane, across sessions. If a sequence of length 1 is
            passed, it is repeated for all sessions. Used for registration.
        
        yx_position_guesses: relative position of each template in (y, x) image coordinates, used as a hint for alignment.
            Shape should be n_templates x 2

    Returns:
        A_union: csc_matrix # pixels x # of total distinct components
            union of all kept ROIs 

        assignments: ndarray int of size # of total distinct components x # sessions
            element [i,j] = k if component k from session j is mapped to component
            i in the A_union matrix. If there is no much the value is NaN

        matchings: list of lists
            matchings[i][j] = k means that component j from session i is represented
            by component k in A_union

    """
    logger = logging.getLogger("caiman")

    if align_options is not None:
        use_opt_flow = align_options.pop('use_opt_flow', use_opt_flow)

    n_sessions = len(A)
    if n_sessions <= 1:
        raise Exception('number of sessions must be greater than 1')

    if xy_remaps is not None:
        if len(xy_remaps) != n_sessions - 1:
            raise ValueError('xy_remaps should have length 1 less than the # of sessions')
        xy_remaps_in = xy_remaps
        align_flag = False
    else:
        xy_remaps_in = [None] * (n_sessions - 1)

    # Do alignment on sequence if needed/requested
    if align_flag:
        if templates is None:
            logging.warning('Templates not provided - skipping alignment')
            align_flag = False
        elif len(templates) != n_sessions:
            raise ValueError('templates should have length equal to the # of sessions')
        else:
            xy_remaps_in = align_templates_multiple(
                templates, borders, use_opt_flow=use_opt_flow, align_options=align_options, n_planes=n_planes,
                yx_position_guesses=yx_position_guesses)

    # Do ROI matching on each pair
    A_union = deepcopy(A[0])
    matchings: list[np.ndarray] = []
    all_performance: list[dict[str, float]] = []
    xy_remaps_out: list[tuple] = []  # mappings from n-1 to n for n in range(1, n_sessions)
    matchings.append(np.arange(A_union.shape[-1], dtype=int))

    for sess, xy_remap in zip(range(1, n_sessions), xy_remaps_in):
        reg_results = register_ROIs(
            A[sess], A_union, dims, align_flag=False, max_thr=max_thr, thresh_cost=thresh_cost,
            max_dist=max_dist, enclosed_thr=enclosed_thr, xy_remap=xy_remap)

        matched_session = reg_results.matched1
        matched_union = reg_results.matched2
        nonmatch_session = reg_results.unmatched1
        nonmatch_union = reg_results.unmatched2
        performance = reg_results.performance
        A2 = reg_results.A2
        xy_remaps_out.append((reg_results.x_remap, reg_results.y_remap))

        logger.info(len(matched_session))

        all_performance.append(performance)

        A_union = deepcopy(A2)
        A_union[:, matched_union] = A[sess][:, matched_session]
        A_union = sparse.csc_array(sparse.hstack((A_union, A[sess][:, nonmatch_session])))
        new_match = np.zeros(A[sess].shape[-1], dtype=int)
        new_match[matched_session] = matched_union
        new_match[nonmatch_session] = range(A2.shape[-1], A_union.shape[-1])
        matchings.append(new_match)

    assignments = np.empty((A_union.shape[-1], n_sessions)) * np.nan
    for sess in range(n_sessions):
        assignments[matchings[sess], sess] = range(len(matchings[sess]))

    return A_union, assignments, matchings, all_performance, xy_remaps_out


def register_ROIs_multisession(
        mouse_id: int, sess_ids: Sequence[int], allow_gaps: bool = False, 
        rec_type: str = 'learning_ppc', tags: Union[None, str, Sequence[Optional[str]]] = None,
        grouptag: Optional[str] = None, force: bool = False,
        use_accepted_only=False, align_flag=True, align_options: Optional[dict] = None,
        xy_remaps: Optional[Sequence[tuple[np.ndarray, np.ndarray]]] = None,
        yx_position_guesses: Union[Sequence, np.ndarray, None] = None,
        template_rec_type: Optional[str] = None, template_params: Optional[dict] = None,
        **register_opts) -> dict:
    """
    Uses register_multisession to match spatial components between N sessions that have already been processed.
    Saves to a .pkl file with the datetime and given tag, if any.
    Returns the sess_ids that were processed, followed by the return values of register_multisession.
    Note that the component indices are relative to *accepted* components only of each session.

    alllow_gaps: if True, does not raise an error if there are no recordings for some of the sess_ids (just skips these ids).
    tags: if scalar, loads each result using this tag. Or can be a list the same length as sess_ids to apply the corresponding tag
        when loading each session (in this case, sess_ids may contain duplicates that are disambiguated by the tag.)
    grouptag: label to use when saving results for this set of sessions
    force: if false, attempts to load multisession results rather than re-running
    use_accepted_only: whether to do session to session matching on all cells or only accepted ones
    align_flag: whether to call align_templates_multisession to align based on templates before matching ROIs
        Has no effect if xy_remaps is provided.
    align_options: Options to pass to align_templates_multisession if align_flag is true
    xy_remaps: can be a list of N-1 pre-computed mappings from each session to the next. Alignment will be skipped.
        If provided, allow_gaps is forced to False because a gap with mappings already computed must indicate some error.
    yx_position_guesses: Estimated relative position of each session in (y, x) coordinates - see align_templates_multisession
    template_rec_type: if not None, loads sessinfo from different rec_type (i.e. 'learning_ppc_dlx' for structural) to make templates
        (TODO: find a way to also account for offset b/w functional & structural images if not recorded simultaneously)
    template_params: parameters to get_projection_for_seed to use to get template for each session (default: {'type': 'mean', 'norm_medw': 25})
    register_opts: other inputs to register_ROIs_multiple (e.g., increasing thresh_cost increases lenience for matches)
    """
    if grouptag == '':
        logging.warning('Empty string grouptag is interpreted as no tag (just use None)')
        grouptag = None

    if not force:
        try:
            res = load_latest_multisession(mouse_id, rec_type=rec_type, grouptag=grouptag)
            logging.info('Using existing multisession results')
            if 'processed_sess_ids' in res:
                logging.info(f'Sessions: {res["processed_sess_ids"]}')
            else:
                logging.warning('Session IDs not saved in results')
            return res
        except NoMultisessionResults:
            pass

    if allow_gaps and xy_remaps is not None:
        logging.warning('Setting allow_gaps to False because precomputed mappings were provided')
        allow_gaps = False

    processed_sess_ids: list[int] = []
    processed_tags: list[Optional[str]] = []
    cnmf_uuids: list[str] = []
    As = []
    accepted_inds = []
    n_planes = None
    borders: list[int] = []
    dims = None
    included_rois: list[np.ndarray] = []
    rec_dates: list[date] = []

    if not isinstance(tags, Sequence):
        tags = [tags] * len(sess_ids)

    for sess_id, tag in zip(sess_ids, tags):
        try:
            # load existing analysis object if possible
            info = cma.load_latest(mouse_id=mouse_id, sess_id=sess_id, rec_type=rec_type, tag=tag)
        except (RuntimeError, FileNotFoundError) as e:
            if allow_gaps and e.args[0] == cma.NO_FILES_MSG:
                logging.info(f'No recordings found for session {sess_id:03d}; continuing.')
                continue
            else:
                raise

        if info.cnmf_fit is None or info.cnmf_fit.estimates.A is None:
            raise RuntimeError(f'CNMF not run for session {sess_id}{tag if tag else ""}')

        if dims is None:
            dims = info.cnmf_fit.estimates.dims
        else:
            assert info.cnmf_fit.estimates.dims == dims, 'dims should be equal for all sessions'

        if n_planes is None:
            n_planes = info.metadata['num_planes']
        elif n_planes != info.metadata['num_planes']:
            raise RuntimeError(f'Mismatch in number of planes in session {sess_id}{tag if tag else ""}')
        
        # get border from motion correction results
        if info.mc_result is None:
            raise RuntimeError(f'Motion correction not run for session {sess_id}{tag if tag else ""}')
        
        borders.append(info.mc_result.border_to_0)

        # get contours to match from CNMF results
        A = info.cnmf_fit.estimates.A
        this_accepted_inds = info.cnmf_fit.estimates.idx_components
        assert this_accepted_inds is not None, 'Evaluation not run?'
        accepted_inds.append(this_accepted_inds)
        processed_sess_ids.append(sess_id)
        processed_tags.append(tag)
        uuid = info.get_selected_uuid()
        assert uuid is not None, 'Should have a selected UUID if there are CNMF results'
        cnmf_uuids.append(uuid)
        assert (rec_date := info.scan_day) is not None, 'Should know the date of the session'
        rec_dates.append(rec_date)

        if use_accepted_only:
            if isinstance(A, (sparse.coo_array, sparse.coo_matrix)):
                A = sparse.csc_array(A)  # necessary to allow indexing
            As.append(A[:, this_accepted_inds])
            included_rois.append(this_accepted_inds)
        else:
            As.append(A)
            included_rois.append(np.array(range(A.shape[1])))

    assert n_planes is not None and dims is not None, 'n_planes should be set with >= 1 session'

    # Do alignment, if requested/needed
    if xy_remaps is not None:
        align_flag = False
    elif align_flag:
        if template_rec_type is None:
            template_rec_type = rec_type
        xy_remaps = align_templates_multisession(
            mouse_id, sess_ids=processed_sess_ids, rec_type=template_rec_type, tags=processed_tags, align_options=align_options,
            template_params=template_params, yx_position_guesses=yx_position_guesses)

    spatial_union, assignments, matchings, all_performance, xy_remappings = register_ROIs_multiple(
        A=As, dims=dims, align_flag=False, xy_remaps=xy_remaps, n_planes=n_planes, borders=borders, **register_opts)
    
    coms = com(spatial_union, *dims)

    # also save which are accepted in each session
    if use_accepted_only:
        accepted = ~np.isnan(assignments)  # shortcut b/c we know these are all accepted
    else:
        accepted = np.stack([np.in1d(assn, acc) for assn, acc in zip(assignments.T, accepted_inds)], axis=1)        

    save_data = {
        'mouse_id': mouse_id,
        'included_rois': included_rois,
        'rec_type': rec_type,
        'processed_sess_ids': np.array(processed_sess_ids),
        'processed_tags': [tag if tag else '' for tag in processed_tags],
        'cnmf_uuids': cnmf_uuids,
        'grouptag': grouptag if grouptag else '',
        'spatial_union': spatial_union,
        'assignments': assignments,
        'accepted': accepted,
        'matchings': matchings,
        'all_performance': all_performance,
        'xy_remappings': xy_remappings,
        'cell_subset_name': 'accepted' if use_accepted_only else '',
        'center_of_mass': coms,
        'dates': rec_dates
    }
    save_data = tabularize_multisession_data(**save_data)
    save_multisession(save_data)
    return save_data


def save_multisession(save_data: dict) -> str:
    """
    Save register_ROIS_multisession results to a .pkl file and optionally also a mat-file.
    Returns the pkl filename.
    """
    grouptag = save_data['grouptag']
    mouse_id = save_data['mouse_id']
    rec_type = save_data['rec_type']
    data_dir = get_processed_dir(mouse_id, rec_type=rec_type)
    file_pattern = get_multisession_file_pattern(mouse_id, grouptag=grouptag)
    filename = make_timestamped_filename(file_pattern)
    filepath = os.path.join(data_dir, 'export', filename)
    logging.info(f'Saving multisession results to {filepath}')
    with open(filepath, 'wb') as file:
        pickle.dump(save_data, file)
    
    return filepath


def tabularize_multisession_data(*, mouse_id: int, processed_sess_ids: Sequence[int], processed_tags: Sequence[Optional[str]],
                                 included_rois: list[np.ndarray], accepted: np.ndarray, cnmf_uuids: list[str],
                                 assignments: np.ndarray, matchings: list[np.ndarray], center_of_mass: Optional[np.ndarray] = None,
                                 dates: list[date], **other_data) -> dict:
    """Reformat cell/matching data into pandas tables to make it easier to query"""
    n_cells, n_sessions = assignments.shape
    union_table = pd.DataFrame({
        'union_cell_id': range(n_cells),
        'n_sessions': np.sum(~np.isnan(assignments), axis=1),
        'n_sessions_accepting': np.sum(accepted, axis=1)
    })
    union_table.loc[:, 'frac_sessions'] = union_table.n_sessions / n_sessions
    union_table.loc[:, 'frac_sessions_accepting'] = union_table.n_sessions_accepting / n_sessions
    union_table.loc[:, 'frac_sessions_accepting_of_matched'] = union_table.n_sessions_accepting / union_table.n_sessions
    if center_of_mass is not None:
        union_table.loc[:, 'com_y'] = center_of_mass[:, 0]
        union_table.loc[:, 'com_xz'] = center_of_mass[:, 1]

    sess_names = make_sess_names(processed_sess_ids, processed_tags)

    session_table = pd.DataFrame({
        'mouse_id': mouse_id,
        'sess_id': processed_sess_ids,
        'tag': processed_tags,
        'sess_name': sess_names,
        'date': dates,
        'cnmf_uuid': cnmf_uuids
    })

    matchings_table = pd.concat([
        pd.DataFrame({
            'sess_name': sess_name,
            'union_cell_id': matching,
            'session_cell_id': included
        })
        for sess_name, matching, included in zip(sess_names, matchings, included_rois)
    ], ignore_index=True)

    return {'all_cells': union_table, 'sessions': session_table, 'matchings': matchings_table,
            'mouse_id': mouse_id, **other_data}


def get_multisession_file_pattern(mouse_id: Union[int, str], grouptag: Optional[str] = None) -> str:
    tagstr = grouptag + '_' if grouptag else ''
    return f'{mouse_id}_multisession_{tagstr}%dt.pkl'


def load_multisession(multisession_res_path: str) -> dict:
    with open(multisession_res_path, 'rb') as file:
        data = pickle.load(file)
    
    no_uuids_error =  RuntimeError('CNMF UUIDs are missing! These cell IDs may not match the latest exported data.\n'
                                   'Please re-run the registration (or fix manually if you know what you are doing).')
    no_included_rois = 'use_accepted_only' in data and 'included_rois' not in data
    if no_included_rois:
        data['cell_subset_name'] = 'accepted' if data['use_accepted_only'] else ''

    if 'all_cells' in data:
        if 'cnmf_uuid' not in data['sessions']:
            raise no_uuids_error
        
        if no_included_rois:
            if data['use_accepted_only']:
                raise RuntimeError('Matchings saved in table with incorrect session ids - re-run')
            else:
                # ids are correct, just remove 'use_accepted_only'
                del data['use_accepted_only']
        
    else:  # if in old (non-tabular) format, tabularize
        if 'cnmf_uuids' not in data:
            raise no_uuids_error

        if no_included_rois:
            if data['use_accepted_only']:
                # have to load each session to figure out which cell IDs are accepted
                included_rois: list[np.ndarray] = [] 
                for sess_id, tag, uuid in zip(data['processed_sess_ids'], data['processed_tags'], data['cnmf_uuids']):
                    sessinfo = cma.load_latest(data['mouse_id'], sess_id, rec_type=data['rec_type'], tag=tag)
                    sessinfo.select_cnmf_run(uuid=uuid, force_reload=False, quiet=True)
                    assert sessinfo.cnmf_fit is not None and sessinfo.cnmf_fit.estimates.idx_components is not None, \
                        'No CNMF or evaluation results?'
                    included_rois.append(sessinfo.cnmf_fit.estimates.idx_components)
                data['included_rois'] = included_rois
            else:
                # all cells included so we can infer from length of results
                data['included_rois'] = [np.array(range(len(matchings))) for matchings in data['matchings']]
            del data['use_accepted_only']
        
        if 'center_of_mass' not in data:
            dims = data['xy_remappings'][0][0].shape
            data['center_of_mass'] = com(data['spatial_union'], *dims)

        if 'dates' not in data:
            data['dates'] = []
            for sess_id, tag, uuid in zip(data['processed_sess_ids'], data['processed_tags'], data['cnmf_uuids']):
                sessinfo = cma.load_latest(data['mouse_id'], sess_id, rec_type=data['rec_type'], tag=tag)
                assert (rec_date := sessinfo.scan_day) is not None, 'Should know scan day'
                data['dates'].append(rec_date)

        data = tabularize_multisession_data(**data)
    return data


def load_latest_multisession(mouse_id: Union[int, str], rec_type: str = 'learning_ppc', grouptag: Optional[str] = None) -> dict:
    """Load latest results of register_ROIs_multisession for given mouse/tag"""
    file_pattern = get_multisession_file_pattern(mouse_id, grouptag=grouptag)
    data_dir = get_processed_dir(mouse_id, rec_type=rec_type)
    export_dir = os.path.join(data_dir, 'export')
    latest_file = get_latest_timestamped_file(export_dir, file_pattern)
    if latest_file is None:
        raise NoMultisessionResults()

    return load_multisession(latest_file)    


def save_matched_thumbnails(multisession_res: dict, union_cell_ids: ArrayLike, session_names: Optional[Sequence[str]] = None,
                            **save_roi_thumbnails_opts) -> list[tuple[Optional[str], ...]]:
    """
    Save thumbnail images of given cells from given sessions (box_size x box_size pixels) in png format to files
    in a directory under the export dir of this mouse/rec type. Returns list that contains a tuple of the
    saved image paths for each session name, or None if the cell was not in that session.
    """
    session_table: pd.DataFrame = multisession_res['sessions']
    matchings_table: pd.DataFrame = multisession_res['matchings']
    mouse_id: int = multisession_res['mouse_id']
    rec_type: str = multisession_res['rec_type']

    if session_names is None:
        session_names = list(session_table.loc[:, 'sess_name'])

    save_paths_persession: list[list[Optional[str]]] = []
    cell_id_selector = pd.DataFrame({
        'union_cell_id': union_cell_ids,
        'sess_name': ''  # placeholder
    })

    for session_name in session_names:
        sess_inds = np.flatnonzero(session_table.sess_name == session_name)
        if len(sess_inds) == 0:
            raise ValueError(f'There is no session called {session_name} in these results')
        elif len(sess_inds) > 1:
            raise RuntimeError(f'Multiple sessions called {session_name} found!')
        sess_ind = sess_inds.item()

        # get session cell ids
        cell_id_selector.loc[:, 'sess_name'] = session_name
        match_res = matchings_table.merge(cell_id_selector, on=('union_cell_id', 'sess_name'), how='right')
        matched = match_res.session_cell_id.notna()
        sess_cell_ids = list(match_res.loc[matched, 'session_cell_id'].astype(int))
        
        # load session and select correct CNMF run
        sess_id = session_table.at[sess_ind, 'sess_id']
        tag = session_table.at[sess_ind, 'tag']
        uuid = session_table.at[sess_ind, 'cnmf_uuid']
        sessinfo = cma.load_latest(mouse_id, sess_id, tag=tag, rec_type=rec_type)
        sessinfo.select_cnmf_run(uuid=uuid, force_reload=False)

        # save thumbnails
        saved_paths = sessinfo.save_roi_thumbnails(sess_cell_ids, **save_roi_thumbnails_opts)

        # fill in paths for indices that were saved
        this_save_paths: list[Optional[str]] = [None] * np.size(union_cell_ids)
        for valid_ind, path in zip(np.flatnonzero(matched), saved_paths):
            this_save_paths[valid_ind] = path
        
        save_paths_persession.append(this_save_paths)
    
    return list(zip(*save_paths_persession))
