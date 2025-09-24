"""Utilities for manipulating sets of cell footprints (A)"""
from typing import Literal, Union, Optional

import cv2
import numpy as np
from scipy import sparse

from cmcode.util.types import MaybeSparse


def normalize_footprints(A: MaybeSparse) -> sparse.csc_matrix:
    A = sparse.csc_matrix(A, copy=True)
    norms = np.squeeze(A.power(2).sum(axis=0).sqrt())
    nonempty = norms != 0
    A[:, nonempty] /= norms[nonempty]
    return A


def binarize_footprints(A: MaybeSparse, method: Literal['nrg', 'max'] = 'nrg', thr: float = 0.9,
                        nonempty_filter: Optional[np.ndarray] = None) -> sparse.csc_matrix:
    """
    Binarize pixels in each column of A using thresholding method
    Pass nonempty_filter as a list of indices or binary mask to indicate which columns should be processed.
    """
    A = sparse.csc_matrix(A)
    if A.dtype == bool:
        # don't re-binarize
        return A

    if nonempty_filter is None:
        nonempty_filter = np.arange(A.shape[1])
    elif nonempty_filter.dtype == bool:
        if nonempty_filter.size != A.shape[1]:
            raise ValueError('Boolean nonempty_filter must be a mask with length equal to number of components')
        nonempty_filter = np.flatnonzero(nonempty_filter)
    assert nonempty_filter is not None

    if method == 'max':
        max_vals = A.max(axis=0)
        return A > max_vals * thr
    else:
        if method != 'nrg':
            raise ValueError(f'Unrecogized thresholding method {thr}')
        A_binarized = sparse.lil_matrix(A.T.shape, dtype=bool)  # construct transposed
        for c in nonempty_filter:
            patch_data = A.data[A.indptr[c]:A.indptr[c+1]]
            if len(patch_data) == 0:
                continue

            indx_sorted = np.argsort(patch_data)[::-1]
            cumEn = np.cumsum(patch_data[indx_sorted]**2)
            above_thresh = np.zeros(len(patch_data), dtype=bool)  # in row order
            above_thresh[indx_sorted] = cumEn < thr * cumEn[-1]
            true_inds = A.indices[A.indptr[c]:A.indptr[c+1]][above_thresh]
            A_binarized[c, true_inds] = True
        return A_binarized.tocsr().T


def collapse_footprints_to_xy(A: MaybeSparse, n_planes: int, binarize=False, **binarize_kwargs
                              ) -> sparse.csc_matrix:
    """
    Convert X/Y/Z ROIs to X/Y ROIs by summing over z.
    If binarize is true, binarizes each plane separately, to avoid weird effects of 
    components from different planes being jointly normalized.
    """
    xy_size = A.shape[0] // n_planes
    xy_footprints = sparse.csc_matrix((xy_size, A.shape[1]), dtype=bool if binarize else float)
    for k_plane in range(n_planes):
        plane_footprints = A[k_plane*xy_size:(k_plane+1)*xy_size, :]
        if binarize:
            plane_footprints = binarize_footprints(plane_footprints, **binarize_kwargs)
        xy_footprints += plane_footprints
    return xy_footprints


def map_footprints(A: MaybeSparse, xy_remap: Union[tuple[np.ndarray, np.ndarray], tuple[None, None]]) -> sparse.csc_matrix:
    """Use x/y remap derived from align_templates to map a set of footprints"""
    x_remap, y_remap = xy_remap
    if x_remap is None or y_remap is None:
        if x_remap is not None or y_remap is not None:
            raise ValueError('x_remap and y_remap should be either both or neither None')
        return sparse.csc_matrix(A, copy=True)

    dims = x_remap.shape
    A2 = sparse.csc_matrix(A)
    rois2_2d = (A2[:, [i]].toarray().reshape(dims, order='F') for i in range(A2.shape[1]))      
    coo_data = np.array([], dtype=np.float32)
    rows = np.array([], dtype=np.int32)
    cols = np.array([], dtype=np.int32)
    # use iterator to avoid pulling whole array into memory at once
    for i, roi2_2d in enumerate(rois2_2d):
        remapped_roi = np.ravel(cv2.remap(roi2_2d.astype(np.float32), x_remap, y_remap, cv2.INTER_NEAREST), order='F')
        roi_nonzero = np.flatnonzero(remapped_roi)
        coo_data = np.concatenate((coo_data, remapped_roi[roi_nonzero]))
        rows = np.concatenate((rows, roi_nonzero))
        cols = np.concatenate((cols, np.repeat(i, len(roi_nonzero))))

    return sparse.csc_matrix(sparse.coo_matrix((coo_data, (rows, cols)), shape=A2.shape))
