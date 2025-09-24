"""Path utilities"""
from datetime import datetime
import logging
import os
from pathlib import Path, PurePath, PurePosixPath
import re
from string import Template
from typing import (Optional, Protocol, TypeVar, Union, Callable, runtime_checkable, overload)

import numpy as np
import mesmerize_core as mc

_root_data_path = None

def set_root_data_path(path):
    """Set to the directory above 'raw' and 'processed'"""
    global _root_data_path
    _root_data_path = path
    mc.set_parent_raw_data_path(os.path.join(_root_data_path, 'processed'))

def get_root_data_path() -> str:
    """Get the directory containing all data (above 'raw' and 'processed')"""
    if _root_data_path is None:
        raise RuntimeError('Root data path has not been set; set using set_root_data_path')
    return str(_root_data_path)


# the below is some code that allows applying a couple functions robustly to paths or objects that contain paths 
Normalizable = Union[None, str, PurePath, np.bytes_, 'CustomNormalizable', list['Normalizable']]
class PathNormalizer(Protocol):
    """Function that can normalize a path or list of paths"""
    @overload
    def __call__(self, path: None) -> None: ...

    @overload
    def __call__(self, path: Union[str, np.bytes_]) -> str: ...

    @overload
    def __call__(self, path: PurePath) -> PurePath: ...

    @overload
    def __call__(self, path: list[Normalizable]) -> list[Normalizable]: ...

    N = TypeVar('N', bound='CustomNormalizable')
    @overload
    def __call__(self, path: N) -> N: ...

    def __call__(self, path: Normalizable) -> Normalizable: ...


Self = TypeVar('Self')
@runtime_checkable
class CustomNormalizable(Protocol):
    """Object whose paths can be normalized"""
    def normalize_paths(self: Self, normalizer: PathNormalizer) -> Self:
        """Fix paths within object for current host"""
        ...
            

def accept_any_normalizable(wrapped_fn: Callable[[PurePath], PurePath]) -> PathNormalizer:
    """
    Decorator that converts a function that takes a string and retuns
    another string to one that also handles None and nested lists of items
    that may themselves be None or lists.
    """
    class WrapperNormalizer(PathNormalizer):
        def __call__(self, obj: Normalizable) -> Normalizable:
            if obj is None:
                return None
            
            if isinstance(obj, list):
                return [self(p) for p in obj]
            
            if isinstance(obj, np.bytes_):
                # convert to str first
                obj = obj.decode('utf-8')
            
            if isinstance(obj, str):
                return str(self(Path(obj)))

            if isinstance(obj, PurePath):
                return wrapped_fn(obj)
            
            else:  # CustomNormalizable
                return obj.normalize_paths(self)
    return WrapperNormalizer()


@accept_any_normalizable
def normalize_path(path: PurePath) -> Path:
    """Convert given path to current platform and make absolute"""
    # first convert to this platform so we can make absolute using root path on this platform
    path_here = Path(path)
    abs_path = (Path(get_root_data_path()) / path_here).resolve()
    return abs_path


@accept_any_normalizable
def relativize_path(path: PurePath) -> PurePath:
    """Try to convert given path to a Unix-style path relative to the root data path"""
    path_here = Path(path)
    if path_here.is_absolute():
        root_path = Path(get_root_data_path())
        if not path_here.is_relative_to(root_path):
            logging.warning(f'Cannot relativize {path} - not relative to root path. Keeping as absolute.')
            return path_here
        else:
            path_here = path_here.relative_to(root_path) 
    return PurePosixPath(path_here)


def get_raw_dir(mouse_id: Union[int, str], rec_type: str = 'learning_ppc') -> str:
    """Get dir with raw recordings for this mouse/rec type"""
    image_basedir = os.path.join(get_root_data_path(), 'raw')
    return os.path.join(image_basedir, rec_type, str(mouse_id))


def get_processed_dir(mouse_id: Union[int, str], rec_type: str = 'learning_ppc',
                      create_if_not_found=False) -> str:
    """Get dir (and optionally create) with processed 2P data for this mouse/rec type"""
    processed_dir = os.path.join(get_root_data_path(), 'processed', rec_type, str(mouse_id))
    if create_if_not_found:
        os.makedirs(processed_dir, exist_ok=True)
    return processed_dir


class PctTemplate(Template):
    """String template that uses the % symbol instead of $, so that re escaping doesn't affect it"""
    delimiter = '%'


def make_timestamped_filename(file_pattern: str) -> str:
    """
    Given a filename with a format like the following, fill the slot in with the current timestamp:
    'example_file_%dt.npy' -> 'example_file_2025-07-18_17-14-00.npy'
    """
    timestamp = datetime.now().strftime('%Y-%m-%d_%H-%M-%S')
    return PctTemplate(file_pattern).substitute({'dt': timestamp})


def get_latest_timestamped_file(parent_dir: str, file_pattern: str) -> Optional[str]:
    """
    Find the file within parent_dir matching a pattern with the latest timestamp
    (where the timestamp is part of the filename, not the modified time)
    and return the full path (or None if none were found).
        - file_pattern: string with "%dt" or "%{dt}" where the date should go.
    """
    # make the regular expression
    file_pattern_escaped = re.escape(file_pattern)
    dt_re = r'(\d{4}-\d\d-\d\d_\d\d-\d\d-\d\d)'
    file_re = PctTemplate(file_pattern_escaped).substitute({'dt': dt_re}) + '$'

    # find files in the dir that match and sort by date
    all_files = os.listdir(parent_dir)
    matches = [re.match(file_re, f) for f in all_files]
    matches = sorted(filter(None, matches), key=lambda m: m[1], reverse=True)
    if len(matches) == 0:
        return None
    return os.path.join(parent_dir, matches[0][0])