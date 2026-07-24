"""favor2 - shared library for the Mini-MegaTORTORA (favor2ext) pipeline.

The public API of the :mod:`favor2.favor2` module is re-exported here so that
callers can keep using ``from favor2 import Favor2, get_night, parse_time``
while the implementation lives in the package. The remaining modules
(:mod:`favor2.calibrate`, :mod:`favor2.utils`, :mod:`favor2.resolve`,
:mod:`favor2.lowess`) are imported as submodules, e.g. ``from favor2 import
calibrate``.
"""

from .favor2 import (
    Favor2,
    get_night,
    get_time_from_night,
    get_time_from_string,
    get_time_from_filename,
    parse_time,
    fix_remote_path,
    split_path,
)

__all__ = [
    'Favor2',
    'get_night',
    'get_time_from_night',
    'get_time_from_string',
    'get_time_from_filename',
    'parse_time',
    'fix_remote_path',
    'split_path',
]
