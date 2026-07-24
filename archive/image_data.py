"""Cached loading and calibration of FITS frames for the web archive.

The interactive image display asks for the same frame many times over (each
stretch / scale / zoom / pan variant is a separate request), and the expensive
part -- reading the FITS off disk and running the per-pixel non-linearity
correction plus dark/flat -- does not depend on any of those display options.

This module caches that work in process memory, keyed by *file identity*
(path + mtime + size), so a change on disk transparently invalidates the entry.
`find_calibration_image` is additionally memoized in the Django cache to avoid
repeating the calibration-frame lookup query on every request.
"""

import os
import posixpath
from functools import lru_cache

import numpy as np
from astropy.io import fits
from django.conf import settings

from favor2 import calibrate

from .models import Images
from .utils import memoize

# How many distinct frames to keep hot in memory
FITS_CACHE_SIZE = 16
IMAGE_CACHE_SIZE = 16


def resolve_image_path(filename):
    if posixpath.isabs(filename):
        return filename
    return posixpath.join(settings.BASE_DIR, filename)


def _fits_key(filename):
    """Hashable identity of a FITS file: (path, mtime_ns, size)."""
    path = resolve_image_path(filename)
    st = os.stat(path)
    return (path, st.st_mtime_ns, st.st_size)


@memoize(timeout=3600, make_key=lambda image, type='masterdark': f"calib:{image.id}:{type}")
def find_calibration_image(image, type='masterdark'):
    """Best matching master calibration frame for `image`, or None.

    Prefers the most recent frame not later than the image's night, otherwise
    the earliest later one. Memoized per (image id, type) for an hour."""
    calibs = Images.objects.filter(type=type, channel=image.channel, shutter=image.shutter)

    if type in ['masterflat']:
        calibs = calibs.filter(filter=image.filter, pos0=image.pos0, pos1=image.pos1)

    earlier = calibs.filter(night__lte=image.night).order_by('-night')
    if earlier.first():
        return earlier.first()

    later = calibs.filter(night__gte=image.night).order_by('night')
    return later.first()


@lru_cache(maxsize=FITS_CACHE_SIZE)
def _load_fits_cached(key):
    """Raw (data, header) for a file identity key. Do not mutate the result."""
    path = key[0]
    data = fits.getdata(path, -1)
    header = fits.getheader(path, -1)
    return data, header


@lru_cache(maxsize=IMAGE_CACHE_SIZE)
def _processed_cached(science_key, dark_key, flat_key):
    """Dark/flat-processed frame for the given file identities.

    Cached; callers must copy before mutating (see load_calibrated)."""
    data, header = _load_fits_cached(science_key)
    data = data.astype(np.double)  # fresh, independent copy
    header = header.copy()

    if dark_key is not None:
        dark, _ = _load_fits_cached(dark_key)
        # Passing dark_key lets calibrate() reuse its calibrated-dark cache
        data, header = calibrate.calibrate(data, header, dark=dark, dark_key=dark_key[0])

        if flat_key is not None:
            flat, _ = _load_fits_cached(flat_key)
            idx = flat > 0.5
            data[idx] *= np.median(flat[idx]) / flat[idx]

    return data, header


def load_raw(image):
    """Raw (uncalibrated) frame as double + header. Cached by file identity."""
    data, header = _load_fits_cached(_fits_key(image.filename))
    return data.astype(np.double), header.copy()


def load_calibrated(image, dark_image=None, flat_image=None):
    """Dark/flat-calibrated frame + header, cached by file identity.

    `dark_image` / `flat_image` are Images rows chosen by the caller's own
    per-type policy, or None to skip that step."""
    science_key = _fits_key(image.filename)
    dark_key = _fits_key(dark_image.filename) if dark_image is not None else None
    flat_key = _fits_key(flat_image.filename) if flat_image is not None else None

    data, header = _processed_cached(science_key, dark_key, flat_key)
    return data.copy(), header.copy()
