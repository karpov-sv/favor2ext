#!/usr/bin/env python3

import os
import sys
import glob
import warnings
import traceback

from argparse import ArgumentParser
from datetime import datetime
from random import shuffle

import numpy as np

import astropy.units as u
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.time import Time
from astropy.stats import sigma_clipped_stats, mad_std
from astropy.coordinates import EarthLocation, solar_system_ephemeris, get_body

from stdpipe import astrometry

warnings.simplefilter(action='ignore', category=FITSFixedWarning)

# Bright planets to be avoided, and the site to compute their positions for
PLANETS = ['venus', 'mars', 'jupiter', 'saturn']
LOCATION = EarthLocation(lat=43.649861*u.deg, lon=41.4314722*u.deg, height=2030*u.m)

# Bits of the MASK extension written by make_tesselation.py
MASK_BAD = 0x1
MASK_SATURATED = 0x2


def _nanmadstd(array, axis=None):
    """mad_std function that ignores NaNs, to be used as sigma clipping estimator."""
    return mad_std(array, axis=axis, ignore_nan=True)


def get_image_hdu(hdus):
    """Locate the HDU holding the image, both in the cells having a separate MASK
    extension and in the older ones consisting of a single HDU."""

    if 'IMAGE' in hdus:
        return hdus['IMAGE']

    for hdu in hdus:
        if hdu.data is not None:
            return hdu

    return hdus[0]


def get_header(filename):
    """Header of the cell image."""

    with fits.open(filename) as hdus:
        return get_image_hdu(hdus).header


def get_image(filename, keep_saturated=False):
    """Image of the cell, with all the masked pixels set to NaN.

    Cells written by make_tesselation.py carry the mask in a separate extension and
    have the masked pixels zeroed, except for the saturated ones which keep their
    values and may thus be optionally left unmasked, so that the cores of bright
    stars do not become holes in the co-add. Older cells are just NaN-masked.
    """

    with fits.open(filename) as hdus:
        image = get_image_hdu(hdus).data.astype(np.double)

        if 'MASK' in hdus:
            cell_mask = hdus['MASK'].data
            mask = (cell_mask & MASK_BAD) > 0

            if keep_saturated:
                mask &= (cell_mask & MASK_SATURATED) == 0

            image[mask] = np.nan

    return image


def reject_planets(files, header, margin=0.5, verbose=False):
    """Drop the frames having a bright planet inside the cell, plus a `margin` in degrees.

    All frames of a cell share the same (cell) WCS, so a single positional check is
    enough for all of them, and the planet positions may be computed at once.
    """

    times, idx = [], []

    for i, filename in enumerate(files):
        try:
            # Same format as favor2.parse_time, repeated here to avoid pulling in the DB code
            times.append(datetime.strptime(get_header(filename)['TIME'],
                                           '%d.%m.%Y %H:%M:%S.%f'))
            idx.append(i)
        except KeyboardInterrupt:
            raise
        except:
            # Keep the frames we cannot check
            pass

    if not len(times):
        return files

    solar_system_ephemeris.set('builtin')

    ra0, dec0, sr0 = astrometry.get_frame_center(header=header)

    is_good = np.ones(len(files), dtype=bool)
    idx = np.array(idx)

    for name in PLANETS:
        body = get_body(name, Time(times), LOCATION)
        dist = astrometry.spherical_distance(ra0, dec0, body.ra.deg, body.dec.deg)

        is_good[idx[dist < sr0 + margin]] = False

    if verbose and not np.all(is_good):
        print(np.sum(~is_good), 'frames rejected due to bright planets')

    return [_ for _, good in zip(files, is_good) if good]


def process_dir(dirname, verbose=False, replace=False, update=False, minlength=10,
                mad=False, step=200, planets=True, margin=0.5, keep_saturated=False):
    coaddname = dirname + '.coadd.fits'

    if os.path.exists(coaddname) and not replace and not update:
        return

    files = glob.glob(dirname + '/*.fits')
    nfiles = len(files)

    if verbose:
        print(dirname, nfiles, 'files')

    if nfiles < minlength:
        if verbose:
            print('Not enough files, skipping')
        return

    if update and not replace and os.path.exists(coaddname):
        if fits.getheader(coaddname).get('NFILES', 0) >= nfiles:
            if verbose:
                print('No new files since the last coadd, not updating')
            return

    # Randomize the order so that the blocks below are not correlated in time
    shuffle(files)

    header = None

    for filename in files:
        try:
            header = get_header(filename)
            break
        except KeyboardInterrupt:
            raise
        except:
            pass

    if header is None:
        if verbose:
            print('Cannot read the headers, skipping')
        return

    if planets:
        files = reject_planets(files, header, margin=margin, verbose=verbose)

    # Co-add the frames in blocks to keep the memory usage sane, and average the results
    means = []
    nimages = 0

    nblocks = max(int(len(files)/step), 1)

    for i, block in enumerate(np.array_split(files, nblocks)):
        if verbose and nblocks > 1:
            print('Block', i + 1, 'of', nblocks)

        images = []

        for filename in block:
            try:
                image = get_image(filename, keep_saturated=keep_saturated)
            except KeyboardInterrupt:
                raise
            except:
                continue

            if len(images) and image.shape != images[0].shape:
                continue

            images.append(image)

        if not len(images):
            continue

        images = np.array(images)
        nimages += len(images)

        with warnings.catch_warnings():
            # Pixels masked in all the frames are expected, and end up as NaNs
            warnings.simplefilter(action='ignore', category=RuntimeWarning)

            smean, _, _ = sigma_clipped_stats(images, axis=0, mask=~np.isfinite(images),
                                              stdfunc=_nanmadstd if mad else 'std')

        means.append(smean)

    if not len(means):
        if verbose:
            print('Nothing to co-add, skipping')
        return

    with warnings.catch_warnings():
        warnings.simplefilter(action='ignore', category=RuntimeWarning)

        coadd = np.nanmean(means, axis=0)

    header = WCS(header).to_header(relax=True)
    header['NFILES'] = (nfiles, 'Number of frames in the cell')
    header['NIMAGES'] = (nimages, 'Number of frames actually co-added')

    fits.writeto(coaddname, coadd, header=header, overwrite=True)

    if verbose:
        print(coaddname, 'written from', nimages, 'frames')


if __name__ == '__main__':
    parser = ArgumentParser(description='Co-add the frames of tesselation cells')
    parser.add_argument('dirs', nargs='+', help='Cell directories to process')
    parser.add_argument('-r', '--replace', action='store_true', help='Replace existing coadds')
    parser.add_argument('-u', '--update', action='store_true',
                        help='Re-create existing coadds if new frames appeared')
    parser.add_argument('-m', '--mad', action='store_true',
                        help='Use MAD instead of std as sigma clipping estimator')
    parser.add_argument('-l', '--minlength', type=int, default=10,
                        help='Minimal number of frames in the cell')
    parser.add_argument('-s', '--step', type=int, default=200,
                        help='Number of frames co-added at once')
    parser.add_argument('--no-planets', action='store_false', dest='planets',
                        help='Do not reject the frames contaminated by bright planets')
    parser.add_argument('--margin', type=float, default=0.5,
                        help='Margin around the cell for planet rejection, in degrees')
    parser.add_argument('-k', '--keep-saturated', action='store_true',
                        help='Keep the saturated pixels, so that the cores of bright stars '
                             'do not become holes in the co-add')
    parser.add_argument('-v', '--verbose', action='store_true', help='Verbose')

    args = parser.parse_args()

    for i, dirname in enumerate(args.dirs):
        if len(args.dirs) > 1:
            print(i, '/', len(args.dirs), dirname, flush=True)

        try:
            process_dir(dirname, verbose=args.verbose, replace=args.replace, update=args.update,
                        minlength=args.minlength, mad=args.mad, step=args.step,
                        planets=args.planets, margin=args.margin,
                        keep_saturated=args.keep_saturated)
        except KeyboardInterrupt:
            raise
        except:
            print('\nException while processing:', dirname, file=sys.stderr)
            traceback.print_exc()
