#!/usr/bin/env python3

import os
import sys
import warnings
import traceback

from argparse import ArgumentParser

import numpy as np

from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.stats import mad_std
from astropy.table import Table

import reproject

from stdpipe import astrometry, photometry

from favor2 import Favor2, calibrate, get_night, parse_time

warnings.simplefilter(action='ignore', category=FITSFixedWarning)

# Bits of the MASK extension of the cell files. MASK_BAD covers every pixel that
# should not be used as it is, so that `mask > 0` has the same meaning as the plain
# boolean masks used elsewhere. Saturated pixels are additionally flagged with
# MASK_SATURATED, and are the only masked ones keeping their original values, so
# that the co-adds may optionally fill the cores of bright stars with them.
MASK_BAD = 0x1
MASK_SATURATED = 0x2

# Zero point all the cells are scaled to
TARGET_ZP = 19.5


def make_cells(pixscale=15/3600, step=2, overlap=30):
    cells = {'ra0': [], 'dec0': [], 'num': [], 'zone': [], 'zcell': []}

    N = 0
    for Zone in range(int(np.ceil(180/step) + 1)):
        dec0 = 90 - Zone*step

        if dec0 == 90 or dec0 == -90:
            M = 1
        else:
            M1 = np.ceil(360 / step * max(1e-5, np.cos(np.deg2rad(dec0 + step/2))))
            M2 = np.ceil(360 / step * max(1e-5, np.cos(np.deg2rad(dec0 - step/2))))

            M = int(max(M1, M2))

        for ZCell in range(M):
            ra0 = 360*ZCell/M

            cells['ra0'].append(ra0)
            cells['dec0'].append(dec0)
            cells['num'].append(N)
            cells['zone'].append(Zone)
            cells['zcell'].append(ZCell)

            N += 1

        if dec0 < -30:
            break

    for _ in cells.keys():
        cells[_] = np.array(cells[_])

    cells['Nx'] = step/pixscale
    cells['Ny'] = step/pixscale
    cells['overlap'] = overlap

    cells['pixscale'] = pixscale

    return cells


def get_color_term(obj):
    """Per-frame color term, stored in the metadata as a scalar or a 1-element array."""
    value = np.atleast_1d(obj.meta.get('color_term', 0.0))

    return float(value[0]) if len(value) else 0.0


def prepare_image(filename, header, favor2, log=print):
    """Calibrate, mask and background-subtract the frame, the same way
    extract_photometry_forced.py does it before measuring the objects.

    Returns the background-subtracted image with all the masked pixels except the
    saturated ones set to zero, the mask, the saturation mask, and the updated header.
    """

    image = fits.getdata(filename, -1).astype(np.double)

    darkname = favor2.find_image('masterdark', header=header)
    flatname = favor2.find_image('masterflat', header=header)

    dark = fits.getdata(darkname) if darkname else None
    flat = fits.getdata(flatname) if flatname else None

    if dark is None or flat is None:
        log('No dark' if dark is None else 'No flat', 'for', filename)
        return None, None, None, None

    # Non-linearity correction, bias and dark subtraction
    image, header = calibrate.calibrate(image, header, dark=dark, dark_key=darkname)

    if 'SATURATE' not in header:
        log('Calibration failed for', filename)
        return None, None, None, None

    # Flatfielding
    fmask = ~np.isfinite(flat) | (flat < 0.5)
    image[~fmask] *= np.median(flat[~fmask]) / flat[~fmask]

    # Masking, as in the photometric pipeline
    mask = ~np.isfinite(image) | fmask                        # Unusable pixels
    smask = np.isfinite(image) & (image > 0.9*header['SATURATE'])  # Saturated pixels
    dmask = dark > np.nanmedian(dark) + 10.0*mad_std(dark)    # Hot pixels

    if header.get('BLEMISHCORRECTION', 1):
        # Mask permanently blemished pixels of this channel/shutter
        blemish = fits.getdata('calibrations/blemish_shutter_%d_channel_%d.fits' %
                               (header['SHUTTER'], header['CHANNEL ID']))
        dmask |= blemish > 0

    mask = mask | smask | dmask

    # Normalize
    image -= photometry.get_background(image, mask=mask, size=256)

    # Everything masked except for the saturations, which we keep so that the cores
    # of bright stars may be restored in the co-adds
    image[mask & ~smask] = 0.0

    return image, mask, smask, header


def process_file(filename, favor2=None, verbose=False, replace=False, cells=None,
                 photodir='photometry', celldir='cells',
                 max_fwhm=3.8, max_color_term=0.1, max_std=0.1, min_zp=19.0, min_stars=10,
                 max_distance=3.0):

    log = (verbose if callable(verbose) else print) if verbose else lambda *args, **kwargs: None

    if not os.path.exists(filename):
        return

    if cells is None:
        cells = make_cells()

    header = fits.getheader(filename, -1)

    channel = header.get('CHANNEL ID')
    fname = header.get('FILTER', 'unknown')
    shutter = header.get('SHUTTER', -1)
    time = parse_time(header['TIME'])
    night = get_night(time)

    if fname not in ['Clear']:
        return

    log(filename, channel, night, fname)

    # Photometry of the frame, as written by extract_photometry_forced.py. An empty
    # file marks a frame that failed to process and should not be used.
    basename = os.path.splitext(os.path.split(filename)[1])[0]
    objname = os.path.join(photodir, night, basename + '.parquet')

    if not os.path.exists(objname) or not os.path.getsize(objname):
        log(objname, 'not found or empty')
        return

    obj = Table.read(objname)

    if not len(obj):
        return

    # Frame level quality cuts. FWHM, the color term and the zero point scatter are
    # per-frame quantities now, so they are checked once, before the cells. Only the
    # zero point itself varies over the frame and is thus checked per cell below.
    fwhm = float(np.median(obj['fwhm']))
    color_term = get_color_term(obj)
    std = obj.meta.get('std', None)

    log('fwhm %.2f color_term %.3f std %s' % (fwhm, color_term, std))

    if fwhm > max_fwhm:
        log('Too large FWHM, skipping')
        return

    if np.abs(color_term) > max_color_term:
        log('Too large color term, skipping')
        return

    if std is not None and np.isfinite(std) and std > max_std:
        log('Too large calibration scatter, skipping')
        return

    # Well-measured catalogue stars only, for the per-cell zero point below
    good = (obj['flags'] == 0) & (obj['cat'] == 1) & np.isfinite(obj['zp'])

    ra0, dec0, sr0 = astrometry.get_frame_center(header=header)
    gain = 0.67 if shutter == 0 else 1.9

    # The image itself is loaded and calibrated lazily, on the first cell to be written
    image, mask, smask, image_header, wcs = None, None, None, None, None

    # Cells to fill from this frame. By default only the ones close enough to the frame
    # center are used, where the PSF and the astrometric solution are best; passing
    # max_distance=0 takes every cell overlapping the frame instead.
    cell_sr = 0.5*np.hypot(cells['Nx'] + 2*cells['overlap'],
                           cells['Ny'] + 2*cells['overlap'])*cells['pixscale']
    sr = max_distance if max_distance else sr0 + cell_sr

    _, cids, _ = astrometry.spherical_match(ra0, dec0, cells['ra0'], cells['dec0'], sr)

    for cid in cids:
        cell_ra0, cell_dec0 = cells['ra0'][cid], cells['dec0'][cid]
        cell_zone, cell_zcell = cells['zone'][cid], cells['zcell'][cid]

        cell_wcs = WCS(naxis=2)
        cell_wcs.wcs.crpix = [cells['Nx']/2 + cells['overlap'], cells['Ny']/2 + cells['overlap']]
        cell_wcs.wcs.cdelt = np.array([cells['pixscale'], cells['pixscale']])
        cell_wcs.wcs.crval = [cell_ra0, cell_dec0]
        cell_wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]

        cell_width = int(cells['Nx'] + 2.0*cells['overlap'])
        cell_height = int(cells['Ny'] + 2.0*cells['overlap'])

        cellname = os.path.join(celldir, '%03d' % cell_zone, '%03d_%03d' % (cell_zone, cell_zcell),
                                os.path.split(filename)[1])

        if not replace and os.path.exists(cellname):
            log(cellname, 'already exists')
            continue

        cx, cy = cell_wcs.all_world2pix(obj['ra'], obj['dec'], 0)
        cidx = good & (cx > 0) & (cy > 0) & (cx < cell_width) & (cy < cell_height)

        if np.sum(cidx) < min_stars:
            continue

        # Spatially varying zero point, averaged over the cell
        zp = float(np.median(obj['zp'][cidx]))

        log(cellname, 'zp %.2f from %d stars' % (zp, np.sum(cidx)))

        if zp < min_zp:
            continue

        scale = 10**(-0.4*(zp - TARGET_ZP))

        if image is None:
            image, mask, smask, image_header = prepare_image(filename, header, favor2, log=log)

            if image is None:
                return

            wcs = WCS(image_header)

        os.makedirs(os.path.split(cellname)[0], exist_ok=True)

        # Reproject the image and both masks onto the cell grid. The masks are
        # reprojected as floats and thresholded, so that a cell pixel is flagged
        # whenever any masked frame pixel contributes to it.
        image1, fp1 = reproject.reproject_adaptive(
            (image*scale, wcs), cell_wcs, shape_out=[cell_height, cell_width])
        mask1, _ = reproject.reproject_adaptive(
            (mask.astype(np.double), wcs), cell_wcs, shape_out=[cell_height, cell_width])
        smask1, _ = reproject.reproject_adaptive(
            (smask.astype(np.double), wcs), cell_wcs, shape_out=[cell_height, cell_width])

        cell_mask = np.zeros((cell_height, cell_width), dtype=np.uint8)
        cell_mask[mask1 > 0] |= MASK_BAD
        cell_mask[smask1 > 0] |= MASK_SATURATED | MASK_BAD
        # Pixels not fully covered by the frame
        cell_mask[(fp1 < 1.0) | ~np.isfinite(image1)] |= MASK_BAD

        image1[~np.isfinite(image1)] = 0.0

        header1 = image_header.copy()
        astrometry.clear_wcs(header1)
        header1 += cell_wcs.to_header(relax=True)
        header1['GAIN'] = gain/scale
        header1['SCALE'] = (scale, 'Flux scaling applied to the frame')
        header1['ZP'] = (zp, 'Zero point of the frame inside the cell')
        header1['FWHM'] = (fwhm, 'FWHM of the frame, pixels')
        header1['COLTERM'] = (color_term, 'Color term of the frame')
        header1['NSTARS'] = (int(np.sum(cidx)), 'Number of good stars inside the cell')
        header1['FILENAME'] = filename
        header1['CATNAME'] = objname
        header1['MASKBAD'] = (MASK_BAD, 'MASK bit: unusable pixel')
        header1['MASKSAT'] = (MASK_SATURATED, 'MASK bit: saturated pixel, value kept')

        hdus = fits.HDUList([
            fits.PrimaryHDU(),
            fits.CompImageHDU(image1, header1, name='IMAGE'),
            fits.CompImageHDU(cell_mask, name='MASK'),
        ])
        hdus.writeto(cellname, overwrite=True)

        log(cellname, 'written')


if __name__ == '__main__':
    parser = ArgumentParser(description='Split the frames into the cells of a sky tesselation')
    parser.add_argument('files', nargs='+', help='FITS files to process')
    parser.add_argument('-d', '--db', default='favor2', help='Database name')
    parser.add_argument('-H', '--host', dest='dbhost', help='Database host')
    parser.add_argument('-p', '--photodir', default='photometry', help='Base dir with the photometry')
    parser.add_argument('-C', '--celldir', default='cells', help='Base dir to store the cells')
    parser.add_argument('-r', '--replace', action='store_true', help='Replace already existing cells')
    parser.add_argument('--max-fwhm', type=float, default=3.8, help='Maximal FWHM of the frame, pixels')
    parser.add_argument('--max-color-term', type=float, default=0.1, help='Maximal absolute color term')
    parser.add_argument('--max-std', type=float, default=0.1, help='Maximal calibration scatter, mag')
    parser.add_argument('--min-zp', type=float, default=19.0, help='Minimal zero point inside the cell')
    parser.add_argument('--min-stars', type=int, default=10, help='Minimal number of good stars inside the cell')
    parser.add_argument('--max-distance', type=float, default=3.0,
                        help='Maximal distance from the frame center to the cell center, '
                             'in degrees; 0 to use every cell overlapping the frame')
    parser.add_argument('-v', '--verbose', action='store_true', help='Verbose')

    args = parser.parse_args()

    cells = make_cells()

    favor2 = Favor2(dbname=args.db, dbhost=args.dbhost)

    for i, filename in enumerate(args.files):
        if len(args.files) > 1:
            print(i, '/', len(args.files), filename, flush=True)

        try:
            process_file(filename, favor2=favor2, verbose=args.verbose, replace=args.replace,
                         cells=cells, photodir=args.photodir, celldir=args.celldir,
                         max_fwhm=args.max_fwhm, max_color_term=args.max_color_term,
                         max_std=args.max_std, min_zp=args.min_zp, min_stars=args.min_stars,
                         max_distance=args.max_distance)
        except KeyboardInterrupt:
            raise
        except:
            print('\nException while processing:', filename, file=sys.stderr)
            traceback.print_exc()
