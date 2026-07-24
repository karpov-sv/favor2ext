#!/usr/bin/env python3

import os, sys, glob

import numpy as np

from astropy.wcs import WCS
from astropy.io import fits
from astropy.stats import mad_std
from astropy.time import Time

from favor2 import calibrate

from stdpipe import astrometry, photometry, pipeline

# Disable some annoying warnings from astropy
import warnings
from astropy.wcs import FITSFixedWarning
from astropy.io.fits.verify import VerifyWarning
warnings.simplefilter(action='ignore', category=FITSFixedWarning)
warnings.simplefilter(action='ignore', category=VerifyWarning)
warnings.simplefilter(action='ignore', category=RuntimeWarning)

from statsmodels.tools.sm_exceptions import ConvergenceWarning
warnings.simplefilter(action='ignore', category=ConvergenceWarning)

from favor2 import Favor2, get_night, parse_time


def save_objects(filename, obj):
    # Create directory hierarchy as necessary
    dirname = os.path.split(filename)[0]

    try:
        os.makedirs(dirname)
    except:
        pass

    if obj is None:
        # Create dummy empty file so that the frame is not re-processed
        with open(filename, 'w') as f:
            pass
        return

    obj.write(filename, format='parquet', overwrite=True)


def process_file(filename, favor2=None, verbose=False, replace=False, base='photometry', dbname=None, dbhost=None):
    # Base settings
    rel_aper = 1.5      # Aperture radius, in units of FWHM
    rel_bkgann = None   # Local background annulus, in units of FWHM
    bg_size = 128       # Background mesh size, in pixels
    minarea = 3
    sip_order = 2
    spatial_order = 3       # Order of spatial zero point variations
    fwhm_spatial_order = 2  # Order of spatial FWHM variations
    color_order = 3         # Order of the color-term polynomial (in B-V), as in the legacy pipeline
    refine_astrometry = False  # Mini-MegaTORTORA frames already carry a good WCS
    use_nonlin = False         # Non-linearity is handled by calibrate.calibrate()

    log = (verbose if callable(verbose) else print) if verbose else lambda *args, **kwargs: None

    if not os.path.exists(filename):
        log(f"No such file: {filename}")
        return

    header = fits.getheader(filename, -1)

    if header['TYPE'] not in ['survey', 'imaging', 'widefield', 'Swift', 'Fermi', 'BNO', 'test']:
        log(f"Incorrect file type: {header['TYPE']}")
        return

    channel = header.get('CHANNEL ID')
    fname = header.get('FILTER', 'unknown')
    time = parse_time(header['TIME'])
    shutter = header.get('SHUTTER', -1)

    if fname not in ['Clear'] or channel == 9:
        return

    # Mini-MegaTORTORA 'Clear' filter is closest to Johnson V
    effective_fname = 'V' if fname == 'Clear' else fname

    night = get_night(time)

    dirname = '%s/%s' % (base, night)
    basename = os.path.splitext(os.path.split(filename)[-1])[0]
    basename = dirname + '/' + basename
    objname = basename + '.parquet'

    if not replace and os.path.exists(objname):
        return

    log(filename, channel, night, fname, effective_fname)

    image = fits.getdata(filename, -1).astype(np.double)

    log(f"Image: {image.shape[1]} x {image.shape[0]}, channel {channel}, shutter {shutter}")

    if favor2 is None:
        favor2 = Favor2(dbname=dbname, dbhost=dbhost)

    # Basic calibration
    darkname = favor2.find_image('masterdark', header=header)
    flatname = favor2.find_image('masterflat', header=header)

    dark = fits.getdata(darkname) if darkname else None
    flat = fits.getdata(flatname) if flatname else None

    if dark is None or flat is None:
        log(f"No dark or flat for {filename}")
        save_objects(objname, None)
        return

    # Non-linearity correction, bias and dark subtraction
    image, header = calibrate.calibrate(image, header, dark=dark)

    if 'SATURATE' not in header:
        log(f"Calibration failed for {filename}")
        save_objects(objname, None)
        return

    # Flatfielding
    fmask = ~np.isfinite(flat) | (flat < 0.5)
    image[~fmask] *= np.median(flat[~fmask]) / flat[~fmask]

    log("Image calibrated")

    # Basic masking
    mask = ~np.isfinite(image) | fmask            # Detection mask
    smask = image > 0.9 * header['SATURATE']      # Saturated pixels
    dmask = dark > np.nanmedian(dark) + 10.0 * mad_std(dark)  # Hot pixels

    if header.get('BLEMISHCORRECTION', 1):
        # Mask permanently blemished pixels of this channel/shutter
        blemish = fits.getdata('calibrations/blemish_shutter_%d_channel_%d.fits' % (header['SHUTTER'], header['CHANNEL ID']))
        log(f"{100 * np.sum(blemish > 0) / blemish.size:.2f}% pixels blemished")
        dmask |= blemish > 0

    mask_full = mask | smask | dmask              # Measurement mask

    # WCS + catalogue
    wcs = WCS(header)
    pixscale = astrometry.get_pixscale(wcs=wcs)

    ra0, dec0, sr0 = astrometry.get_frame_center(header=header, shape=image.shape)

    gain = 0.67 if shutter == 0 else 1.9

    cat = favor2.get_stars(ra0, dec0, sr0, catalog='gaia', extra=['g<14'], limit=1000000)

    if cat is None or not len(cat):
        log(f"No catalogue stars for {filename}")
        save_objects(objname, None)
        return

    log(f"{len(cat)} catalogue stars, pixel scale {3600 * pixscale:.2f} arcsec/pix")

    # Object detection and grouped optimal-extraction photometry, which reduces
    # blending contamination in the crowded, undersampled MMT frames
    obj = photometry.get_objects_sep(
        image, mask=mask_full,
        mask_detect=mask,  # Lighter mask for detection
        thresh=3, r0=0, bg_size=bg_size, minarea=minarea,
        aper=rel_aper, bkgann=rel_bkgann,
        gain=gain,
        fwhm=True, fwhm_spatial_order=fwhm_spatial_order,
        optimal=True, centroid=False, group_sources=True,
        verbose=verbose,
    )

    if obj is None or not len(obj):
        log(f"No objects detected in {filename}")
        save_objects(objname, None)
        return

    log(f"{len(obj)} objects detected")

    fwhm = photometry.estimate_fwhm_from_objects(obj)
    if not fwhm or not np.isfinite(fwhm):
        fwhm = obj.meta['fwhm_phot']
    log(f"FWHM = {fwhm:.2f} pix")

    # Astrometric refinement
    if refine_astrometry:
        wcs = pipeline.refine_astrometry(
            obj, cat, wcs=wcs,
            cat_col_ra='ra', cat_col_dec='dec', cat_col_mag=effective_fname,
            order=sip_order,
            verbose=verbose, update=True,
        )

        if not wcs or not wcs.is_celestial:
            log(f"Astrometric refinement failed for {filename}")
            save_objects(objname, None)
            return

    obj['ra'], obj['dec'] = wcs.all_pix2world(obj['x'], obj['y'], 0)

    # Select 'good' non-variable catalogue stars in a reasonable color range
    cidx = (cat['good'] == 1) & (cat['var'] == 0)
    cidx &= np.isfinite(cat['B']) & np.isfinite(cat['V'])
    cidx &= (cat['B'] - cat['V'] > -0.5) & (cat['B'] - cat['V'] < 2.0)

    # Prefer isolated stars for calibration, using the widest avoidance radius that
    # still leaves enough stars. Crucial in crowded fields.
    for col in ['multi_70', 'multi_45', 'multi_30']:
        if col in cat.colnames and np.sum(cidx & (cat[col] == 0)) > 1000:
            cidx &= (cat[col] == 0)
            log(f"Using {col} isolation for calibration: {int(np.sum(cidx))} stars")
            break

    col_mag1, col_mag2 = 'B', 'V'

    # Photometric calibration without color term
    m = pipeline.calibrate_photometry(
        obj, cat[cidx], sr=0.5 * fwhm * pixscale,
        order=spatial_order,
        use_color=False,
        accept_flags=0x01, max_intrinsic_rms=0.02,
        cat_col_ra='ra', cat_col_dec='dec',
        cat_col_mag=effective_fname, cat_col_mag1=col_mag1, cat_col_mag2=col_mag2,
        verbose=verbose, bg_order=None, nonlin=use_nonlin,
    )

    # Photometric calibration with a color-term polynomial of order `color_order`
    # (does not update the object list)
    mc = pipeline.calibrate_photometry(
        obj, cat[cidx], sr=0.5 * fwhm * pixscale,
        order=spatial_order,
        use_color=color_order,
        accept_flags=0x01, max_intrinsic_rms=0.02,
        cat_col_ra='ra', cat_col_dec='dec',
        cat_col_mag=effective_fname, cat_col_mag1=col_mag1, cat_col_mag2=col_mag2,
        verbose=verbose, bg_order=None, nonlin=use_nonlin,
        update=False,
    )

    if not m or not mc:
        log(f"Photometric match failed for {filename}")
        save_objects(objname, None)
        return

    obj['zp'] = m['zero_fn'](obj['x'], obj['y'], mag=obj['mag'])
    obj['zp_err'] = m['zero_fn'](obj['x'], obj['y'], mag=obj['mag'], get_err=True)
    obj['mag_calib'] = obj['mag'] + obj['zp']
    obj['mag_calib_err'] = np.hypot(obj['magerr'], obj['zp_err'])

    # Color-fit spatial zero point (color term NOT applied here - it is stored
    # separately so that it can be applied downstream using each object's color)
    obj['mag_calib_color'] = obj['mag'] + mc['zero_fn'](obj['x'], obj['y'], mag=obj['mag'])
    obj['mag_calib_color_err'] = np.hypot(obj['magerr'], mc['zero_fn'](obj['x'], obj['y'], mag=obj['mag'], get_err=True))

    t = Time(time)

    obj.meta['filter_name'] = effective_fname
    obj.meta['color_term'] = mc['color_term']

    obj.meta['nstars_initial'] = int(np.sum(m['idx0']))
    obj.meta['nstars'] = int(np.sum(m['idx']))
    obj.meta['final_frac'] = float(np.mean(m['idx']))

    obj.meta['nstars_color'] = int(np.sum(mc['idx']))
    obj.meta['final_frac_color'] = float(np.mean(mc['idx']))

    resid = m['zero'] - m['zero_model']
    obj.meta['std'] = float(np.std(resid[m['idx']]))

    resid_color = mc['zero'] - mc['zero_model']
    obj.meta['std_color'] = float(np.std(resid_color[mc['idx']]))

    obj.meta['mag_limit'] = pipeline.get_detection_limit(obj, sn=5, verbose=verbose)

    obj.meta['filename'] = filename
    obj.meta['mjd'] = float(t.mjd)
    obj.meta['time'] = t.isot
    obj.meta['filter'] = fname
    obj.meta['cat_filter'] = effective_fname
    obj.meta['cat_filter1'] = col_mag1
    obj.meta['cat_filter2'] = col_mag2
    obj.meta['channel'] = channel
    obj.meta['shutter'] = shutter
    obj.meta['night'] = night

    log(f"{filename}: {obj.meta['nstars']} good matches, "
        f"std = {obj.meta['std']:.2f}, limit = {obj.meta['mag_limit']:.2f}")

    # Remove unserializable fields before storing
    obj.meta.pop('fwhm_phot_model', None)

    save_objects(objname, obj)


if __name__ == '__main__':
    from argparse import ArgumentParser

    parser = ArgumentParser(description='Extract calibrated photometry of freely detected objects')
    parser.add_argument('files', nargs='*', help='FITS files to process')
    parser.add_argument('-d', '--db', default='favor2', help='Database name')
    parser.add_argument('-H', '--host', dest='dbhost', help='Database host')
    parser.add_argument('-p', '--photodir', default='photometry', help='Base dir to store photometry')
    parser.add_argument('-r', '--replace', action='store_true', help='Replace already existing files')
    parser.add_argument('-v', '--verbose', action='store_true', help='Verbose')

    args = parser.parse_args()

    favor2 = Favor2(dbname=args.db, dbhost=args.dbhost) if len(args.files) > 1 else None

    for i, filename in enumerate(args.files):
        if len(args.files) > 1:
            print(i, '/', len(args.files), filename)
        try:
            process_file(filename, favor2=favor2, verbose=args.verbose, replace=args.replace,
                         base=args.photodir, dbname=args.db, dbhost=args.dbhost)
        except KeyboardInterrupt:
            raise
        except:
            print('\nException while processing:', filename, file=sys.stderr)
            import traceback
            traceback.print_exc()
