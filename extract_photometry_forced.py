#!/usr/bin/env python3

import os, sys, glob

import numpy as np

from astropy.wcs import WCS
from astropy.io import fits
from astropy.stats import mad_std
from astropy.time import Time
from astropy.table import Table, vstack

from scipy.spatial import cKDTree

from favor2 import calibrate

import sep_x as sep

from stdpipe import astrometry, photometry, pipeline

# Photometry quality flags OR-ed into the SEP flags column. SEP itself uses the
# high bits (0x200 masked, 0x800 optimal-failed, ...); the low bits are ours.
FLAG_BLENDED = 0x1  # aperture flux is significantly contaminated by neighbours


def aperture_flux_fraction(u, R_over_sigma, step=0.05):
    """Fraction of a point source's flux that falls inside a circular aperture
    when the source is offset from the aperture centre.

    The source is modelled as a unit 2D Gaussian; `u` is the offset and
    `R_over_sigma` the aperture radius, both in units of the Gaussian sigma.
    Since the aperture-to-PSF ratio is fixed per frame, this is evaluated once
    on a grid and interpolated. Returns F(u) for each u (F(0) < 1 due to the
    wings falling outside the aperture)."""
    R = float(R_over_sigma)
    g = np.arange(-R, R + step, step)
    xx, yy = np.meshgrid(g, g)
    inside = xx * xx + yy * yy <= R * R
    xin, yin = xx[inside], yy[inside]
    cell = step * step / (2.0 * np.pi)  # includes the 1/(2 pi sigma^2) Gaussian norm
    u = np.atleast_1d(np.asarray(u, dtype=float))
    out = np.array([cell * np.sum(np.exp(-((xin - uu) ** 2 + yin ** 2) / 2.0)) for uu in u])
    return out


def compute_crowding(obj, neigh_x, neigh_y, neigh_mag, neigh_idx, fwhm, rel_aper):
    """Per-object crowding metric: the flux from catalogue neighbours falling
    inside the aperture, as a fraction of the object's own aperture flux.

    Neighbour brightnesses come from the catalogue (Gaia), not from the frame,
    so a faint star sitting on a bright star's wing is correctly judged a
    negligible contaminator rather than a bright one, and the zero point cancels
    in the flux ratio. Neighbours are weighted by the fraction of their flux that
    reaches the aperture at their distance (`aperture_flux_fraction`)."""
    crowding = np.zeros(len(obj))
    if not len(neigh_x):
        return crowding

    sigma = fwhm / 2.3548
    R_over_sigma = rel_aper * 2.3548

    # Lookup table F(u)/F(0), tabulated out to where the aperture no longer
    # catches a meaningful part of an offset source
    ug = np.linspace(0, R_over_sigma + 8.0, 400)
    Fu = aperture_flux_fraction(ug, R_over_sigma)
    frac0 = Fu[0]

    cutoff = (rel_aper + 6.0 / 2.3548) * fwhm  # pixels; beyond this the weight ~ 0

    tree = cKDTree(np.column_stack([neigh_x, neigh_y]))
    tx = np.asarray(obj['x'], dtype=float)
    ty = np.asarray(obj['y'], dtype=float)
    tmag = np.asarray(obj['_crowd_mag'], dtype=float)
    tidx = np.asarray(obj['cat_idx'], dtype=int)

    neighbours = tree.query_ball_point(np.column_stack([tx, ty]), r=cutoff)
    for i, nb in enumerate(neighbours):
        if not np.isfinite(tmag[i]):
            crowding[i] = np.nan  # target magnitude unusable -> crowding unknown
            continue
        if not nb:
            continue
        nb = np.asarray(nb)
        if tidx[i] >= 0:
            nb = nb[neigh_idx[nb] != tidx[i]]  # exclude the object itself
        if not len(nb):
            continue
        d = np.hypot(neigh_x[nb] - tx[i], neigh_y[nb] - ty[i])
        w = np.interp(d / sigma, ug, Fu) / frac0
        crowding[i] = np.sum(10 ** (-0.4 * (neigh_mag[nb] - tmag[i])) * w)

    return crowding


def measure_shape_features(obj, image_sub, mask, fwhm, rel_aper):
    """Measured (image-level) shape features at the forced positions, to
    complement the catalogue-based crowding metric:
      - flux_radius: half-light radius in pixels (blends larger, cosmic rays
        smaller than the PSF, real stars ~ PSF),
      - concentration: ratio of core flux to aperture flux (sharpness),
      - centroid_offset: distance from the forced position to the windowed
        centroid (a neighbour pulling the centroid, or an astrometric error)."""
    x = np.ascontiguousarray(np.asarray(obj['x'], dtype=np.float64))
    y = np.ascontiguousarray(np.asarray(obj['y'], dtype=np.float64))
    img = np.ascontiguousarray(image_sub.astype(np.float64))
    m = mask.astype(bool) if mask is not None else None

    # Half-light radius, normalised by the object's own measured flux (not the
    # flux within rmax, which in a crowded field is dominated by neighbours and
    # would make this measure the field rather than the star)
    flux = np.ascontiguousarray(np.asarray(obj['flux'], dtype=np.float64))
    rmax = np.full(len(obj), 2.0 * fwhm)
    fr, _ = sep.flux_radius(img, x, y, rmax, 0.5, normflux=flux, mask=m, subpix=5)

    f_core, _, _ = sep.sum_circle(img, x, y, 0.5 * fwhm, mask=m, subpix=5)
    f_aper, _, _ = sep.sum_circle(img, x, y, rel_aper * fwhm, mask=m, subpix=5)
    with np.errstate(divide='ignore', invalid='ignore'):
        conc = np.where(f_aper > 0, f_core / f_aper, np.nan)

    xw, yw, _ = sep.winpos(img, x, y, fwhm / 2.3548, mask=m, subpix=5)
    offset = np.hypot(xw - x, yw - y)

    return fr, conc, offset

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
    rel_aper = 1.5      # Forced aperture radius, in units of FWHM
    # No local background annulus - the global background mesh (bg_size below)
    # handles it. The annulus used to dominate the runtime (its [5, 7] FWHM radii
    # are ~14-20 pixels against a ~4 pixel aperture) and in crowded fields it is
    # itself contaminated by neighbouring stars.
    rel_bkgann = None
    bg_size = 128       # Background mesh size, in pixels
    minarea = 3
    edge = 10           # Ignore catalogue positions this close to the frame edge
    sn = 5              # Minimal S/N of a measurement to keep
    spatial_order = 3       # Order of spatial zero point variations
    fwhm_spatial_order = 2  # Order of spatial FWHM variations
    color_order = 1         # Color-term polynomial order in B-V. Linear is sufficient with
                            # the DR3 synthetic B/V; higher orders overfit per frame (their
                            # coefficients are unstable and add temporal scatter).
    use_nonlin = False      # Non-linearity is handled by calibrate.calibrate()
    bg_order = 2
    crowding_threshold = 0.3  # Set FLAG_BLENDED above this aperture contamination fraction
                              # (the `crowding` column keeps the full value for finer cuts)
    save_min_concentration = 0.2  # Save-time reject for catalogue stars: drop measurements
                                  # whose in-aperture light is not concentrated like a point
                                  # source (a faint catalogue non-detection filled by a bright
                                  # neighbour's wing passes sn=5 on borrowed flux). A point
                                  # source has concentration ~0.5, a flat contaminant ~0.11.
                                  # NaN concentration (aperture flux <= 0) is kept; free
                                  # detections are never dropped here.
    # Photometric calibration uses Gaia DR3 synthetic photometry (explicit B/V/R
    # from XP spectra), which is more accurate than the DR2 empirical conversion.
    # Forced photometry positions still come from the deeper DR2 catalogue below.
    calib_catalog = 'gaiadr3syn'
    calib_mag_limit = 13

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

    if fname not in ['Clear']:
        return

    # Exclude channel 9
    # if channel == 9:
    #     return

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
        if dark is None:
            log(f"No dark for {filename}")
        else:
            log(f"No flat for {filename}")
        save_objects(objname, None)
        return

    # Non-linearity correction, bias and dark subtraction
    image, header = calibrate.calibrate(image, header, dark=dark, dark_key=darkname)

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

    # Separate, brighter catalogue for photometric calibration (see calib_* above)
    cat_calib = favor2.get_stars(ra0, dec0, sr0, catalog=calib_catalog,
                                 extra=['v<%g' % calib_mag_limit], limit=1000000)

    if cat_calib is None or not len(cat_calib):
        log(f"No calibration catalogue stars for {filename}")
        save_objects(objname, None)
        return

    log(f"{len(cat_calib)} {calib_catalog} calibration stars (V < {calib_mag_limit})")

    # Everything the database is needed for is done - the rest of the frame is pure
    # computation, and takes far longer than the queries did. Hand the connection
    # back instead of holding a server slot idle through it, so that the number of
    # workers is no longer capped by the server's max_connections. The next query,
    # on the next frame, reconnects on its own.
    favor2.release()

    # Detect objects - used to estimate a spatial FWHM model for aperture scaling
    # and to collect non-catalogue detections below
    obj_det = photometry.get_objects_sep(
        image, mask=mask_full, mask_detect=mask,
        thresh=5, r0=0, bg_size=bg_size, minarea=minarea,
        aper=rel_aper, gain=gain,
        fwhm=True, fwhm_spatial_order=fwhm_spatial_order,
        optimal=False, centroid=False, group_sources=True,
        verbose=False,
    )

    if obj_det is not None and len(obj_det):
        fwhm = obj_det.meta.get('fwhm_phot', None)
        fwhm_model = obj_det.meta.get('fwhm_phot_model', None)  # spatial FWHM (FWHMMap) or None
    else:
        fwhm, fwhm_model = None, None

    if not fwhm or not np.isfinite(fwhm):
        fwhm, fwhm_model = 2.0, None

    log(f"FWHM = {fwhm:.2f} pix from {0 if obj_det is None else len(obj_det)} detected objects")

    # Build the list of positions to measure: catalogue stars (forced) plus any
    # freely detected objects not coincident with a catalogue star (transients,
    # moving objects, etc.). The `cat` flag distinguishes the two.
    xc, yc = wcs.all_world2pix(np.asarray(cat['ra'], dtype=float), np.asarray(cat['dec'], dtype=float), 0)

    # Catalogue magnitude and index ride along as columns so they survive the
    # S/N filtering inside measure_objects_sep and can be used for crowding
    cat_mag = np.asarray(cat[effective_fname], dtype=float)

    obj_cat = Table()
    obj_cat['x'] = xc
    obj_cat['y'] = yc
    obj_cat['cat'] = np.ones(len(obj_cat), dtype=int)
    obj_cat['cat_idx'] = np.arange(len(obj_cat), dtype=int)
    obj_cat['cat_mag'] = cat_mag

    if obj_det is not None and len(obj_det):
        # Detections farther than one aperture from any catalogue star
        match_radius = max(rel_aper * fwhm, 2.0)  # pixels
        tree = cKDTree(np.array([xc, yc]).T)
        dist, _ = tree.query(np.array([obj_det['x'], obj_det['y']]).T, k=1)
        extra = dist > match_radius

        obj_extra = Table()
        obj_extra['x'] = np.asarray(obj_det['x'][extra], dtype=float)
        obj_extra['y'] = np.asarray(obj_det['y'][extra], dtype=float)
        obj_extra['cat'] = np.zeros(len(obj_extra), dtype=int)
        obj_extra['cat_idx'] = np.full(len(obj_extra), -1, dtype=int)
        obj_extra['cat_mag'] = np.full(len(obj_extra), np.nan)

        obj = vstack([obj_cat, obj_extra])
        log(f"{len(obj_cat)} catalogue positions + {len(obj_extra)} non-catalogue detections")
    else:
        obj = obj_cat
        log(f"{len(obj_cat)} catalogue positions, no detections to add")

    obj['ra'], obj['dec'] = wcs.all_pix2world(obj['x'], obj['y'], 0)

    # Keep only the positions falling inside the usable frame area
    inside = (obj['x'] > edge) & (obj['y'] > edge) & (obj['x'] < image.shape[1] - edge) & (obj['y'] < image.shape[0] - edge)
    obj = obj[inside]

    if not len(obj):
        log(f"No positions inside the frame for {filename}")
        save_objects(objname, None)
        return

    # Forced photometry at all positions using grouped optimal extraction, which
    # simultaneously solves overlapping sources and thus removes the flux
    # contamination that plain aperture photometry suffers from in the strongly
    # blended, undersampled MMT frames. The aperture/PSF width is scaled with the
    # spatial FWHM model when available (falling back to the scalar median).
    # measure_objects_sep uses SEP's native (C) grouped optimal extraction, which
    # is ~2x faster than the photutils path; positions are kept fixed.
    obj, bg_image, _ = photometry.measure_objects_sep(
        obj, image, aper=rel_aper, bkgann=rel_bkgann,
        fwhm=fwhm_model if fwhm_model is not None else fwhm,
        optimal=True, group_sources=True, fit_positions=False,
        mask=mask_full, gain=gain, bg_size=bg_size,
        centroid_iter=0, keep_negative=False, sn=sn,
        get_bg=True, verbose=verbose,
    )

    if obj is None or not len(obj):
        log(f"No objects measured in {filename}")
        save_objects(objname, None)
        return

    obj['fwhm'] = fwhm

    # Measured shape features (reusing the background from the measurement)
    obj['flux_radius'], obj['concentration'], obj['centroid_offset'] = \
        measure_shape_features(obj, image - bg_image, mask_full, fwhm, rel_aper)

    log(f"{len(obj)} objects measured with S/N > {sn} "
        f"({int(np.sum(obj['cat']))} catalogue, {int(np.sum(obj['cat'] == 0))} detections)")

    # Select 'good' non-variable calibration stars in a reasonable color range
    # cidx = (cat_calib['good'] == 1) & (cat_calib['var'] == 0)
    cidx = (cat_calib['var'] == 0)
    cidx &= np.isfinite(cat_calib['B']) & np.isfinite(cat_calib['V'])
    cidx &= (cat_calib['B'] - cat_calib['V'] > -0.5) & (cat_calib['B'] - cat_calib['V'] < 2.0)

    # Prefer isolated stars for calibration, using the widest avoidance radius that
    # still leaves enough stars (as in the legacy pipeline). Crucial in crowded fields.
    for col in ['multi_70', 'multi_45', 'multi_30']:
        if col in cat_calib.colnames and np.sum(cidx & (cat_calib[col] == 0)) > 1000:
            cidx &= (cat_calib[col] == 0)
            log(f"Using {col} isolation for calibration: {int(np.sum(cidx))} stars")
            break

    col_mag1, col_mag2 = 'B', 'V'

    # Photometric calibration with a color-term polynomial of order `color_order`.
    # The color term is stored separately (applied downstream using each object's
    # colour); the spatial zero point is applied here as `zp`.
    m = pipeline.calibrate_photometry(
        obj, cat_calib[cidx], sr=0.5 * fwhm * pixscale,
        order=spatial_order,
        use_color=color_order,
        accept_flags=0x01, max_intrinsic_rms=0.02,
        cat_col_ra='ra', cat_col_dec='dec',
        cat_col_mag=effective_fname, cat_col_mag1=col_mag1, cat_col_mag2=col_mag2,
        verbose=verbose, bg_order=bg_order, nonlin=use_nonlin,
        update=False,
    )

    if not m:
        log(f"Photometric match failed for {filename}")
        save_objects(objname, None)
        return

    obj['zp'] = m['zero_fn'](obj['x'], obj['y'], mag=obj['mag'])
    obj['zp_err'] = m['zero_fn'](obj['x'], obj['y'], mag=obj['mag'], get_err=True)
    obj['mag_calib'] = obj['mag'] + obj['zp']
    obj['mag_calib_err'] = np.hypot(obj['magerr'], obj['zp_err'])

    # Crowding: predicted neighbour flux contamination in the aperture, as a
    # fraction of the object's own flux. Neighbours are all catalogue stars with a
    # usable magnitude; the target brightness is its catalogue magnitude, or its
    # calibrated magnitude for non-catalogue detections.
    # Restrict to physically plausible magnitudes: the DR2 empirical B/V conversion
    # occasionally yields garbage values (V up to hundreds), which would otherwise
    # produce astronomically large flux ratios and a nonsensical crowding.
    def _usable_mag(m):
        return np.isfinite(m) & (m > -2) & (m < 20)

    neigh_ok = _usable_mag(cat_mag)
    _crowd_mag = np.where(np.isfinite(obj['cat_mag']), obj['cat_mag'], obj['mag_calib'])
    obj['_crowd_mag'] = np.where(_usable_mag(_crowd_mag), _crowd_mag, np.nan)
    obj['crowding'] = compute_crowding(
        obj, xc[neigh_ok], yc[neigh_ok], cat_mag[neigh_ok], np.where(neigh_ok)[0],
        fwhm, rel_aper,
    )
    obj.remove_columns(['_crowd_mag', 'cat_idx', 'cat_mag'])

    # Warn (do not reject) when the aperture is significantly contaminated. The
    # grouped optimal extraction deblends, so this is a reliability indicator for
    # downstream users, not a calibration cut (calibration star isolation is
    # handled separately by the multi_* catalogue selection above).
    obj['flags'][obj['crowding'] > crowding_threshold] |= FLAG_BLENDED

    # Final save-time reject: exclude catalogue positions that are not genuine
    # detections but pass the sn cut on flux borrowed from a bright neighbour's
    # wing. Such measurements have a flat, spread-out light profile (concentration
    # ~0.11) rather than a point source's peak (~0.5), so a low concentration is a
    # reliable, magnitude-stable indicator that leaves well-detected stars
    # untouched. Only catalogue stars are cut - free detections are detections by
    # construction; NaN concentration means no information and is kept.
    reject = (obj['cat'] == 1) & (obj['concentration'] < save_min_concentration)
    if np.any(reject):
        log(f"Rejecting {int(np.sum(reject))} contaminated catalogue non-detections "
            f"(concentration < {save_min_concentration})")
        obj = obj[~reject]

    if not len(obj):
        log(f"No objects left after concentration cut for {filename}")
        save_objects(objname, None)
        return

    t = Time(time)

    obj.meta['filter_name'] = effective_fname
    obj.meta['color_term'] = m['color_term']

    obj.meta['nstars'] = int(np.sum(m['idx']))
    obj.meta['final_frac'] = float(np.mean(m['idx']))

    resid = m['zero'] - m['zero_model']
    obj.meta['std'] = float(np.std(resid[m['idx']]))

    # Spread of the per-object zero point across the field. A bad frame (partial
    # cloud, poor WCS, etc.) has a larger zero-point scatter than a clean one.
    obj.meta['zp_std'] = float(np.std(obj['zp']))

    # May legitimately be None when the S/N model cannot be built or its root is
    # not found - the frame is still perfectly usable, the limit is just unknown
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

    mag_limit = obj.meta['mag_limit']
    log(f"{filename}: {obj.meta['nstars']} good matches, "
        f"std = {obj.meta['std']:.2f}, "
        f"limit = {'%.2f' % mag_limit if mag_limit is not None else 'unknown'}")

    # Remove unserializable fields before storing
    obj.meta.pop('fwhm_phot_model', None)

    save_objects(objname, obj)


if __name__ == '__main__':
    from argparse import ArgumentParser

    parser = ArgumentParser(description='Extract forced photometry at catalogue positions')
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
