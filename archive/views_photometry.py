from django.http import HttpResponse, FileResponse, JsonResponse
from django.template.response import TemplateResponse
from django.shortcuts import redirect
from django.views.decorators.cache import cache_page
from django.views.decorators.csrf import csrf_protect
from django.db.models import Q

from django.core.cache import cache

from matplotlib.backends.backend_agg import FigureCanvasAgg as FigureCanvas
from matplotlib.figure import Figure
import numpy as np
import json
import datetime
import hashlib
import pickle
import warnings

from astropy.time import Time
from astropy.stats import mad_std
from astropy.timeseries import LombScargle
from scipy.signal import find_peaks

from .models import Photometry

from favor2 import get_time_from_night

def radectoxieta(ra, dec, ra0=0, dec0=0):
    ra,dec = [np.asarray(_) for _ in (ra,dec)]
    delta_ra = np.asarray(ra - ra0)

    delta_ra[(ra < 10) & (ra0 > 350)] += 360
    delta_ra[(ra > 350) & (ra0 < 10)] -= 360

    xx = np.cos(dec*np.pi/180)*np.sin(delta_ra*np.pi/180)
    yy = np.sin(dec0*np.pi/180)*np.sin(dec*np.pi/180) + np.cos(dec0*np.pi/180)*np.cos(dec*np.pi/180)*np.cos(delta_ra*np.pi/180)
    xi = (xx/yy)

    xx = np.cos(dec0*np.pi/180)*np.sin(dec*np.pi/180) - np.sin(dec0*np.pi/180)*np.cos(dec*np.pi/180)*np.cos(delta_ra*np.pi/180)
    eta = (xx/yy)

    xi *= 180./np.pi
    eta *= 180./np.pi

    return xi,eta

def get_lc(params):
    """Queryset of the measurements matching the search constraints.

    `params` is any mapping of the query parameters, so both `request.GET` and
    a plain dictionary of them will do."""
    lc = Photometry.objects.order_by('time')

    night1 = params.get('night1')
    if night1:
        lc = lc.filter(time__gte=get_time_from_night(night1))

    night2 = params.get('night2')
    if night2:
        lc = lc.filter(time__lte=get_time_from_night(night2, end=True))

    # Filter out bad data
    # lc = lc.filter(Q(night__lt='20190216') | Q(night__gt='20190222'))

    channel = params.get('channel')
    if channel and channel != 'all':
        lc = lc.filter(channel=channel)

    magerr = params.get('magerr')
    if magerr:
        magerr = float(magerr)
        lc = lc.filter(magerr__lt=magerr)

    nstars = params.get('nstars')
    if nstars:
        nstars = int(nstars)
        lc = lc.filter(nstars__gte=nstars)

    ra = float(params.get('ra'))
    dec = float(params.get('dec'))
    sr = float(params.get('sr', 0.01))

    # Lc with centers within given search radius
    lc = lc.extra(where=["q3c_radial_query(ra, dec, %s, %s, %s)"], params=(ra, dec, sr))

    return lc

# TODO: move to lcs.py
def filter_lc(mag, cbv, bv=None):
    # Apply the (linear) color term: recover each star's B-V from its own light
    # curve and correct the per-frame color-term variation
    if bv is None:
        bv = get_bv(mag, cbv)

    return mag + bv*cbv

# Default half-width of the clump of consecutive exposures, in seconds. The
# survey acquires several (typically three) 20 s exposures in a row before
# repointing, so points inside a clump are ~20 s apart (~40 s if a frame is
# missing) while different clumps are separated by at least ~15 minutes.
AVERAGE_WINDOW = 120.0

# A group is additionally not allowed to span more than this many times the
# window, so that a long continuous sequence of exposures (e.g. a GRB
# follow-up) is binned instead of being collapsed into a single point.
AVERAGE_MAX_SPAN_FACTOR = 3

# How the measurements of a group are combined
AVERAGE_MODES = ['mean', 'median', 'clipped']
AVERAGE_MODE = 'mean'

# How far a measurement may deviate from the median of its group, in units of
# the expected uncertainty of that deviation, before the `clipped` mode drops it.
# Kept loose, as the point of the mode is to remove the grossly spoiled
# measurements rather than to trim the distribution.
AVERAGE_CLIP_SIGMA = 5.0

# Systematic scatter of the survey photometry, added in quadrature to the errors
# when deciding what deviates. The reported errors are photometric only, while
# the light curves have an irreducible floor of about this size, so without it a
# bright star with tiny errors would have its perfectly normal points rejected.
AVERAGE_CLIP_FLOOR = 0.02


def group_close_measurements(times, keys, window=AVERAGE_WINDOW):
    """Assign a group id to measurements that are close in time.

    Measurements sharing the same `key` (channel and filter) and separated by
    no more than `window` seconds from the previous one belong to the same
    group. Grouping is done per key, so simultaneous exposures from different
    channels do not interfere with each other."""
    groups = np.full(len(times), -1, dtype=int)
    gid = 0

    for key in set(keys):
        sel = np.where(keys == key)[0]
        sel = sel[np.argsort(times[sel])]

        start = None
        prev = None

        for i in sel:
            if prev is not None:
                gap = (times[i] - prev).total_seconds()
                span = (times[i] - start).total_seconds()
                if gap > window or span > AVERAGE_MAX_SPAN_FACTOR*window:
                    gid += 1
                    start = times[i]
            else:
                start = times[i]

            groups[i] = gid
            prev = times[i]

        gid += 1

    return groups


def clip_group(mags, magerrs, sigma=AVERAGE_CLIP_SIGMA, floor=AVERAGE_CLIP_FLOOR):
    """Members of a group not deviating from its median.

    The deviation of every measurement from the median of the group is compared
    with what its own error, and the error of the median itself, allow. This is
    what an inverse-variance weighted mean cannot do on its own: a spuriously
    bright measurement is by construction assigned a small error, so it comes
    with an enormous weight and the average follows it instead of the good
    points. Fewer than three measurements are left alone, as with two of them
    there is no way to tell which one is the outlier."""
    idx = np.ones(len(mags), dtype=bool)

    if len(mags) < 3:
        return idx

    median = np.median(mags)

    # Uncertainty of the median, taken as that of a typical member. Being a
    # rough scale rather than a rigorous error, it needs no sqrt(N) refinement.
    err0 = np.median(magerrs)

    with np.errstate(invalid='ignore'):
        scale = np.sqrt(magerrs**2 + err0**2 + 2*floor**2)
        passed = np.abs(mags - median) < sigma*scale

    # A group where the test is unusable (missing errors, or everything
    # rejected) is kept whole rather than silently emptied
    if not np.all(np.isfinite(scale)) or not np.any(passed):
        return idx

    return passed


def average_lc(data, window=AVERAGE_WINDOW, mode=AVERAGE_MODE):
    """Average measurements clustered in time, improving the accuracy.

    In the `mean` mode the magnitudes within a group are combined with an
    inverse-variance weighted mean, so the uncertainty of a group of N similar
    points shrinks roughly as sqrt(N). The `median` mode takes their median
    instead, which resists a single spoiled measurement at the cost of a larger
    uncertainty. The `clipped` mode first drops the members deviating from the
    median of their group (see `clip_group`) and then takes the weighted mean of
    the rest, keeping the precision of the mean where nothing is wrong. Flags are
    OR-ed together, the remaining columns are combined the same way as the
    magnitudes, and `npoints` reports how many measurements went into every
    result - which in the `clipped` mode is the number actually used, not the
    number of measurements the group started with."""
    combine = np.median if mode == 'median' else np.mean

    keys = np.array(
        ['%s_%s' % (c, f) for c, f in zip(data['channels'], data['filters'])]
    )
    groups = group_close_measurements(data['times'], keys, window=window)

    result = {_: [] for _ in data}
    result['npoints'] = []
    # Time of the first frame of the group. The averaged point itself is placed
    # at the mean time, which for an incomplete group corresponds to no frame at
    # all, so keep an actual timestamp to refer back to the original image.
    result['times0'] = []

    for gid in sorted(set(groups)):
        idx = groups == gid

        if mode == 'clipped':
            # The rejected members drop out of every column, not just of the
            # magnitude, so that the result describes the same measurements
            sel = np.where(idx)[0]
            idx = np.zeros_like(idx)
            idx[sel[clip_group(data['mags'][sel], data['magerrs'][sel])]] = True

        n = np.sum(idx)

        mag = data['mags'][idx]
        magerr = data['magerrs'][idx]

        if mode == 'median':
            result['mags'].append(np.median(mag))

            # The median is a noisier estimator than the mean: asymptotically its
            # variance is larger by pi/2. For one or two points it is just their
            # unweighted mean, so the plain error of the mean applies there.
            sigma = np.sqrt(np.mean(magerr**2)/n)
            result['magerrs'].append(sigma if n < 3 else np.sqrt(0.5*np.pi)*sigma)
        else:
            # Inverse-variance weights, falling back to equal ones if the errors
            # are missing or degenerate
            with np.errstate(divide='ignore', invalid='ignore'):
                weights = 1.0/magerr**2
            if not np.all(np.isfinite(weights)) or np.sum(weights) <= 0:
                weights = np.ones_like(mag)

            result['mags'].append(np.sum(weights*mag)/np.sum(weights))
            result['magerrs'].append(np.sqrt(1.0/np.sum(weights)))

        # Central time of the group
        mjd = data['mjds'][idx]
        result['mjds'].append(combine(mjd))
        result['times'].append(Time(combine(mjd), format='mjd').datetime)

        # Any problem with a constituent frame marks the average. Kept as float
        # to match the type of the non-averaged points.
        gflags = np.nan_to_num(np.asarray(data['flags'][idx], dtype=float)).astype(int)
        result['flags'].append(float(np.bitwise_or.reduce(gflags)))

        # Channel and filter are constant inside a group by construction
        result['channels'].append(data['channels'][idx][0])
        result['filters'].append(data['filters'][idx][0])

        for _ in ['ras', 'decs', 'fwhms', 'color_terms', 'stds', 'nstars', 'zp_stds', 'concentrations']:
            result[_].append(combine(data[_][idx]))

        result['npoints'].append(int(n))
        result['times0'].append(min(data['times'][idx]))

    return {_: np.array(result[_]) for _ in result}


# Automatic cuts applied to the measurements, as (column, side, nsigma), where
# the side tells which tail is rejected: `upper` and `lower` clip the large and
# the small values respectively, `both` keeps a symmetric band around the median.
#
# Note that none of these is a cut on the magnitude itself. Clipping magnitudes
# would throw away exactly the deep eclipses one usually looks for, so it is left
# to the explicit `sigma` option instead. Even the error is clipped loosely, as a
# fainter star is genuinely measured less precisely.
QUALITY_CUTS = [
    ('std', 'upper', 3.0),            # scatter of the photometric solution
    ('fwhm', 'upper', 3.0),           # seeing
    ('magerr', 'upper', 5.0),         # measurements spoiled on a good frame
    ('zp_std', 'upper', 5.0),         # spatial variation of the zero point
    ('final_frac', 'lower', 3.0),     # fraction of the stars the fit kept
    ('color_term', 'both', 5.0),      # frames with an atypical color response
    ('concentration', 'both', 3.0),   # sources not shaped like a point one
]


def quality_cuts(columns):
    """Points passing the standard quality cuts.

    `columns` is a mapping of the measurement columns; the ones missing from it
    are simply not used. The flagged measurements are rejected outright, and the
    rest of the columns are clipped iteratively around their median."""
    idx = np.asarray(columns['flags']) < 2

    for name, side, nsigma in QUALITY_CUTS:
        values = columns.get(name)
        if values is None:
            continue

        values = np.asarray(values, dtype=float)

        for _ in range(3):
            if not np.sum(idx):
                return idx

            median = np.nanmedian(values[idx])
            sigma = mad_std(values[idx], ignore_nan=True)

            # A column that is entirely missing, or constant, carries no
            # information to cut on - leave the measurements alone
            if not np.isfinite(median) or not np.isfinite(sigma) or sigma <= 0:
                break

            if side == 'upper':
                passed = values < median + nsigma*sigma
            elif side == 'lower':
                passed = values > median - nsigma*sigma
            else:
                passed = np.abs(values - median) < nsigma*sigma

            if np.sum(idx & passed) == np.sum(idx):
                break

            idx = idx & passed

    return idx


def get_bv(mag, cbv):
    idx = np.isfinite(mag)

    if not np.sum(idx):
        return 0

    X = np.vstack([np.ones_like(mag), cbv]).T
    Y = mag

    idx = np.ones_like(Y, dtype=bool)
    for i in range(3):
        C = np.linalg.lstsq(X[idx], Y[idx])[0]
        YY = np.sum(X*C, axis=1)
        idx = np.abs(Y-YY) < 3.0*mad_std(Y-YY)

        return -C[1]

# Everything stored for a measurement, dumped by the full text export
FULL_COLUMNS = [
    'time', 'channel', 'ra', 'dec', 'mag', 'magerr', 'x', 'y', 'fwhm',
    'flags', 'cat', 'color_term', 'crowding', 'flux_radius', 'concentration',
    'centroid_offset', 'std', 'zp_std', 'nstars', 'final_frac',
]

FULL_HEADER = ('# Date Time MJD Channel RA Dec Mag Magerr X Y FWHM Flags Cat'
               ' ColorTerm Crowding FluxRadius Concentration CentroidOffset'
               ' Std ZpStd Nstars FinalFrac MagCalib')


def lc_full_text(request):
    """Dump every measurement matching the query, with all the stored columns.

    The values are given exactly as they are in the database: no color term
    correction, no quality cuts and no averaging, so that the export may be
    used as a starting point for an independent analysis. Only the search
    constraints themselves (position, nights, channel, maximal error) are
    applied."""
    lc = get_lc(request.GET)

    ra = float(request.GET.get('ra'))
    dec = float(request.GET.get('dec'))
    sr = float(request.GET.get('sr', 0.01))

    rows = list(lc.values_list(*FULL_COLUMNS))
    mjds = Time([_[0] for _ in rows]).mjd if rows else []

    # Color calibrated magnitude, appended as the last column for convenience.
    # The B-V is the one used for the displayed light curve, i.e. either forced
    # through the form or recovered from the points passing the quality cuts.
    def column(name):
        return np.array([_[FULL_COLUMNS.index(name)] for _ in rows], dtype=float)

    bv = 0.0
    mags_calib = []

    if rows:
        mags, color_terms = column('mag'), column('color_term')

        if request.GET.get('bv_forced'):
            bv = float(request.GET.get('bv_forced'))
        else:
            idx = quality_cuts({
                _: column(_) for _ in
                ['flags', 'std', 'fwhm', 'magerr', 'zp_std', 'final_frac',
                 'color_term', 'concentration']
            })
            bv = get_bv(mags[idx], color_terms[idx]) if np.sum(idx) else 0.0

        mags_calib = filter_lc(mags, color_terms, bv)

    response = HttpResponse(content_type='text/plain')
    response['Content-Disposition'] = 'attachment; filename=lc_full_%s_%s_%s.txt' % (ra, dec, sr)

    print('# MagCalib = Mag + (B-V)*ColorTerm with B-V = %.4f' % bv, file=response)
    print(FULL_HEADER, file=response)

    for i, row in enumerate(rows):
        # Keep the columns parseable when something is missing in the database
        values = ['nan' if _ is None else _ for _ in row[1:]]
        print(row[0], mjds[i], *values, mags_calib[i], file=response)

    return response


# The query parameters the data themselves depend on. Everything else - the
# resolved name, the plot size, the output mode - only affects the presentation,
# so it must not take part in the cache key below.
LC_PARAMS = [
    'ra', 'dec', 'sr', 'night1', 'night2', 'channel', 'magerr', 'nstars',
    'nofiltering', 'bv_forced', 'sigma', 'average', 'average_window', 'average_mode',
]

LC_CACHE_TIMEOUT = 600

# Longer light curves are served but not kept: a wide cone may cover a lot of
# stars at once, and an entry costs roughly 140 KiB per thousand points
LC_CACHE_MAX_POINTS = 20000


def lc_query_params(request):
    """Stable, hashable form of the parameters the data depend on."""
    return tuple((_, request.GET.get(_)) for _ in LC_PARAMS)


def build_lc(params):
    """Load a light curve and bring it into the form it is displayed in.

    Applies the quality cuts, the color term correction and the optional
    averaging, and returns the resulting columns together with the values
    describing how they were obtained."""
    lc = get_lc(params)

    times = np.array([_.time for _ in lc])
    channels = np.array([_.channel for _ in lc])
    # filters = np.array([_.filter for _ in lc])
    filters = np.array(['V' for _ in times])
    ras = np.array([_.ra for _ in lc])
    decs = np.array([_.dec for _ in lc])
    mags = np.array([_.mag for _ in lc])
    magerrs = np.array([_.magerr for _ in lc])

    flags = np.array([_.flags for _ in lc])
    fwhms = np.array([_.fwhm for _ in lc])
    color_terms = np.array([_.color_term for _ in lc])

    stds = np.array([_.std for _ in lc])
    nstars = np.array([_.nstars for _ in lc])

    # Diagnostics shown in the debug mode. Cast to float so that missing
    # values become NaNs instead of breaking the arrays.
    zp_stds = np.array([_.zp_std for _ in lc], dtype=float)
    concentrations = np.array([_.concentration for _ in lc], dtype=float)

    # Used by the quality cuts only, so not carried into the result
    final_fracs = np.array([_.final_frac for _ in lc], dtype=float)

    mjds = Time(times).mjd if len(times) else []

    cols = np.array([{'B':'blue', 'V':'green', 'R':'red', 'I':'orange', 'z':'magenta'}.get(_, 'black') for _ in filters])

    filtering = not params.get('nofiltering')
    bv_forced = params.get('bv_forced', None)

    # Quality cuts
    idx0 = np.ones_like(mags, dtype=bool)
    if filtering and len(mags):
        idx0 = quality_cuts({
            'flags': flags, 'std': stds, 'fwhm': fwhms, 'magerr': magerrs,
            'zp_std': zp_stds, 'final_frac': final_fracs,
            'color_term': color_terms, 'concentration': concentrations,
        })

    if bv_forced:
        bv = float(bv_forced)
    else:
        bv = get_bv(mags[idx0], color_terms[idx0])
    mags = filter_lc(mags, color_terms, bv)

    # Optional clipping of the magnitudes themselves, off unless asked for. It
    # is kept apart from the automatic cuts above on purpose: those reject the
    # measurements known to be bad, while this one rejects whatever deviates,
    # and so happily removes the deep eclipses of a genuine variable along with
    # the outliers. Applied after the color term, i.e. to the displayed values.
    try:
        sigma = float(params.get('sigma') or 0)
    except ValueError:
        sigma = 0

    if sigma > 0 and np.sum(idx0) > 2:
        for _ in range(3):
            median = np.median(mags[idx0])
            scatter = mad_std(mags[idx0])

            if not np.isfinite(scatter) or scatter <= 0:
                break

            passed = idx0 & (np.abs(mags - median) < sigma*scatter)

            if np.sum(passed) == np.sum(idx0) or not np.sum(passed):
                break

            idx0 = passed

    # Optionally average the measurements clustered in time (the survey takes
    # several consecutive exposures per channel before repointing). Averaging
    # is applied to the points surviving the quality cuts above.
    averaging = bool(params.get('average'))
    try:
        average_window = float(params.get('average_window') or AVERAGE_WINDOW)
    except ValueError:
        average_window = AVERAGE_WINDOW

    average_mode = params.get('average_mode') or AVERAGE_MODE
    if average_mode not in AVERAGE_MODES:
        average_mode = AVERAGE_MODE

    npoints = None
    # Timestamp identifying the frame behind every point; for an averaged group
    # it is the first frame of the group, as the point itself sits at mean time
    times0 = times

    if averaging and np.sum(idx0) > 0:
        data = average_lc(
            {
                'times': times[idx0], 'mjds': np.asarray(mjds)[idx0],
                'channels': channels[idx0], 'filters': filters[idx0],
                'ras': ras[idx0], 'decs': decs[idx0],
                'mags': mags[idx0], 'magerrs': magerrs[idx0],
                'flags': flags[idx0], 'fwhms': fwhms[idx0],
                'color_terms': color_terms[idx0],
                'stds': stds[idx0], 'nstars': nstars[idx0],
                'zp_stds': zp_stds[idx0], 'concentrations': concentrations[idx0],
            },
            window=average_window,
            mode=average_mode,
        )

        times, mjds = data['times'], data['mjds']
        channels, filters = data['channels'], data['filters']
        ras, decs = data['ras'], data['decs']
        mags, magerrs = data['mags'], data['magerrs']
        flags, fwhms = data['flags'], data['fwhms']
        color_terms, stds, nstars = data['color_terms'], data['stds'], data['nstars']
        zp_stds, concentrations = data['zp_stds'], data['concentrations']
        npoints = data['npoints']
        times0 = data['times0']

        # Quality cuts are already applied, and the colors have to follow the
        # (possibly re-ordered) averaged points
        idx0 = np.ones_like(mags, dtype=bool)
        cols = np.array([{'B':'blue', 'V':'green', 'R':'red', 'I':'orange', 'z':'magenta'}.get(_, 'black') for _ in filters])

    return {
        'times': times, 'mjds': np.asarray(mjds), 'times0': times0,
        'channels': channels, 'filters': filters, 'cols': cols,
        'ras': ras, 'decs': decs,
        'mags': mags, 'magerrs': magerrs,
        'flags': flags, 'fwhms': fwhms, 'color_terms': color_terms,
        'stds': stds, 'nstars': nstars,
        'zp_stds': zp_stds, 'concentrations': concentrations,
        'npoints': npoints, 'idx0': idx0, 'bv': bv, 'filtering': filtering,
        'averaging': averaging, 'average_window': average_window,
        'average_mode': average_mode,
    }


def cached_lc(request):
    """`build_lc` for a request, keeping the result for the other views.

    The same light curve is asked for by the plot, by the period search and by
    the exports in turn, so hold on to it instead of querying the database anew
    every time."""
    params = lc_query_params(request)
    key = 'lc:' + hashlib.md5(pickle.dumps(params)).hexdigest()

    data = cache.get(key)
    if data is not None:
        return data

    data = build_lc(dict(params))

    if len(data['times']) <= LC_CACHE_MAX_POINTS:
        cache.set(key, data, LC_CACHE_TIMEOUT)

    return data


# Shortest period searched by default, in days. The survey visits a field a few
# times a night at best, so shorter periods are mostly aliases anyway, and the
# frequency grid needed for them grows accordingly.
PERIOD_MIN = 0.05
PERIOD_SAMPLES_PER_PEAK = 5

# The grid is what the search costs - it grows with the time span and with the
# shortest period, and is independent of the number of points - so cap it to
# keep a single request within a second or so
PERIOD_MAX_FREQUENCIES = 500000

# The full periodogram is far too big to ship, so it is sent decimated to this
# many points, keeping the maxima rather than sampling them away
PERIOD_PLOT_POINTS = 2000

PERIOD_MIN_POINTS = 10
PERIOD_NPEAKS = 5
PERIOD_CACHE_TIMEOUT = 600

# Periods the sampling itself imprints on any periodogram from this survey: the
# solar and sidereal day with their harmonics, and the year
PERIOD_ALIASES = [1.0, 0.5, 1/3, 0.99726957, 0.49863478, 365.25]


def find_period(mjds, mags, magerrs, pmin, pmax):
    """Lomb-Scargle periodogram of a light curve and its highest peaks."""
    ls = LombScargle(mjds, mags, magerrs)

    span = np.max(mjds) - np.min(mjds)
    fmin, fmax = 1.0/pmax, 1.0/pmin

    nfreq = int(np.ceil(PERIOD_SAMPLES_PER_PEAK * span * (fmax - fmin)))
    truncated = nfreq > PERIOD_MAX_FREQUENCIES
    nfreq = int(np.clip(nfreq, 100, PERIOD_MAX_FREQUENCIES))

    freq = np.linspace(fmin, fmax, nfreq)
    power = ls.power(freq)

    # Highest local maxima, so that the neighbouring samples of one and the same
    # peak are not reported as separate detections
    idx, _ = find_peaks(power)
    if not len(idx):
        idx = np.array([np.argmax(power)])
    idx = idx[np.argsort(power[idx])[::-1]][:PERIOD_NPEAKS]

    peaks = []
    for i in idx:
        # The analytic false alarm probability is not always computable, and
        # degenerates for a handful of points, so report it only when it is sane
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                fap = float(ls.false_alarm_probability(power[i], method='baluev'))
            if not np.isfinite(fap):
                fap = None
        except Exception:
            fap = None

        peaks.append({
            'period': round(float(1.0/freq[i]), 6),
            'power': round(float(power[i]), 4),
            'fap': fap,
        })

    # Decimate for display by keeping the largest value of every bin, so that a
    # narrow peak survives instead of falling between the samples
    nbins = min(PERIOD_PLOT_POINTS, nfreq)
    edges = np.linspace(0, nfreq, nbins + 1).astype(int)
    pp, pw = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        if b > a:
            j = a + int(np.argmax(power[a:b]))
            # Rounded, as the full precision only inflates the response
            pp.append(round(float(1.0/freq[j]), 6))
            pw.append(round(float(power[j]), 4))

    return {
        'periods': pp, 'power': pw, 'peaks': peaks,
        'nfreq': nfreq, 'truncated': truncated,
        'pmin': float(pmin), 'pmax': float(pmax), 'span': float(span),
        'aliases': [_ for _ in PERIOD_ALIASES if pmin <= _ <= pmax],
    }


def period(request):
    """Search the displayed light curve for a period."""
    data = cached_lc(request)

    idx = data['idx0']
    mjds = np.asarray(data['mjds'])[idx]
    mags = np.asarray(data['mags'])[idx]
    magerrs = np.asarray(data['magerrs'])[idx]

    if len(mjds) < PERIOD_MIN_POINTS:
        return JsonResponse({
            'error': 'Too few points (%d) to search for a period' % len(mjds),
        }, status=400)

    span = np.max(mjds) - np.min(mjds)

    try:
        pmin = float(request.GET.get('pmin') or PERIOD_MIN)
    except ValueError:
        pmin = PERIOD_MIN

    try:
        pmax = float(request.GET.get('pmax') or 0.5*span)
    except ValueError:
        pmax = 0.5*span

    pmin = max(pmin, 1e-4)
    pmax = min(max(pmax, 2*pmin), span)

    key = 'period:' + hashlib.md5(pickle.dumps(
        (lc_query_params(request), pmin, pmax))).hexdigest()

    result = cache.get(key)
    if result is None:
        result = find_period(mjds, mags, magerrs, pmin, pmax)
        cache.set(key, result, PERIOD_CACHE_TIMEOUT)

    result = dict(result)
    result['npoints'] = int(len(mjds))
    # Reference epoch for folding, so that the phase does not depend on the
    # window the light curve happens to be displayed in
    result['epoch'] = float(np.min(mjds))

    return JsonResponse(result)


def json_finite(value):
    """Float, or list of floats, safe to serialize, with the non-finite ones nulled.

    `json.dumps` writes NaNs and infinities as bare `NaN` and `Infinity`, which
    no strict JSON parser - the browser's included - will read back. Missing
    diagnostics reach here as NaNs whenever the quality cuts are disabled, as
    then nothing rejects them on the way."""
    if np.ndim(value):
        return [json_finite(_) for _ in value]

    value = float(value)

    return value if np.isfinite(value) else None


def lc(request, mode="jpg", size=800):
    if mode == 'text':
        # Raw dump, bypassing the color term correction and the cuts below
        return lc_full_text(request)

    data = cached_lc(request)

    times, mjds, times0 = data['times'], data['mjds'], data['times0']
    channels, filters, cols = data['channels'], data['filters'], data['cols']
    ras, decs = data['ras'], data['decs']
    mags, magerrs = data['mags'], data['magerrs']
    flags, fwhms, color_terms = data['flags'], data['fwhms'], data['color_terms']
    stds, nstars = data['stds'], data['nstars']
    zp_stds, concentrations = data['zp_stds'], data['concentrations']
    npoints, idx0, bv = data['npoints'], data['idx0'], data['bv']
    averaging = data['averaging']
    average_window, average_mode = data['average_window'], data['average_mode']

    ra = float(request.GET.get('ra'))
    dec = float(request.GET.get('dec'))
    sr = float(request.GET.get('sr', 0.01))
    name = request.GET.get('name')

    if name in ['sexadecimal', 'degrees']:
        name = None

    context = {}

    context['ra'] = ra
    context['dec'] = dec
    context['sr'] = sr
    context['filtering'] = data['filtering']

    if name:
        title = '%s - ' % name
    else:
        title = ''

    title += '%.4f %.3f %.3f - %d pts - mean=%.2f std=%.2f B-V=%.2f' % (ra, dec, sr, len(mags[idx0]), np.mean(mags[idx0]), np.std(mags[idx0]), bv)

    if averaging:
        title += ' - %s over %.0f s' % (
            'median' if average_mode == 'median' else 'averaged', average_window)

    xi,eta = radectoxieta(ras, decs, ra, dec)
    xi *= 3600
    eta *= 3600

    if mode == 'jpeg':
        # Plot lc
        fig = Figure(facecolor='white', dpi=72, figsize=(size/72,0.5*size/72), tight_layout=True)
        ax = fig.add_subplot(111)
        ax.grid(True, alpha=0.1, color='gray')

        for fn in np.unique(filters):
            idx = idx0 & (filters == fn)

            if len(mags[idx]) < 2:
                continue

            ax.errorbar(times[idx], mags[idx], magerrs[idx], fmt='.', color=cols[idx][0], capsize=0, alpha=0.3)
            ax.scatter(times[idx], mags[idx], marker='.', c=cols[idx][0])
            ax.invert_yaxis()

        ax.invert_yaxis()

        ax.set_title(title)

        canvas = FigureCanvas(fig)

        response = HttpResponse(content_type='image/jpeg')
        canvas.print_jpg(response)

        return response

    elif mode == 'json':
        lcs = []

        for fn in np.unique(filters):
            idx = idx0 & (filters == fn)

            if len(mags[idx]) < 2:
                continue

            times_idx = [_.isoformat() for _ in times[idx]]

            lcs.append({'filter': fn, 'color': cols[idx][0], 'bv': json_finite(bv),
                        'times': times_idx, 'mjds': json_finite(mjds[idx]), 'xi': json_finite(xi[idx]), 'eta': json_finite(eta[idx]),
                        'mags': json_finite(mags[idx]), 'magerrs': json_finite(magerrs[idx]), 'flags': list(flags[idx]),
                        'fwhms': json_finite(fwhms[idx]), 'channels': list(channels[idx]), 'color_terms': json_finite(color_terms[idx]),
                        'stds': json_finite(stds[idx]), 'nstars': list(nstars[idx]),
                        'zp_stds': json_finite(zp_stds[idx]), 'concentrations': json_finite(concentrations[idx]),
                        'times0': [_.isoformat() for _ in times0[idx]],
                        'npoints': [int(_) for _ in npoints[idx]] if npoints is not None else None})

        data = {'name': name, 'title': title, 'ra': ra, 'dec': dec, 'sr': sr, 'lcs': lcs}

        return HttpResponse(json.dumps(data, default=str), content_type="application/json")

    elif mode == 'mjd':
        # Reduced data, exactly as filtered, corrected and displayed
        response = HttpResponse(content_type='text/plain')

        response['Content-Disposition'] = 'attachment; filename=lc_mjd_%s_%s_%s.txt' % (ra, dec, sr)

        # Deliberately kept to three columns for compatibility with the
        # legacy software consuming this export
        print('# MJD Mag Magerr', file=response)

        idx = idx0

        for _ in range(len(times[idx])):
            print(mjds[idx][_], mags[idx][_], magerrs[idx][_], file=response)

        return response
