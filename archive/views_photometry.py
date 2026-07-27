from django.http import HttpResponse, FileResponse
from django.template.response import TemplateResponse
from django.shortcuts import redirect
from django.views.decorators.cache import cache_page
from django.views.decorators.csrf import csrf_protect
from django.db.models import Q

from matplotlib.backends.backend_agg import FigureCanvasAgg as FigureCanvas
from matplotlib.figure import Figure
import numpy as np
import json
import datetime

from astropy.time import Time
from astropy.stats import mad_std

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

def get_lc(request):
    lc = Photometry.objects.order_by('time')

    night1 = request.GET.get('night1')
    if night1:
        lc = lc.filter(time__gte=get_time_from_night(night1))

    night2 = request.GET.get('night2')
    if night2:
        lc = lc.filter(time__lte=get_time_from_night(night2, end=True))

    # Filter out bad data
    # lc = lc.filter(Q(night__lt='20190216') | Q(night__gt='20190222'))

    channel = request.GET.get('channel')
    if channel and channel != 'all':
        lc = lc.filter(channel=channel)

    magerr = request.GET.get('magerr')
    if magerr:
        magerr = float(magerr)
        lc = lc.filter(magerr__lt=magerr)

    nstars = request.GET.get('nstars')
    if nstars:
        nstars = int(nstars)
        lc = lc.filter(nstars__gte=nstars)

    ra = float(request.GET.get('ra'))
    dec = float(request.GET.get('dec'))
    sr = float(request.GET.get('sr', 0.01))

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
AVERAGE_MODES = ['mean', 'median']
AVERAGE_MODE = 'mean'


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


def average_lc(data, window=AVERAGE_WINDOW, mode=AVERAGE_MODE):
    """Average measurements clustered in time, improving the accuracy.

    In the `mean` mode the magnitudes within a group are combined with an
    inverse-variance weighted mean, so the uncertainty of a group of N similar
    points shrinks roughly as sqrt(N). The `median` mode takes their median
    instead, which resists a single spoiled measurement at the cost of a larger
    uncertainty. Flags are OR-ed together, the remaining columns are combined
    the same way as the magnitudes, and `npoints` reports how many measurements
    went into every result."""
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


def quality_cuts(flags, stds, fwhms):
    """Points passing the standard quality cuts.

    Rejects the flagged measurements and then iteratively clips the frames
    with unusually large zero point scatter or seeing."""
    idx = np.asarray(flags) < 2

    for values in [np.asarray(stds), np.asarray(fwhms)]:
        for _ in range(3):
            if not np.sum(idx):
                return idx
            idx &= values < np.median(values[idx]) + 3.0*mad_std(values[idx])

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
    lc = get_lc(request)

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
            idx = quality_cuts(column('flags'), column('std'), column('fwhm'))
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


def lc(request, mode="jpg", size=800):
    if mode == 'text':
        # Raw dump, bypassing the color term correction and the cuts below
        return lc_full_text(request)

    if True:
        lc = get_lc(request)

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
    else:
        time0 = datetime.datetime(2018, 1, 1)

        times = np.array([time0 + datetime.timedelta(hours=8)*_ for _ in range(1000)])
        channels = np.repeat(1, len(times))
        filters = np.repeat('V', len(times))
        ras = float(request.GET.get('ra')) + np.random.normal(0, 0.001, size=len(times))
        decs = float(request.GET.get('dec')) + np.random.normal(0, 0.001, size=len(times))

        mags = np.random.normal(0, 0.03, size=len(times)) + 10.0 + 1.0*np.sin(2*np.pi*np.array([(_-time0).total_seconds() for _ in times])/3600/24/3/np.e)
        magerrs = np.repeat(0.03, len(times))

        flags = np.repeat(0, len(times))
        fwhms = np.random.normal(2.0, size=len(times))
        color_terms = np.repeat(0.0, len(times))

        stds = np.random.normal(0.8, 0.05, size=len(times))
        nstars = np.repeat(1000, len(times))

        zp_stds = np.random.normal(0.1, 0.02, size=len(times))
        concentrations = np.random.normal(0.5, 0.05, size=len(times))

    mjds = Time(times).mjd if len(times) else []

    cols = np.array([{'B':'blue', 'V':'green', 'R':'red', 'I':'orange', 'z':'magenta'}.get(_, 'black') for _ in filters])

    ra = float(request.GET.get('ra'))
    dec = float(request.GET.get('dec'))
    sr = float(request.GET.get('sr', 0.01))
    name = request.GET.get('name')

    if name in ['sexadecimal', 'degrees']:
        name = None

    if request.GET.get('nofiltering'):
        filtering = False
    else:
        filtering = True
    bv_forced = request.GET.get('bv_forced', None)

    # Quality cuts
    idx0 = np.ones_like(mags, dtype=bool)
    if filtering and len(mags):
        idx0 = quality_cuts(flags, stds, fwhms)

    if bv_forced:
        bv = float(bv_forced)
    else:
        bv = get_bv(mags[idx0], color_terms[idx0])
    mags = filter_lc(mags, color_terms, bv)

    # Optionally average the measurements clustered in time (the survey takes
    # several consecutive exposures per channel before repointing). Averaging
    # is applied to the points surviving the quality cuts above.
    averaging = bool(request.GET.get('average'))
    try:
        average_window = float(request.GET.get('average_window') or AVERAGE_WINDOW)
    except ValueError:
        average_window = AVERAGE_WINDOW

    average_mode = request.GET.get('average_mode') or AVERAGE_MODE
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

    context = {}

    context['ra'] = ra
    context['dec'] = dec
    context['sr'] = sr
    context['filtering'] = filtering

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

            lcs.append({'filter': fn, 'color': cols[idx][0], 'bv': bv,
                        'times': times_idx, 'mjds': list(mjds[idx]), 'xi': list(xi[idx]), 'eta': list(eta[idx]),
                        'mags': list(mags[idx]), 'magerrs': list(magerrs[idx]), 'flags': list(flags[idx]),
                        'fwhms': list(fwhms[idx]), 'channels': list(channels[idx]), 'color_terms': list(color_terms[idx]),
                        'stds': list(stds[idx]), 'nstars': list(nstars[idx]),
                        'zp_stds': list(zp_stds[idx]), 'concentrations': list(concentrations[idx]),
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
