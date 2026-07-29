import numpy as np

from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from astropy.coordinates import EarthLocation
import astropy.units as u

import tempfile, datetime, posixpath, re

from stdpipe.astrometry import spherical_distance
from stdpipe.db import DB
from decouple import config


def get_time_from_string(filename):
    m = re.match(r"^(\d\d)\.(\d\d)\.(\d\d\d\d) (\d\d):(\d\d):(\d\d).(\d\d\d)", filename)
    if m:
        t = [int(m.group(i)) for i in range(1, 8)]
        return datetime.datetime(t[2], t[1], t[0], t[3], t[4], t[5], t[6] * 1000)
    return None


def get_time_from_filename(filename):
    filename = posixpath.split(filename)[-1]
    m = re.match(r"^(\d\d\d\d)(\d\d)(\d\d)(\d\d)(\d\d)(\d\d)(\d\d\d)", filename)
    if m:
        t = [int(m.group(i)) for i in range(1, 8)]
        return datetime.datetime(t[0], t[1], t[2], t[3], t[4], t[5], t[6] * 1000)
    return None


def get_time_from_night(night, end=False):
    delta = datetime.timedelta(days=1 if end else 0)
    for tmpl in [r"^(\d\d\d\d)_(\d\d)_(\d\d)", r"^(\d\d\d\d)(\d\d)(\d\d)", r"^(\d\d\d\d)-(\d\d)-(\d\d)"]:
        m = re.match(tmpl, night)
        if m:
            t = [int(m.group(i)) for i in range(1, 4)]
            return datetime.datetime(t[0], t[1], t[2]) + delta


def parse_time(string):
    return datetime.datetime.strptime(string, '%d.%m.%Y %H:%M:%S.%f')


def get_night(t):
    et = t - datetime.timedelta(hours=12)
    return "%04d_%02d_%02d" % (et.year, et.month, et.day)


def fix_remote_path(filename, channel_id=0):
    return filename


def split_path(filename):
    paths = []
    while posixpath.basename(filename):
        paths.append(posixpath.basename(filename))
        filename = posixpath.dirname(filename)
    paths.reverse()
    return paths


class Favor2(DB):
    def __init__(self, base='.', latitude=43.649861, longitude=41.4314722, elevation=2030, dbhost=None, dbname=None, **kwargs):
        DB.__init__(self,
                    dbhost=dbhost or config('FAVOR2_DBHOST'),
                    dbname=dbname or config('FAVOR2_DBNAME', default='favor2'),
                    **kwargs)

        self.base = base
        self.location = EarthLocation(lat=latitude * u.deg, lon=longitude * u.deg, height=elevation * u.m)

        # Cache of recent get_stars() cone searches, keyed by query parameters.
        # Frames reach the pipeline in time order, so the channels arrive
        # round-robin and every channel keeps its pointing over many consecutive
        # frames. A single slot is therefore always evicted by the other channels
        # before it can be reused and never hits at all; the cache has to hold at
        # least one cone per channel to be of any use. Each cached catalogue is
        # tens of MB and there is one key per catalogue (positions and
        # calibration), which bounds the footprint at a few hundred MB.
        self._stars_cache = {}
        self._stars_cache_size = 16
        self._stars_cache_margin = 0.02  # query this much wider, so nearby pointings hit

        # Cache of find_image() lookups, keyed by the query itself and valid only
        # over the time interval the answer does not change in (see find_image).
        # The entries are tiny (a filename and two timestamps).
        self._image_cache = {}
        self._image_cache_size = 256

    def tempdir(self, prefix='favor2'):
        return tempfile.mkdtemp(prefix=prefix)

    def get_night(self, t):
        return get_night(t)

    def find_image(self, type='survey', time=None, channel=None, shutter=None, filter=None,
                   pos0=None, pos1=None, header=None, before=True, ignore_pos=False, verbose=False):
        if channel is None and header is not None:
            channel = header.get('CHANNEL ID', 0)

        if shutter is None and header is not None:
            shutter = header.get('SHUTTER', 0)

        if type in ['masterflat'] and not ignore_pos:
            if pos0 is None and header is not None:
                pos0 = header.get('MIRROR_POS0', 0)
            if pos1 is None and header is not None:
                pos1 = header.get('MIRROR_POS1', 0)

        if type not in ['dark', 'masterdark']:
            if filter is None and header is not None:
                filter = header.get('FILTER', 'Clear')

        if time is None and header is not None:
            time = header['TIME']

        if isinstance(time, str):
            time = parse_time(time)

        conditions, args = [], []

        if type is not None:
            conditions.append('type=%s')
            args.append(type)
        if channel is not None:
            conditions.append('channel=%s')
            args.append(channel)
        if shutter is not None:
            conditions.append('shutter=%s')
            args.append(shutter)
        if filter is not None:
            conditions.append('filter=%s')
            args.append(filter)
        if pos0 is not None:
            conditions.append('pos0=%s')
            args.append(pos0)
        if pos1 is not None:
            conditions.append('pos1=%s')
            args.append(pos1)

        # Master darks and flats change rarely, but every frame looks both of them
        # up, so the queries are pure overhead once the answer is known. The most
        # recent image at or before `time` stays the answer until the next image of
        # the same kind appears, so the result is cached together with that validity
        # interval and reused only while `time` falls inside it. Keying on the night
        # instead would be wrong: most master flats are timestamped in the middle of
        # the night they belong to, so frames of a single night legitimately resolve
        # to two different flats. Only the `before` search is cached - the answer to
        # the `after` one changes with every earlier time.
        cache_key = (tuple(conditions), tuple(args)) if before and time is not None else None

        if cache_key is not None and cache_key in self._image_cache:
            filename, valid_from, valid_until = self._image_cache[cache_key]
            if ((valid_from is None or time >= valid_from)
                    and (valid_until is None or time < valid_until)):
                return filename

        res = None

        if before:
            res = self.query(
                'SELECT filename, time FROM images WHERE ' + ' AND '.join(conditions + ['time <= %s']) + ' ORDER BY time DESC LIMIT 1;',
                args + [time], table=False, verbose=verbose)

        if not res:
            # Nothing before `time`, so fall back to the earliest image after it.
            # That one stays the answer for every earlier time as well, as an image
            # before an earlier time would have been before `time` too.
            res = self.query(
                'SELECT filename, time FROM images WHERE ' + ' AND '.join(conditions + ['time > %s']) + ' ORDER BY time ASC LIMIT 1;',
                args + [time], table=False, verbose=verbose)

            if not res:
                return None

            self._cache_image(cache_key, res['filename'], None, res['time'])

            return res['filename']

        # The lookup keeps returning this image until the next one of the same kind
        next_time = self.query(
            'SELECT time FROM images WHERE ' + ' AND '.join(conditions + ['time > %s']) + ' ORDER BY time ASC LIMIT 1;',
            args + [time], table=False, verbose=verbose)

        self._cache_image(cache_key, res['filename'], res['time'], next_time if next_time else None)

        return res['filename']

    def _cache_image(self, key, filename, valid_from, valid_until):
        if key is None:
            return

        if len(self._image_cache) >= self._image_cache_size:
            # Plain FIFO eviction - the cache only has to survive a batch of frames
            del self._image_cache[next(iter(self._image_cache))]

        self._image_cache[key] = (filename, valid_from, valid_until)

    def get_stars(self, ra0=0, dec0=0, sr0=0, limit=10000, catalog='pickles', extra=[], extrafields=None, verbose=False):
        """Query a local star catalog from the database and return an astropy Table
        with standardised B, V, R, I magnitude columns appended.

        Results are cached, so that processing many frames of the same pointing
        does not repeat an identical cone search. The cone is queried with a small
        margin and the cached result is reused only when it fully contains the
        requested cone, which is then filtered out of it - so the returned set is
        exactly the same as an uncached query would give, and stars near a frame
        edge can never be silently dropped."""

        cache_key = (catalog, repr(extra), repr(extrafields), limit)

        def within(cat, ra, dec, sr):
            """Rows of `cat` inside the requested cone."""
            if cat is None or not len(cat):
                return cat
            d = spherical_distance(np.asarray(cat['ra'], dtype=float),
                                   np.asarray(cat['dec'], dtype=float), ra, dec)
            return cat[d <= sr]

        for c_ra, c_dec, c_sr, c_cat in self._stars_cache.get(cache_key, []):
            # reuse only if the cached cone fully contains the requested one
            if spherical_distance(ra0, dec0, c_ra, c_dec) + sr0 <= c_sr:
                return within(c_cat, ra0, dec0, sr0)

        # Query slightly wider than asked, so that the next frame of the same
        # pointing is contained in this one and hits the cache
        sr_query = sr0 * (1 + self._stars_cache_margin)

        extra_str = ''
        if isinstance(extra, list) and extra:
            extra_str = ' AND ' + ' AND '.join(extra)
        elif isinstance(extra, str) and extra:
            extra_str = ' AND ' + extra

        substr = ''
        if catalog == 'tycho2':
            substr = '0.76*bt+0.24*vt as b, 1.09*vt-0.09*bt as v, 0 as r'

        if extrafields:
            substr = (substr + ',' if substr else '') + extrafields

        select = 'SELECT *' + (', ' + substr if substr else '') + ' FROM ' + catalog
        query = select + ' WHERE q3c_radial_query(ra, dec, %s, %s, %s)' + extra_str + ' LIMIT %s;'

        cat = self.query(query, (ra0, dec0, sr_query, limit), verbose=verbose)

        if cat is None or len(cat) == 0:
            return cat

        if catalog == 'pickles':
            bt = cat['bt'].data.astype(float)
            vt = cat['vt'].data.astype(float)
            bt_vt = bt - vt

            Cb = [-0.0245864, -0.06181789, -0.18266344, 0.0063554]
            Cv = [-0.02894483, 0.05962909, -0.22627449, 0.10120628]
            Cr = [0.01460373, -0.70958196, 0.10229897, 0.02253856]

            B = bt + np.polyval(Cb[::-1], bt_vt)
            V = vt + np.polyval(Cv[::-1], bt_vt)
            R = vt + np.polyval(Cr[::-1], bt_vt)
            I = vt - 0.090 * bt_vt - 1.6069 * (cat['j'].data - cat['k'].data) + 0.0503
            err = np.hypot(cat['ebt'].data, cat['evt'].data)

            cat['B'] = B
            cat['V'] = V
            cat['R'] = R
            cat['I'] = I
            cat['Berr'] = err
            cat['Verr'] = err
            cat['Rerr'] = err
            cat['Ierr'] = err

        elif catalog == 'apass':
            g = cat['g'].data + 0.060 * (cat['g'].data - cat['r'].data - 0.53)
            r = cat['r'].data + 0.035 * (cat['r'].data - cat['i'].data - 0.21)
            i = cat['i'].data + 0.041 * (cat['r'].data - cat['i'].data - 0.21)

            cat['B'] = cat['b'].data
            cat['V'] = cat['v'].data
            cat['R'] = cat['r'].data - 0.257 * (r - i) - 0.152
            cat['I'] = cat['v'].data - 0.671 * (g - i) - 0.359
            cat['Berr'] = cat['berr'].data
            cat['Verr'] = cat['verr'].data
            cat['Rerr'] = cat['rerr'].data
            cat['Ierr'] = cat['ierr'].data

        elif catalog == 'atlas':
            g = cat['g'].data
            r = cat['r'].data
            i = cat['i'].data
            gr = g - r

            cat['B'] = g + 0.199 + 0.540 * gr + 0.016 * gr**2
            cat['V'] = g - 0.020 - 0.498 * gr - 0.008 * gr**2
            cat['R'] = r - 0.163 - 0.086 * gr - 0.061 * gr**2
            cat['I'] = i - 0.387 - 0.123 * gr - 0.034 * gr**2
            cat['Berr'] = cat['dg'].data
            cat['Verr'] = cat['dg'].data
            cat['Rerr'] = cat['dr'].data
            cat['Ierr'] = cat['di'].data

        elif catalog == 'gaia':
            g = cat['g'].data.astype(float)
            bp_rp = cat['bp'].data - cat['rp'].data

            # Gaia DR2 magnitude correction
            gcorr = g.copy()
            gcorr[(g > 2) & (g < 6)] = (-0.047344 + 1.16405 * g[(g > 2) & (g < 6)]
                                         - 0.046799 * g[(g > 2) & (g < 6)]**2
                                         + 0.0035015 * g[(g > 2) & (g < 6)]**3)
            gcorr[(g > 6) & (g < 16)] = g[(g > 6) & (g < 16)] - 0.0032 * (g[(g > 6) & (g < 16)] - 6)
            gcorr[g > 16] = g[g > 16] - 0.032
            g = gcorr

            Cstar = cat['bp_rp_excess'].data - np.polyval([-0.00445024, 0.0570293, -0.02810592, 1.20477819], bp_rp)

            pB, pCB = [-0.05927724559795761, 0.4224326324292696, 0.626219707920836, -0.011211539139725953], [876.4047401692277, 5.114021693079334, -2.7332873314449326, 0]
            pV, pCV = [0.0017624722901609662, 0.15671377090187089, 0.03123927839356175, 0.041448557506784556], [98.03049528983964, 20.582521666713028, 0.8690079603974803, 0]
            pR, pCR = [0.02045449129406191, 0.054005149296716175, -0.3135475489352255, 0.020545083667168156], [347.42190542330945, 39.42482430363565, 0.8626828845232541, 0]
            pI, pCI = [0.005092289380850884, 0.07027022935721515, -0.7025553064161775, -0.02747532184796779], [79.4028706486939, 9.176899238787003, -0.7826315256072135, 0]

            err = np.sqrt(3) * cat['dg'].data

            cat['B'] = g + np.polyval(pB, bp_rp) + np.polyval(pCB, Cstar)
            cat['V'] = g + np.polyval(pV, bp_rp) + np.polyval(pCV, Cstar)
            cat['R'] = g + np.polyval(pR, bp_rp) + np.polyval(pCR, Cstar)
            cat['I'] = g + np.polyval(pI, bp_rp) + np.polyval(pCI, Cstar)
            cat['Berr'] = err
            cat['Verr'] = err
            cat['Rerr'] = err
            cat['Ierr'] = err

        elif catalog == 'gaiaedr3':
            g = cat['g'].data.astype(float)
            bp_rp = cat['bp'].data - cat['rp'].data
            bp_rp_excess = cat['bp_rp_excess'].data

            pB, pCB = [-1.10797403e-01, 5.05107200e-01, 6.08461421e-01, -2.29323596e-03], -7.10179154
            pV, pCV = [-0.00815956, 0.18593159, 0.02125959, 0.01791784], 0.25652809
            pR, pCR = [0.02395484, 0.05862712, -0.32681951, 0.0100306], 2.00476047
            pI, pCI = [-5.58513407e-04, 9.78202588e-02, -7.53451026e-01, -1.12096873e-02], -1.22532996

            err = np.sqrt(3) * cat['dg'].data

            cat['B'] = g + np.polyval(pB, bp_rp) + pCB * bp_rp_excess
            cat['V'] = g + np.polyval(pV, bp_rp) + pCV * bp_rp_excess
            cat['R'] = g + np.polyval(pR, bp_rp) + pCR * bp_rp_excess
            cat['I'] = g + np.polyval(pI, bp_rp) + pCI * bp_rp_excess
            cat['Berr'] = err
            cat['Verr'] = err
            cat['Rerr'] = err
            cat['Ierr'] = err

        elif catalog == 'gaiadr3syn':
            for _ in ['u', 'b', 'v', 'r', 'i']:
                cat.rename_column(_, _.upper())
                cat.rename_column(_+'err', _.upper()+'err')

        # A truncated query is not a faithful cone, so do not cache it
        if len(cat) < limit:
            entries = self._stars_cache.setdefault(cache_key, [])
            entries.append((ra0, dec0, sr_query, cat))
            del entries[:-self._stars_cache_size]

        return within(cat, ra0, dec0, sr0)
