#!/usr/bin/env python3
"""
Sky coverage maps of the Mini-MegaTORTORA archive.

Every frame with a footprint (the four corners of the image in RA/Dec, stored
as a polygon in the `images` table) is rasterised onto a HEALPix grid, and each
pixel counts the number of frames covering it. The maps are drawn in Mollweide
projection with a logarithmic color scale and saved as PNG (and, optionally, as
a JPEG for the web front page), along with the raw HEALPix maps as FITS.

Footprints whose corners agree to `--round` degrees are rasterised once and
added with their multiplicity; as survey pointings repeat a fixed grid, this
makes the ~3 million frames of the archive tractable in a few minutes.

    ./sky_coverage.py -H 147.231.11.123                    # all filters, all frame types
    ./sky_coverage.py -H 147.231.11.123 -t survey --per-filter
    ./sky_coverage.py -H 147.231.11.123 --web archive/static/survey_coverage.jpg
"""

import argparse
import os
import re
import time

import numpy as np
import healpy as hp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from favor2 import Favor2

# Frame types that never carry a meaningful sky footprint
CALIBRATION_TYPES = ['dark', 'masterdark', 'flat', 'masterflat', 'skyflat', 'bias']


def parse_polygon(text):
    """'((ra1,dec1),(ra2,dec2),...)' -> (N, 2) array of degrees."""
    return np.array(re.findall(r'\(([-\d.eE+]+),([-\d.eE+]+)\)', text), dtype=float)


def fetch(favor2, args):
    """Stream (filter, footprint) rows and collapse near-identical footprints per filter.

    Returns {filter: {key: [poly, count]}} and the (first, last) night of the selection.
    """
    wheres = ['footprint IS NOT NULL']
    params = []

    if args.type:
        wheres.append('type = ANY(%s)')
        params.append(list(args.type))
    else:
        wheres.append('NOT (type = ANY(%s))')
        params.append(CALIBRATION_TYPES)
    if args.filters:
        wheres.append('filter = ANY(%s)')
        params.append(list(args.filters))
    if args.channel:
        wheres.append('channel = ANY(%s)')
        params.append(list(args.channel))
    if args.night1:
        wheres.append('night >= %s')
        params.append(args.night1)
    if args.night2:
        wheres.append('night <= %s')
        params.append(args.night2)

    where = ' AND '.join(wheres)

    # Server-side cursor, so that millions of rows are never held in memory at once
    cur = favor2.conn.cursor(name='sky_coverage', withhold=True)
    cur.itersize = 100000
    cur.execute(f'SELECT filter, footprint::text FROM images WHERE {where}', params)

    byfilter = {}
    nrows, nbad = 0, 0
    for filt, text in cur:
        nrows += 1
        poly = parse_polygon(text)
        if len(poly) < 3 or not np.all(np.isfinite(poly)):
            nbad += 1
            continue
        # RA wraps around: rounding is applied to the raw values, which is fine as a
        # given pointing always gets the same representation
        key = tuple(np.round(poly.ravel() / args.round).astype(np.int64))
        d = byfilter.setdefault(filt or 'unknown', {})
        if key in d:
            d[key][1] += 1
        else:
            d[key] = [poly, 1]
    cur.close()

    nights = favor2.query(f'SELECT min(night) AS night1, max(night) AS night2 FROM images WHERE {where}',
                          params, simplify=False)
    nights = (nights['night1'][0], nights['night2'][0]) if nights is not None and len(nights) else (None, None)

    return byfilter, nrows, nbad, nights


def rasterise(polys, weights, nside):
    """Sum of `weights` over the HEALPix pixels covered by each polygon."""
    hmap = np.zeros(hp.nside2npix(nside), dtype=np.float64)
    nbad = 0

    for poly, w in zip(polys, weights):
        vec = hp.ang2vec(poly[:, 0], poly[:, 1], lonlat=True)
        try:
            # inclusive=True so that frames smaller than a pixel still count
            ipix = hp.query_polygon(nside, vec, inclusive=True)
        except (ValueError, RuntimeError):
            # Degenerate or non-convex footprint (broken WCS)
            nbad += 1
            continue
        hmap[ipix] += w

    return hmap, nbad


def plot(hmap, title, filename, args, figsize=(14, 8), dpi=None):
    m = hmap.copy()
    m[m == 0] = hp.UNSEEN

    vmax = max(1, hmap.max())
    coord = None if args.coord == 'C' else ['C', args.coord]

    fig = plt.figure(figsize=figsize)
    hp.projview(
        m, coord=coord, graticule=True, graticule_labels=True,
        projection_type=args.projection, flip='astro',
        cmap=args.cmap, norm=LogNorm(vmin=1, vmax=vmax), cbar=True,
        unit='Number of images', title=title,
        badcolor='white', fig=fig.number,
    )
    plt.savefig(filename, dpi=dpi or args.dpi, bbox_inches='tight')
    plt.close('all')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--nside', type=int, default=128,
                        help='HEALPix resolution, power of 2 (128 -> 0.46 deg pixels, 256 -> 0.23 deg)')
    parser.add_argument('-t', '--type', nargs='+',
                        help='Frame types to map (default: all but calibrations)')
    parser.add_argument('-f', '--filters', nargs='+', help='Filters to map (default: all)')
    parser.add_argument('-c', '--channel', type=int, nargs='+', help='Channels to map (default: all)')
    parser.add_argument('--night1', help='First night, YYYY_MM_DD')
    parser.add_argument('--night2', help='Last night, YYYY_MM_DD')
    parser.add_argument('--per-filter', action='store_true',
                        help='Also make a separate map for every filter')
    parser.add_argument('--min-images', type=int, default=100,
                        help='Skip filters with fewer images than this in per-filter maps')
    parser.add_argument('--round', type=float, default=0.1,
                        help='Footprints whose corners agree to this many degrees are merged')
    parser.add_argument('--coord', default='C', choices=['C', 'G', 'E'],
                        help='Coordinate system of the plot: equatorial, galactic, ecliptic')
    parser.add_argument('--projection', default='mollweide',
                        choices=['mollweide', 'hammer', 'aitoff', 'lambert', 'cart'])
    parser.add_argument('--cmap', default='viridis')
    parser.add_argument('--dpi', type=int, default=150)
    parser.add_argument('--outdir', default='sky_coverage')
    parser.add_argument('--web', metavar='FILE',
                        help='Also write the combined map, sized for the web front page, '
                             'to this file (e.g. archive/static/survey_coverage.jpg)')

    parser.add_argument('-d', '--db', default='favor2', help='Database name')
    parser.add_argument('-H', '--host', dest='dbhost', help='Database host')
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    t0 = time.time()
    favor2 = Favor2(dbname=args.db, dbhost=args.dbhost, readonly=True)
    byfilter, nrows, nbad, (night1, night2) = fetch(favor2, args)
    favor2.release()
    ndistinct = sum(len(_) for _ in byfilter.values())
    print(f'{nrows} footprints ({nbad} unparseable) fetched in {time.time() - t0:.1f} s, '
          f'{ndistinct} distinct pointings after rounding to {args.round} deg')

    if not ndistinct:
        print('Nothing to map')
        return

    nside = args.nside
    pixarea = hp.nside2pixarea(nside, degrees=True)
    total = np.zeros(hp.nside2npix(nside))
    nights = f'{night1} - {night2}' if night1 else ''

    for filt in sorted(byfilter, key=lambda f: -sum(_[1] for _ in byfilter[f].values())):
        polys, weights = zip(*byfilter[filt].values())
        nimages = sum(weights)

        t0 = time.time()
        hmap, nbad = rasterise(polys, weights, nside)
        total += hmap

        area = np.sum(hmap > 0) * pixarea
        print(f'{filt}: {nimages} images, {len(polys)} distinct pointings, {nbad} bad footprints, '
              f'{area:.0f} sq.deg covered, max depth {hmap.max():.0f}, {time.time() - t0:.1f} s')

        if args.per_filter:
            if nimages < args.min_images:
                print(f'{filt}: fewer than {args.min_images} images, no map')
                continue
            safe = re.sub(r'[^\w.+-]', '_', filt)
            hp.write_map(os.path.join(args.outdir, f'coverage_{safe}.fits'), hmap,
                         coord='C', column_names=['NIMAGES'], overwrite=True, dtype=np.float64)
            plot(hmap, f'Mini-MegaTORTORA coverage, filter {filt}: {nimages} images, '
                 f'{area:.0f} deg$^2$, {nights}',
                 os.path.join(args.outdir, f'coverage_{safe}.png'), args)

    area = np.sum(total > 0) * pixarea
    nimages = sum(sum(_[1] for _ in d.values()) for d in byfilter.values())
    title = f'Survey coverage of Mini-MegaTORTORA: {nights}'

    hp.write_map(os.path.join(args.outdir, 'coverage_all.fits'), total,
                 coord='C', column_names=['NIMAGES'], overwrite=True, dtype=np.float64)
    plot(total, f'{title}, {nimages} images, {area:.0f} deg$^2$',
         os.path.join(args.outdir, 'coverage_all.png'), args)

    if args.web:
        # ~1000 px wide, like the old front-page picture
        plot(total, title, args.web, args, figsize=(14, 7), dpi=120)
        print(f'Web map written to {args.web}')

    print(f'{nimages} images, {area:.0f} sq.deg covered, max depth {total.max():.0f}')
    print(f'Results in {args.outdir}/')


if __name__ == '__main__':
    main()
