#!/usr/bin/env python3

import numpy as np
import os, glob, sys, traceback
from argparse import ArgumentParser
from multiprocessing import Pool
from functools import partial

from astropy.wcs import WCS
from astropy.io import fits
from stdpipe.astrometry import spherical_distance

import warnings
from astropy.wcs import FITSFixedWarning
warnings.simplefilter('ignore', FITSFixedWarning)

from favor2 import Favor2, get_night, parse_time


def process_file(filename, night=None, favor2=None, replace=False, verbose=False):
    if favor2 is None:
        favor2 = Favor2()

    header = fits.getheader(filename, -1)

    if night is None:
        time = parse_time(header['TIME'])
        night = get_night(time)

    if verbose:
        print(night, header['TYPE'])

    # Skip old master calibrations
    if header['TYPE'] in ['bgflat', 'superflat', 'flat']:
        return None

    image = fits.getdata(filename, -1).astype(np.float64)
    width, height = header['NAXIS1'], header['NAXIS2']

    if header['TYPE'] not in ['flat', 'masterflat', 'dark', 'masterdark']:
        image -= header.get('BASELINE', 100.0)

    # Clean up the header
    for key in ['HISTORY', 'COMMENT', '']:
        header.remove(key, remove_all=True, ignore_missing=True)
    for key in [k for k in header.keys() if k and k[0] == '_']:
        header.remove(key, remove_all=True, ignore_missing=True)

    type = header.get('TYPE', 'unknown')
    filter = header.get('FILTER', 'unknown')

    if filter == 'Custom' or 'Pol' in filter:
        print('Broken filter in', filename)
        return None

    if type not in ['dark', 'masterdark', 'flat', 'skyflat', 'superflat', 'masterflat']:
        wcs = WCS(header) if header.get('CTYPE1') else None
        if not wcs or not wcs.sip:
            print('No WCS information in', filename)
            return None

        h, w = image.shape
        ra,  dec  = wcs.all_pix2world([0, w, 0.5*w], [0, h, 0.5*h], 0)
        ra1, dec1 = wcs.all_pix2world([w, 0],         [0, h],        0)

        radius  = 0.5 * spherical_distance(ra[0],  dec[0],  ra[1],  dec[1])
        radius1 = 0.5 * spherical_distance(ra1[0], dec1[0], ra1[1], dec1[1])

        if radius < 7.25 or radius > 7.45 or abs(1.0 - radius / radius1) > 0.1:
            print('Broken WCS information in', filename)
            return None

        ra0, dec0 = ra[2], dec[2]

        corners_ra,  corners_dec  = wcs.all_pix2world([0, 0, w, w], [0, h, h, 0], 0)
        corners_ra1, corners_dec1 = wcs.all_pix2world([10, 10, w-10, w-10], [10, h-10, h-10, 10], 0)

        def make_polygon(ras, decs):
            return '(' + ','.join(f'({r},{d})' for r, d in zip(ras, decs)) + ')'

        footprint   = make_polygon(corners_ra,  corners_dec)
        footprint10 = make_polygon(corners_ra1, corners_dec1)
    else:
        ra0, dec0, radius = None, None, None
        footprint, footprint10 = None, None

    time     = parse_time(header['TIME'])
    exposure = header.get('EXPOSURE')
    shutter  = header.get('SHUTTER')
    channel  = header.get('CHANNEL ID')
    pos0     = header.get('MIRROR_POS0')
    pos1     = header.get('MIRROR_POS1')
    mean     = float(np.mean(image))
    keywords = dict(header)

    if replace:
        favor2.query('DELETE FROM images WHERE filename=%s', (filename,))

    favor2.query(
        'INSERT INTO images (filename,night,time,channel,type,filter,exposure,shutter,pos0,pos1,ra,dec,radius,width,height,mean,footprint,footprint10,keywords)'
        ' VALUES (%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s)'
        ' ON CONFLICT (filename) DO NOTHING',
        (filename, night, time, channel, type, filter, exposure, shutter, pos0, pos1,
         ra0, dec0, radius, width, height, mean, footprint, footprint10, keywords)
    )

    return {'filename': filename, 'night': night, 'time': time, 'channel': channel,
            'type': type, 'filter': filter, 'shutter': shutter,
            'ra0': ra0, 'dec0': dec0, 'radius': radius,
            'exposure': exposure, 'width': width, 'height': height,
            'mean': mean, 'keywords': keywords}


def process_dir(dir, dbname='favor2', dbhost=None, replace=False):
    favor2 = Favor2(dbname=dbname, dbhost=dbhost)
    favor2.conn.autocommit = False

    night = os.path.basename(dir)
    print(night, '/', dir)

    files = sorted(glob.glob(os.path.join(dir, '20*.fits')))

    res = favor2.query('SELECT filename FROM images WHERE night=%s', (night,), table=False, simplify=False)
    existing = {row['filename'] for row in res} if res else set()

    for j, filename in enumerate(files):
        if filename in existing:
            continue
        try:
            process_file(filename, night=night, favor2=favor2, replace=replace, verbose=True)
            sys.stdout.write(f'\r  {j} / {len(files)} - {filename}')
            sys.stdout.flush()
        except KeyboardInterrupt:
            raise
        except:
            print(f'\nException while processing {filename}')
            traceback.print_exc()

        # Commit periodically so that large directories stay resumable and do not
        # hold a single long-lived transaction
        if j and j % 50 == 0:
            favor2.conn.commit()

    favor2.conn.commit()
    if files:
        print()


if __name__ == '__main__':
    parser = ArgumentParser(description='Register FITS images into the database')
    parser.add_argument('paths', nargs='*', help='Files or directories to process')
    parser.add_argument('-n', '--nthreads', type=int, default=1, help='Number of threads')
    parser.add_argument('-H', '--host', dest='dbhost', help='Database host')
    parser.add_argument('-d', '--db', default='favor2', help='Database name')
    parser.add_argument('-f', '--files', dest='process_files', action='store_true',
                        help='Process files instead of directories')
    parser.add_argument('-r', '--replace', action='store_true',
                        help='Replace already existing records in database')

    args = parser.parse_args()

    paths = args.paths or sorted(glob.glob('AVG/*'))

    if args.process_files:
        favor2 = Favor2(dbname=args.db, dbhost=args.dbhost)
        for i, filename in enumerate(paths):
            try:
                print(i, '/', len(paths), filename)
                process_file(filename, favor2=favor2, replace=args.replace, verbose=True)
            except KeyboardInterrupt:
                raise
            except:
                print('Exception while processing', filename)
                traceback.print_exc()
    else:
        fn = partial(process_dir, dbname=args.db, dbhost=args.dbhost, replace=args.replace)
        if args.nthreads > 1:
            with Pool(args.nthreads) as pool:
                pool.map(fn, paths, 1)
        else:
            for dirname in paths:
                fn(dirname)
