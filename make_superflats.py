#!/usr/bin/env python3

import numpy as np
import os, glob, random, traceback
from argparse import ArgumentParser
from multiprocessing import Pool
from functools import partial

from astropy.io import fits

import sep_x as sep

from favor2 import Favor2, parse_time
from favor2.calibrate import calibrate


def process_cfg(cfg, dbname=None, dbhost=None, replace=False):
    print(f"Processing channel {cfg['channel']} / shutter {cfg['shutter']} / "
          f"pos {cfg['pos0']} {cfg['pos1']} / filter {cfg['filter']} / "
          f"{cfg['night1']} - {cfg['night2']}: {cfg['count']} frames")

    favor2 = Favor2(dbname=dbname, dbhost=dbhost)

    res = favor2.query(
        "SELECT time,night,filename FROM images"
        " WHERE channel=%s AND shutter=%s AND pos0=%s AND pos1=%s AND filter=%s"
        " AND (type='survey' OR type='widefield')"
        " AND night>=%s AND night<=%s ORDER BY time",
        (cfg['channel'], cfg['shutter'], cfg['pos0'], cfg['pos1'],
         cfg['filter'], cfg['night1'], cfg['night2']),
        table=False, simplify=False)

    if not res:
        print('No frames found, skipping')
        return

    night0 = res[0]['night']

    header0 = fits.getheader(res[0]['filename'], -1)
    header0['TYPE']   = 'masterflat'
    header0['NFRAMES'] = cfg['count']
    header0['NIGHT1']  = cfg['night1']
    header0['NIGHT2']  = cfg['night2']

    darkname = favor2.find_image(time=res[0]['time'], type='masterdark',
                                 shutter=cfg['shutter'], channel=cfg['channel'])
    if not darkname:
        print('No masterdark found, skipping')
        return
    dark = fits.getdata(darkname, -1)

    basename = (f"calibrations/masterflats/superflat_channel_{cfg['channel']}"
                f"_shutter_{cfg['shutter']}_pos_{cfg['pos0']}_{cfg['pos1']}"
                f"_{cfg['filter']}_{night0}.fits")

    if os.path.exists(basename) and not replace:
        print('Skipping', basename)
        return

    random.shuffle(res)

    images = []
    coadd, counts = None, None

    for i, r in enumerate(res):
        try:
            image, header = fits.getdata(r['filename'], -1), fits.getheader(r['filename'], -1)
            image, header = calibrate(image, header, dark=dark)
        except KeyboardInterrupt:
            raise
        except:
            print('Error processing', r['filename'])
            traceback.print_exc()
            continue

        bg = sep.Background(image)
        mask = image > bg.back() + 2.0 * bg.rms()
        image[mask] = np.nan
        image /= np.nanmedian(image)
        images.append(image)

        if len(images) == 5:
            flat = np.nanmedian(images, axis=0)
            flat /= np.nanmedian(flat)
            idx = np.isfinite(flat)
            images = []

            if coadd is None:
                coadd  = np.zeros_like(image)
                counts = np.zeros_like(image, dtype=int)

            coadd[idx]  += flat[idx]
            counts[idx] += 1

            print(i, '/', len(res), basename)

    if coadd is None:
        print('No usable frames, skipping')
        return

    # Build masterflat and interpolate gaps
    idx = counts > 5
    masterflat = np.full_like(coadd, np.nan)
    masterflat[idx] = coadd[idx] / counts[idx]

    idx |= masterflat < 0.1
    bg = sep.Background(masterflat, mask=~idx)
    masterflat[~idx] = bg.back()[~idx]

    os.makedirs(os.path.dirname(basename), exist_ok=True)
    fits.writeto(basename, masterflat, header0, overwrite=True)
    print(basename)


if __name__ == '__main__':
    parser = ArgumentParser(description='Create master superflats from survey frames')
    parser.add_argument('-d', '--db', default='favor2', help='Database name')
    parser.add_argument('-H', '--host', dest='dbhost', help='Database host')
    parser.add_argument('-n', '--nthreads', type=int, default=0, help='Number of threads')
    parser.add_argument('-r', '--replace', action='store_true', help='Replace existing files')

    args = parser.parse_args()

    favor2 = Favor2(dbname=args.db, dbhost=args.dbhost)

    cfgs0 = favor2.query(
        "SELECT * FROM ("
        "  SELECT channel,shutter,pos0,pos1,filter,count(*) FROM images"
        "  WHERE (type='survey' OR type='widefield') AND filter='Clear' AND night>'2021_11_20'"
        "  GROUP BY channel,shutter,pos0,pos1,filter ORDER BY channel,shutter,pos0,pos1"
        ") t WHERE count>100 ORDER BY count",
        table=False, simplify=False)

    cfgs = []

    for cfg in cfgs0:
        res0 = favor2.query(
            "SELECT night,count(*) FROM images"
            " WHERE channel=%s AND shutter=%s AND pos0=%s AND pos1=%s AND filter=%s"
            " AND (type='survey' OR type='widefield') AND night>'2021_11_20'"
            " GROUP BY night ORDER BY night",
            (cfg['channel'], cfg['shutter'], cfg['pos0'], cfg['pos1'], cfg['filter']),
            table=False, simplify=False)

        night1, night2, N = None, None, 0
        is_first = True

        for r0 in res0:
            if night1 is None:
                night1 = r0['night']
            night2 = r0['night']
            N += r0['count']

            if N > 3000:
                cfgs.append({**cfg, 'night1': night1, 'night2': night2, 'count': N})
                night1, night2, N = None, None, 0
                is_first = False

        if is_first and night1 is not None:
            cfgs.append({**cfg, 'night1': night1, 'night2': night2, 'count': N})

    print(len(cfgs), 'configurations loaded')

    fn = partial(process_cfg, dbname=args.db, dbhost=args.dbhost, replace=args.replace)

    if args.nthreads > 1:
        with Pool(args.nthreads) as pool:
            pool.map(fn, cfgs, 1)
    else:
        for cfg in cfgs:
            fn(cfg)
