#!/usr/bin/env python3

import os, re, sys

import numpy as np

from astropy.table import Table
from io import StringIO

from favor2 import Favor2


# Columns of the favor2 `photometry` schema we populate via COPY
COPY_COLUMNS = [
    'time',
    'channel',
    'ra',
    'dec',
    'mag',
    'magerr',
    'x',
    'y',
    'fwhm',
    'flags',
    'color_term',
    'color_term2',
    'color_term3',
    'std',
    'nstars',
]


def touch(filename):
    with open(filename, 'a'):
        pass

    os.utime(filename, None)


def validate_table_name(table):
    if not re.match(r'^[A-Za-z_][A-Za-z0-9_]*$', table):
        raise ValueError('Invalid table name: %s' % table)

    return table


def load_objects(filename):
    if not os.path.getsize(filename):
        # Empty file is a placeholder for an unsuccessfully processed frame
        return None

    return Table.read(filename, format='parquet')


def get_meta(obj, name, default=None):
    value = obj.meta.get(name, default)

    if np.ma.is_masked(value):
        return default

    return value


def color_terms(value, n=3):
    # Expand a (possibly scalar or short) color-term polynomial into exactly n
    # coefficients c1..cn, padding missing higher orders with None
    if value is None:
        return [None] * n

    value = [float(_) for _ in np.atleast_1d(value)]

    return (value + [None] * n)[:n]


def copy_value(value):
    if value is None or np.ma.is_masked(value):
        return r'\N'

    if isinstance(value, np.generic):
        value = value.item()

    return str(value)


def append_object_rows(buf, obj, time, channel):
    # Per-frame scalars, identical for every row
    ct1, ct2, ct3 = color_terms(get_meta(obj, 'color_term'), 3)
    std = get_meta(obj, 'std')
    nstars = get_meta(obj, 'nstars')

    for i in range(len(obj['ra'])):
        values = [
            time,
            channel,
            obj['ra'][i],
            obj['dec'][i],
            obj['mag_calib_color'][i],
            obj['mag_calib_color_err'][i],
            obj['x'][i],
            obj['y'][i],
            obj['fwhm'][i],
            int(obj['flags'][i]),
            ct1,
            ct2,
            ct3,
            std,
            nstars,
        ]
        print(*[copy_value(_) for _ in values], sep='\t', file=buf)


def flush(cur, conn, buf, table, filenames):
    buf.seek(0)
    cur.copy_from(buf, table, sep='\t', null=r'\N', columns=COPY_COLUMNS, size=65535000)

    print('committing...')
    conn.commit()

    for fn in filenames:
        if not os.path.exists(fn + '.upload'):
            touch(fn + '.upload')


if __name__ == '__main__':
    from argparse import ArgumentParser

    parser = ArgumentParser(description='Upload extracted photometry parquet files into the database')
    parser.add_argument('files', nargs='*', help='Parquet files to upload')
    parser.add_argument('-d', '--db', default='favor2', help='Database name')
    parser.add_argument('-H', '--host', dest='dbhost', help='Database host')
    parser.add_argument('-t', '--table', default='photometry_staging', help='Database table')
    parser.add_argument('-c', '--chunk', type=int, default=500, help='Commit chunk size')
    parser.add_argument('-r', '--replace', action='store_true',
                        help='Re-upload files even if their .upload marker exists')
    parser.add_argument('-i', '--ignore', action='store_true', help='Ignore upload status file')
    parser.add_argument('-v', '--verbose', action='store_true', help='Verbose')

    args = parser.parse_args()

    table = validate_table_name(args.table)

    print('Uploading to table', table)

    favor2 = Favor2(dbname=args.db, dbhost=args.dbhost)
    favor2.conn.autocommit = False
    cur = favor2.conn.cursor()

    N = 0

    s = StringIO()
    filenames = []

    for i, filename in enumerate(args.files):
        if not args.replace and not args.ignore and os.path.exists(filename + '.upload'):
            # print('Skipping', filename, 'as upload file exists')
            continue

        obj = load_objects(filename)

        if obj is None:
            if not args.replace:
                touch(filename + '.upload')
            continue

        image_filename = get_meta(obj, 'filename')

        if image_filename is None:
            print('Skipping', filename, 'as source image filename is absent from metadata', file=sys.stderr)
            continue

        # Look up the registered image to validate it and get authoritative time/channel
        res = favor2.query('SELECT time, channel FROM images WHERE filename=%s',
                           (image_filename,), table=False, simplify=False)

        if not res:
            print('Skipping', filename, 'as image is absent from DB:', image_filename, file=sys.stderr)
            continue

        time, channel = res[0]['time'], res[0]['channel']

        if args.verbose:
            print(image_filename, time, channel)

        if len(args.files) > 1:
            print(i, '/', len(args.files), filename, len(obj['ra']))
            sys.stdout.flush()

        append_object_rows(s, obj, time, channel)
        filenames.append(filename)

        N += 1

        if N % args.chunk == 0:
            flush(cur, favor2.conn, s, table, filenames)
            s = StringIO()
            filenames = []

    if filenames:
        flush(cur, favor2.conn, s, table, filenames)

    print(N, '/', len(args.files), 'files uploaded')
