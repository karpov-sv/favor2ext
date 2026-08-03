#!/usr/bin/env python3

import os, re, sys, math

import numpy as np
import pyarrow as pa
import pyarrow.csv as pacsv

from astropy.table import Table
from io import BytesIO

import traceback

from favor2 import Favor2


# Columns of the favor2 `photometry_new` schema we populate via COPY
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
    'cat',
    'color_term',
    'crowding',
    'flux_radius',
    'concentration',
    'centroid_offset',
    'std',
    'zp_std',
    'nstars',
    'final_frac',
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

    try:
        obj = Table.read(filename, format='parquet')
    except KeyboardInterrupt:
        raise
    except:
        print('Exception while reading', filename)
        traceback.print_exc()
        return None

    return obj


def get_meta(obj, name, default=None):
    value = obj.meta.get(name, default)

    if np.ma.is_masked(value):
        return default

    return value


def color_term(value):
    # The color term is now a single (linear) coefficient; accept a scalar or a
    # 1-element array and return the first coefficient
    if value is None:
        return None

    value = np.atleast_1d(value)

    return float(value[0]) if len(value) else None


def copy_scalar(value, n):
    """Per-frame scalar broadcast to a column of `n` identical values."""
    if value is None or np.ma.is_masked(value):
        return pa.nulls(n, pa.float64())

    if isinstance(value, np.generic):
        value = value.item()

    # Store non-finite floats (NaN/Inf) as NULL rather than writing 'nan'/'inf'
    if isinstance(value, float) and not math.isfinite(value):
        return pa.nulls(n, pa.float64())

    return pa.array(np.full(n, value))


def copy_column(values):
    """Per-object column, with masked and non-finite entries turned into NULLs."""
    mask = np.ma.getmaskarray(values) if np.ma.isMaskedArray(values) else None
    data = np.ma.getdata(np.asanyarray(values))

    if np.issubdtype(data.dtype, np.floating):
        bad = ~np.isfinite(data)
        mask = bad if mask is None else (mask | bad)

    return pa.array(data, mask=mask)


def append_object_rows(buf, obj, time, channel):
    # The rows are formatted column-wise through Arrow: a per-cell Python loop
    # here used to dominate the runtime, taking ~30x longer than reading the
    # parquet file it came from
    n = len(obj['ra'])

    arrays = [
        copy_scalar(time, n),
        copy_scalar(channel, n),
        copy_column(obj['ra']),
        copy_column(obj['dec']),
        copy_column(obj['mag_calib']),
        copy_column(obj['mag_calib_err']),
        copy_column(obj['x']),
        copy_column(obj['y']),
        copy_column(obj['fwhm']),
        copy_column(obj['flags']),
        copy_column(obj['cat']),
        copy_scalar(color_term(get_meta(obj, 'color_term')), n),
        copy_column(obj['crowding']),
        copy_column(obj['flux_radius']),
        copy_column(obj['concentration']),
        copy_column(obj['centroid_offset']),
        copy_scalar(get_meta(obj, 'std'), n),
        copy_scalar(get_meta(obj, 'zp_std'), n),
        copy_scalar(get_meta(obj, 'nstars'), n),
        copy_scalar(get_meta(obj, 'final_frac'), n),
    ]

    sink = pa.BufferOutputStream()
    pacsv.write_csv(
        pa.Table.from_arrays(arrays, names=COPY_COLUMNS), sink,
        pacsv.WriteOptions(include_header=False, delimiter='\t', quoting_style='none')
    )

    buf.write(sink.getvalue())


def flush(cur, conn, buf, table, filenames):
    buf.seek(0)
    # Arrow writes NULLs as empty fields - none of the columns of the target
    # table (all numeric except the `time` timestamp) may hold an empty string,
    # so an empty field is unambiguously a NULL
    cur.copy_from(buf, table, sep='\t', null='', columns=COPY_COLUMNS, size=65535000)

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
    parser.add_argument('-c', '--chunk', type=int, default=100, help='Commit chunk size')
    parser.add_argument('-r', '--replace', action='store_true',
                        help='Re-upload files even if their .upload marker exists')
    parser.add_argument('-i', '--ignore', action='store_true', help='Ignore upload status file')
    parser.add_argument('-v', '--verbose', action='store_true', help='Verbose')

    args = parser.parse_args()

    table = validate_table_name(args.table)

    print('Uploading to table', table)

    favor2 = Favor2(dbname=args.db, dbhost=args.dbhost)

    # The upload commits once per chunk, and every such commit otherwise waits for
    # the WAL to reach the disk. Committing asynchronously removes that wait; the
    # database stays consistent either way, a server crash may only lose the
    # transactions of the last fraction of a second. The run ends with one
    # synchronous commit (see below), which flushes everything before it, so a run
    # that finishes is fully durable.
    favor2.conn.cursor().execute('SET synchronous_commit = off')

    favor2.conn.autocommit = False
    cur = favor2.conn.cursor()

    N = 0

    s = BytesIO()
    filenames = []

    for i, filename in enumerate(args.files):
        if not os.path.exists(filename):
            continue

        if not args.replace and not args.ignore and os.path.exists(filename + '.upload'):
            # print('Skipping', filename, 'as upload file exists')
            continue

        obj = load_objects(filename)

        if obj is None:
            if not args.replace:
                touch(filename + '.upload')
            continue

        # Time and channel come from the frame header and are stored in the parquet
        # metadata during extraction - no need to query the database for every file
        time = get_meta(obj, 'time')
        channel = get_meta(obj, 'channel')

        if time is None or channel is None:
            print('Skipping', filename, 'as time/channel metadata is absent', file=sys.stderr)
            continue

        if args.verbose:
            print(get_meta(obj, 'filename'), time, channel)

        if len(args.files) > 1:
            print(i, '/', len(args.files), filename, len(obj['ra']))
            sys.stdout.flush()

        append_object_rows(s, obj, time, channel)
        filenames.append(filename)

        N += 1

        if N % args.chunk == 0:
            flush(cur, favor2.conn, s, table, filenames)
            s = BytesIO()
            filenames = []

    if filenames:
        flush(cur, favor2.conn, s, table, filenames)

    # A synchronous commit flushes the WAL up to its own position, so this single
    # one at the end makes every asynchronous commit of the run durable too - the
    # `.upload` markers left behind can then be trusted
    cur.execute('SET synchronous_commit = on')
    favor2.conn.commit()

    print(N, '/', len(args.files), 'files uploaded')
