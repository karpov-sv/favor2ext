#!/usr/bin/env python3

import sys
from argparse import ArgumentParser

from stdpipe.resolve import resolve
from favor2 import Favor2

if __name__ == '__main__':
    parser = ArgumentParser(description='Search images in the database')

    # 'Object in the field' search
    parser.add_argument('-o', '--object', help='Object name, to be visible on all frames')

    # 'Frame center in the cone' search
    parser.add_argument('--ra', type=float, help='Center RA')
    parser.add_argument('--dec', type=float, help='Center Dec')
    parser.add_argument('--sr', type=float, help='Search radius, degrees')

    # Refinement
    parser.add_argument('-c', '--channel', type=int, help='Channel')
    parser.add_argument('-s', '--shutter', type=int, help='Shutter (0=Rolling, 1=Global)')
    parser.add_argument('-t', '--type', help='Image type')
    parser.add_argument('-f', '--filter', help='Filter')

    parser.add_argument('-n', '--night', help='Night of observations')
    parser.add_argument('--night1', help='First night of observations')
    parser.add_argument('--night2', help='Last night of observations')

    parser.add_argument('--latest', action='store_true', help='Show latest images first')
    parser.add_argument('--limit', type=int, help='Maximum number of results to return')

    # Connection
    parser.add_argument('-d', '--db', default='favor2', help='Database name')
    parser.add_argument('-H', '--host', dest='dbhost', help='Database host')

    args = parser.parse_args()

    wheres, wargs = [], []

    if args.object:
        target = resolve(args.object)
        if target is not None:
            print('Object resolved to:', args.object, 'at', target.ra.deg, target.dec.deg, file=sys.stderr)
            wheres += ['q3c_radial_query(ra, dec, %s, %s, radius)', 'q3c_poly_query(%s, %s, footprint10)']
            wargs += [target.ra.deg, target.dec.deg, target.ra.deg, target.dec.deg]
        else:
            print("Can't resolve:", args.object, file=sys.stderr)
            sys.exit(1)

    elif args.ra is not None and args.dec is not None and args.sr is not None:
        print('Searching for images with centers within', args.sr, 'deg around', args.ra, args.dec, file=sys.stderr)
        wheres += ['q3c_radial_query(ra, dec, %s, %s, %s)']
        wargs += [args.ra, args.dec, args.sr]

    if args.channel is not None:
        wheres += ['channel=%s']
        wargs += [args.channel]

    if args.shutter is not None:
        wheres += ['shutter=%s']
        wargs += [args.shutter]

    if args.type is not None:
        wheres += ['type=%s']
        wargs += [args.type]

    if args.filter is not None:
        wheres += ['filter=%s']
        wargs += [args.filter]

    if args.night is not None:
        wheres += ['night=%s']
        wargs += [args.night]

    if args.night1 is not None:
        wheres += ['night>=%s']
        wargs += [args.night1]

    if args.night2 is not None:
        wheres += ['night<=%s']
        wargs += [args.night2]

    favor2 = Favor2(dbname=args.db, dbhost=args.dbhost)

    where_clause = ('WHERE ' + ' AND '.join(wheres)) if wheres else ''
    order = 'DESC' if args.latest else 'ASC'
    limit_clause = f'LIMIT {args.limit}' if args.limit else ''
    res = favor2.query(f'SELECT filename FROM images {where_clause} ORDER BY time {order} {limit_clause}', wargs)

    if res is None:
        print('0 images found', file=sys.stderr)
        sys.exit(0)

    print(len(res), 'images found', file=sys.stderr)
    for r in res:
        print(r['filename'].decode() if isinstance(r['filename'], bytes) else r['filename'])
