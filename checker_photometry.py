#!/usr/bin/env python3

import os, sys

from argparse import ArgumentParser

# Fast pre-filter for the upload step: reads a stream of photometry .parquet
# filenames and prints only those that have NOT been uploaded yet, so that they
# are not uploaded to the database twice.
#
# upload_photometry.py touches a <filename>.upload marker next to every parquet
# file it successfully commits (or that it deems empty/placeholder). A frame is
# considered already uploaded when that marker exists.

if __name__ == '__main__':
    parser = ArgumentParser(description='Keep only photometry files not yet uploaded')
    parser.add_argument('-r', '--replace', action='store_true',
                        help='Keep all files, even already uploaded ones')

    args = parser.parse_args()

    for filename in sys.stdin:
        filename = filename.strip()

        if not filename:
            continue

        if not os.path.exists(filename):
            continue

        if args.replace or not os.path.exists(filename + '.upload'):
            print(filename)
