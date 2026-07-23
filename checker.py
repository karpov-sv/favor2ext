#!/usr/bin/env python3

import os, sys

from argparse import ArgumentParser

# Fast pre-filter for the processing pipeline: reads a stream of raw FITS
# filenames (from search.py or `find AVG/ -name '*.survey.fits'`) and prints only
# those that do NOT yet have a corresponding photometry .parquet file, so that
# only unprocessed frames are fed to extract_photometry_forced.py.
#
# The photometry path is derived from the filename alone, without opening the
# frame, mirroring how extract_photometry_forced.py names its output:
#     <photodir>/<night>/<basename>.parquet
# where <night> is the parent directory of the raw frame (the AVG/<night>/...
# layout uses the same get_night() convention as the extraction) and <basename>
# is the frame filename without its .fits extension.

if __name__ == '__main__':
    parser = ArgumentParser(description='Keep only FITS frames without extracted photometry')
    parser.add_argument('-p', '--photodir', default='photometry_forced',
                        help='Base dir where photometry .parquet files are stored')
    parser.add_argument('-r', '--replace', action='store_true',
                        help='Keep all frames, even already processed ones')

    args = parser.parse_args()

    for filename in sys.stdin:
        filename = filename.strip()

        if not filename:
            continue

        parts = filename.split('/')

        if len(parts) < 2:
            # No parent directory to use as the night - pass it through so it is
            # still processed rather than silently dropped
            print(filename)
            continue

        night = parts[-2]
        basename = os.path.splitext(parts[-1])[0]

        photoname = os.path.join(args.photodir, night, basename + '.parquet')

        if args.replace or not os.path.exists(photoname):
            print(filename)
