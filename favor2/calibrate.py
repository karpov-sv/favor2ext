#!/usr/bin/env python3

import numpy as np
from astropy.io import fits


class Calibrator:
    def __init__(self, shutter=0, channel=None):
        self.channel = channel if channel else self.get_channel_id()
        self.shutter = shutter
        self.header = None
        self.load_calibrations()

    @staticmethod
    def get_channel_id():
        import socket, re
        m = re.match(r'^mmt(\d+)', socket.gethostname())
        return int(m.group(1)) if m else 0

    def load_calibrations(self):
        base = f'calibrations/shutter_{self.shutter}_channel_{self.channel}'
        self.bias   = self._load(base + '_bias.fits')
        self.mask   = self._load(base + '_mask.fits')
        self.thresh = self._load(base + '_thresh.fits')
        self.scale1 = [self._load(base + f'_scale1_{i}.fits') for i in range(5)]
        self.scale2 = [self._load(base + f'_scale2_{i}.fits') for i in range(5)]

    def _load(self, filename):
        if self.header is None:
            self.header = fits.getheader(filename, -1)
        return fits.getdata(filename, -1).astype(np.float64)

    @staticmethod
    def _polyval(coeffs, x):
        """Evaluate a polynomial with per-pixel 2D coefficients using Horner's method."""
        result = coeffs[0].copy()
        for c in coeffs[1:]:
            result = result * x + c
        return result

    def calibrate(self, image, header=None, mask_nans=False, mask_negative=True):
        saturation = self.header['SATURATE']
        bias0 = self.header['BIAS0']

        if header and header.get('SIMPLEPREAMP', 2) == 1:  # 11-bit mode, GLOBAL shutter
            saturation = 1500

        v = image.astype(np.double) - bias0
        idx0 = v <= 0.1
        v[idx0] = 0.1

        lv = np.log10(v)

        v1 = self._polyval(self.scale1, lv)
        idx = v1 > 0
        v1[idx] = v[idx] / v1[idx]
        if mask_negative:
            v1[v1 <= 0] = saturation

        v2 = self._polyval(self.scale2, lv)
        idx = v2 > 0
        v2[idx] = v[idx] / v2[idx]
        if mask_negative:
            v2[v2 <= 0] = saturation

        result = v1
        result[v > self.thresh] = v2[v > self.thresh]

        result -= self.bias
        result[~np.isfinite(result)] = saturation

        if mask_negative:
            result[idx0] = saturation

        result[self.mask > (0 if mask_nans else 1)] = saturation
        result[result > saturation] = saturation

        if header is not None:
            header = header.copy()
            header['SATURATE'] = saturation
            return result, header

        return result


_calibrators = {}
_calibrated_darks = {}


def calibrate(image, header=None, channel=None, shutter=None, dark=None, calibrator=None, dark_key=None):
    """Calibrate an image, optionally subtracting a dark frame.

    `dark_key` (typically the master dark filename) enables caching of the
    calibrated dark, which is otherwise re-derived through the full per-pixel
    non-linearity polynomial on every frame even though it does not change.
    """
    if channel is None:
        channel = header['CHANNEL ID']
    if shutter is None:
        shutter = header['SHUTTER']

    key = f'{channel}_{shutter}'

    if calibrator is None:
        if key in _calibrators:
            calibrator = _calibrators[key]
        else:
            calibrator = Calibrator(shutter=shutter, channel=channel)

    if header and header.get('SERIAL') in ['SCC-01798']:
        # Temporarily disable 2nd channel with 10th channel camera
        calibrator = None

    if calibrator:
        _calibrators.setdefault(key, calibrator)

        if header is not None:
            image, header = calibrator.calibrate(image, header)
        else:
            image = calibrator.calibrate(image)

        if dark is not None:
            if dark_key is not None:
                cache_key = (key, dark_key)
                if cache_key not in _calibrated_darks:
                    _calibrated_darks[cache_key] = calibrator.calibrate(dark)
                image -= _calibrated_darks[cache_key]
            else:
                image -= calibrator.calibrate(dark)
    else:
        if dark is not None:
            image -= dark

    return (image, header) if header is not None else image
