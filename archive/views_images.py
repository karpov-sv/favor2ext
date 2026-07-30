from django.http import HttpResponse, FileResponse, JsonResponse
from django.template.response import TemplateResponse
from django.shortcuts import redirect
from django.views.decorators.cache import cache_page
from django.views.decorators.csrf import csrf_protect

from django.db.models import Count

import os, sys, posixpath, io
from matplotlib.backends.backend_agg import FigureCanvasAgg as FigureCanvas
from matplotlib.figure import Figure
from matplotlib.axes import Axes
from matplotlib.patches import Circle
from matplotlib import colormaps
import numpy as np
import cv2

from astropy.visualization import simple_norm, ImageNormalize
from astropy.visualization.stretch import HistEqStretch

import warnings
warnings.simplefilter(action='ignore', category=FutureWarning)

from skimage.transform import rescale
from io import BytesIO

from astropy.io import fits
from astropy.wcs import WCS

from django.contrib.auth.decorators import permission_required

from .models import Images
from . import settings
from .image_data import find_calibration_image, load_raw, load_calibrated

# Favor2ext modules
from favor2 import calibrate
from favor2 import utils
from favor2 import Favor2, parse_time, get_night

def get_images(request):
    images = Images.objects.all()

    night = request.GET.get('night')
    if night and night != 'all':
        images = images.filter(night=night)

    night1 = request.GET.get('night1')
    if night1:
        images = images.filter(night__gte=night1)

    night2 = request.GET.get('night2')
    if night2:
        images = images.filter(night__lte=night2)

    shutter = request.GET.get('shutter')
    if shutter and shutter != 'all':
        images = images.filter(shutter=shutter)

    channel = request.GET.get('channel')
    if channel and channel != 'all':
        images = images.filter(channel=channel)

    fname = request.GET.get('filter')
    if fname and fname != 'all':
        images = images.filter(filter=fname)

    tname = request.GET.get('type')
    if tname and tname != 'all':
        images = images.filter(type=tname)

    exposure = request.GET.get('exposure')
    if exposure and exposure != 'all':
        images = images.filter(exposure=exposure)

    filename = request.GET.get('filename')
    if filename:
        if '%' in filename:
            # Extended syntax
            images = images.extra(where=["filename like %s"], params=(filename,))
        else:
            images = images.filter(filename__contains=filename)

    return images

@permission_required('auth.can_view_images', raise_exception=True)
def images_list(request):
    context = {}

    images = get_images(request)

    if request.GET.get('ra') and request.GET.get('dec'):
        ra = float(request.GET.get('ra'))
        dec = float(request.GET.get('dec'))
        context['ra'] = ra
        context['dec'] = dec

        sr = float(request.GET.get('sr', 0))
        if sr:
            # Images with centers within given search radius
            images = images.extra(where=["q3c_radial_query(ra, dec, %s, %s, %s)"], params=(ra, dec, sr))
            context['sr'] = sr
        else:
            # Images covering given point
            images = images.extra(where=["q3c_radial_query(ra, dec, %s, %s, radius)"], params=(ra, dec))
            images = images.extra(where=["q3c_poly_query(%s, %s, footprint10)"], params=(ra, dec))

    # Possible values for fields
    types = images.distinct('type').values('type')
    context['types'] = types

    shutters = images.distinct('shutter').values('shutter')
    context['shutters'] = shutters

    channels = images.distinct('channel').values('channel')
    context['channels'] = channels

    filters = images.distinct('filter').values('filter')
    context['filters'] = filters

    sort = request.GET.get('sort')
    if sort:
        images = images.order_by(*(sort.split(',')))
    else:
        images = images.order_by('-time')

    context['images'] = images

    if images.count() == 1:
        return redirect('image_details', id=images.first().id)

    return TemplateResponse(request, 'images.html', context=context)

@permission_required('auth.can_view_images', raise_exception=True)
def images_cutouts(request):
    context = {}

    images = get_images(request)

    ra = float(request.GET.get('ra', 0))
    dec = float(request.GET.get('dec', 0))
    sr = float(request.GET.get('sr', 0.1))
    maxdist = float(request.GET.get('maxdist', 0.0))
    context['ra'] = ra
    context['dec'] = dec
    context['sr'] = sr
    context['maxdist'] = maxdist

    # Images containing given point
    images = images.extra(where=["q3c_radial_query(ra, dec, %s, %s, radius)"], params=(ra, dec))
    images = images.extra(select={'dist': "q3c_dist(ra, dec, %s, %s)"}, select_params=(ra,dec))
    images = images.extra(where=["q3c_poly_query(%s, %s, footprint10)"], params=(ra, dec))

    if maxdist > 0:
        images = images.extra(where=["q3c_dist(ra, dec, %s, %s) < %s"], params=(ra, dec, maxdist))

    # Possible values for fields
    shutters = images.distinct('shutter').values('shutter')
    context['shutters'] = shutters

    channels = images.distinct('channel').values('channel')
    context['channels'] = channels

    filters = images.distinct('filter').values('filter')
    context['filters'] = filters

    sort = request.GET.get('sort')
    if sort:
        images = images.order_by(*(sort.split(',')))
    else:
        images = images.order_by('-time')

    context['images'] = images

    # Cutout previews are the point of this page, so no preview toggle here
    context['cutouts'] = True

    return TemplateResponse(request, 'images_cutouts.html', context=context)

@permission_required('auth.can_view_images', raise_exception=True)
def image_by_time(request):
    """Resolve a photometric measurement back to the frame it was made on.

    The photometry carries no image identifier, but the pair of the exposure
    time and the channel identifies a frame uniquely."""
    time = request.GET.get('time')
    channel = request.GET.get('channel')

    if not time or not channel:
        return JsonResponse({'error': 'time and channel are required'}, status=400)

    image = Images.objects.filter(time=time, channel=channel).first()

    if image is None:
        return JsonResponse({'error': 'No image found for this measurement'}, status=404)

    return JsonResponse({
        'id': image.id,
        'night': image.night,
        'channel': image.channel,
        'type': image.type,
        'filter': image.filter,
        'exposure': image.exposure,
        'time': image.time.isoformat() if image.time else None,
    })


@permission_required('auth.can_view_images', raise_exception=True)
def image_details(request, id=0):
    context = {}

    image = Images.objects.get(id=id)
    context['image'] = image

    # The position to mark on the frame, if the page was reached with one, e.g.
    # from the list of cutouts. Without it the control is not offered at all.
    if request.GET.get('ra') and request.GET.get('dec'):
        context['ra'] = request.GET.get('ra')
        context['dec'] = request.GET.get('dec')

    # Calibrations
    if image.type not in ['masterdark', 'masterflat', 'dark']:
        context['dark'] = find_calibration_image(image, 'masterdark')
        context['flat'] = find_calibration_image(image, 'masterflat')

    try:
        # Try to read original FITS keywords with comments
        filename = posixpath.join(settings.BASE_DIR, image.filename)
        header = fits.getheader(filename, -1)

        ignored_keywords = ['COMMENT', 'SIMPLE', 'BZERO', 'BSCALE', 'EXTEND', 'HISTORY']
        keywords = [{'key':k, 'value':repr(header[k]), 'comment':header.comments[k]} for k in header.keys() if k not in ignored_keywords]

        context['keywords'] = keywords
    except:
        pass

    return TemplateResponse(request, 'image.html', context=context)

def image_response(data, qq=[2.5, 99.75], stretch='linear', cmap='Blues_r', quality=75, mark=None):
    """Render a 2D array to a JPEG HttpResponse using a fast OpenCV path.

    `mark`, if given, is an (x, y, radius) circle drawn over the result in the
    pixel coordinates of `data` itself, so the caller is the one to worry about
    any cropping or scaling it applied beforehand."""
    finite = data[np.isfinite(data)]
    limits = np.percentile(finite, qq) if finite.size else np.array([0.0, 1.0])

    if limits[1] <= limits[0]:
        limits[1] = limits[0] + 1.0

    if stretch == 'histeq':
        norm = ImageNormalize(stretch=HistEqStretch(data), vmin=limits[0], vmax=limits[1])
    elif stretch != 'linear':
        norm = simple_norm(data, stretch, vmin=limits[0], vmax=limits[1], power=2)
    else:
        norm = None

    if norm is None:
        data = (data - limits[0]) / (limits[1] - limits[0])
    else:
        data = norm(data)

    data = np.clip(np.nan_to_num(np.asarray(data, dtype=np.double)), 0.0, 1.0)

    data = (255 * colormaps[cmap](data)).astype(np.uint8) # RGBA

    # OpenCV expects BGRA, and our data origin is at the bottom
    data = cv2.cvtColor(data, cv2.COLOR_RGBA2BGRA)

    # Drawn before the flip below, which then carries the circle along with the
    # pixels it marks
    if mark is not None:
        x, y, radius = mark

        if np.all(np.isfinite([x, y, radius])) and radius > 0:
            # Keyed on the width, which is exactly the size the caller asked for:
            # the height depends on the shape of the data and wobbles by a pixel
            # or two between the frames, which is enough to flip the rounding and
            # to make the same circle look different from one cutout to the next.
            # Never thinner than two pixels, as JPEG renders a hairline of pure
            # color poorly - the chroma is subsampled and it washes out.
            thickness = max(2, int(round(data.shape[1]/256)))

            # OpenCV takes the geometry as fixed-point integers with `shift`
            # fractional bits, which is how the circle keeps the sub-pixel
            # position it is given instead of snapping to the pixel grid
            shift = 4
            f = 1 << shift

            cv2.circle(
                data, (int(round(x*f)), int(round(y*f))), int(round(radius*f)),
                (0, 0, 255, 255),  # BGRA, i.e. red
                thickness=thickness,
                lineType=cv2.LINE_AA,
                shift=shift,
            )

    data = cv2.flip(data, 0)

    success, buf = cv2.imencode('.jpg', data, [cv2.IMWRITE_JPEG_QUALITY, int(quality)])
    if not success:
        return HttpResponse(status=500)

    return HttpResponse(buf.tobytes(), content_type='image/jpeg')


# Frame pixels the position mark shrinks to at the deepest zoom, where the
# pixels of the frame are the ones of the screen - roughly a stellar profile
MARK_RADIUS_ZOOMED = 6


@permission_required('auth.can_view_images', raise_exception=True)
@cache_page(3600)
def image_preview(request, id=0, size=0):
    image = Images.objects.get(id=id)

    if 'size' in request.GET:
        size = int(request.GET.get('size', 0))

    # Cached raw / calibrated pixel data (independent of display options below)
    if 'raw' in request.GET:
        data, header = load_raw(image)
    else:
        dark_image, flat_image = None, None
        if image.type not in ['masterdark', 'masterflat', 'dark', 'zero']:
            dark_image = find_calibration_image(image, 'masterdark')
            if dark_image is not None and image.type not in ['masterflat', 'flat']:
                flat_image = find_calibration_image(image, 'masterflat')
        data, header = load_calibrated(image, dark_image, flat_image)

    show_grid = bool(int(request.GET.get('grid', 0)))
    zoom = int(request.GET.get('zoom', 1))

    stretch = request.GET.get('stretch', 'linear')
    qq = [float(request.GET.get('qmin', 2.5)), float(request.GET.get('qmax', 99.75))]
    cmap = request.GET.get('cmap', 'Blues_r')
    quality = int(request.GET.get('quality', 75))

    # Optional circle marking a sky position, e.g. the one the frame was looked
    # up for. As with the cutouts, the radius is in the pixels of the frame, and
    # the position is followed through the zooming and the scaling below.
    mark = None
    try:
        mark_x, mark_y = WCS(header).all_world2pix(
            float(request.GET['mark_ra']), float(request.GET['mark_dec']), 0
        )
        mark = [float(mark_x), float(mark_y), float(request.GET.get('mark_radius', 0))]
    except (KeyError, TypeError, ValueError):
        pass

    # The radius is the one for the unzoomed view, where the whole frame is
    # squeezed into the width of the page and a star is barely a pixel across.
    # Zooming in, the circle shrinks towards the size of a star itself, so that
    # it keeps pointing at the object instead of swallowing it.
    if mark is not None and zoom > 1:
        mark[2] = max(MARK_RADIUS_ZOOMED, mark[2]/np.sqrt(zoom))

    # Zoom / pan window centred on the (dx, dy) offset
    height, width = data.shape
    if zoom > 1:
        x0 = width/2 + float(request.GET.get('dx', 0)) * width/4
        y0 = height/2 + float(request.GET.get('dy', 0)) * height/4

        half_width = 0.5 * width / zoom
        half_height = 0.5 * height / zoom

        xlim = [int(x0 - half_width), int(x0 + half_width)]
        ylim = [int(y0 - half_height), int(y0 + half_height)]
    else:
        xlim = [0, width - 1]
        ylim = [0, height - 1]

    if not show_grid:
        # Fast OpenCV-based rendering
        if zoom > 1:
            target_width = xlim[1] - xlim[0]
            target_height = ylim[1] - ylim[0]

            padded = np.zeros((target_height, target_width), dtype=np.double)

            src_x1, src_y1 = max(0, xlim[0]), max(0, ylim[0])
            src_x2, src_y2 = min(width, xlim[1]), min(height, ylim[1])

            if src_x2 > src_x1 and src_y2 > src_y1:
                dst_x1, dst_y1 = src_x1 - xlim[0], src_y1 - ylim[0]
                padded += np.nanmedian(data[src_y1:src_y2, src_x1:src_x2])
                padded[dst_y1:dst_y1 + (src_y2 - src_y1), dst_x1:dst_x1 + (src_x2 - src_x1)] = data[src_y1:src_y2, src_x1:src_x2]

            data = padded

            if mark is not None:
                mark = [mark[0] - xlim[0], mark[1] - ylim[0], mark[2]]

        if size:
            scale = size/data.shape[1]

            data = cv2.resize(data, [int(size), int(size * data.shape[0]/data.shape[1])], interpolation=cv2.INTER_AREA)

            # Resizing maps the centre of an input pixel to (x + 0.5)*scale - 0.5,
            # so leaving the half pixel out would shift the circle off its star
            if mark is not None:
                mark = [(mark[0] + 0.5)*scale - 0.5, (mark[1] + 0.5)*scale - 0.5, mark[2]*scale]

        return image_response(data, stretch=stretch, qq=qq, cmap=cmap, quality=quality, mark=mark)

    # Grid / axes rendering via stdpipe
    from stdpipe import plots

    figsize = [width, height]
    if size and figsize[0] != size:
        figsize[1] = size*figsize[1]/figsize[0]
        figsize[0] = size

    fig = Figure(dpi=72, figsize=(figsize[0]/72, figsize[1]/72))
    dx = 40/figsize[0]
    dy = 20/figsize[1]
    ax = Axes(fig, [dx, dy, 0.99 - 2*dx, 0.99 - dy])
    ax.grid(color='white', alpha=0.3)
    fig.add_axes(ax)

    plots.imshow(
        data, ax=ax, mask=None,
        show_axis=True, show_colorbar=True,
        origin='lower', interpolation='nearest',
        cmap=cmap, stretch=stretch, qq=qq,
        r0=float(request.GET.get('r0', 0)),
        max_plot_size=1024, xlim=xlim, ylim=ylim, fast=True,
    )

    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)

    # Here the axes are in the pixels of the frame, so the mark needs no adjusting
    if mark is not None and mark[2] > 0:
        ax.add_patch(Circle(mark[:2], mark[2], edgecolor='red', facecolor='none'))

    buf = io.BytesIO()
    fig.savefig(buf, format='jpeg', pil_kwargs={'quality': quality})

    return HttpResponse(buf.getvalue(), content_type='image/jpeg')

@permission_required('auth.can_view_images', raise_exception=True)
def image_download(request, id, raw=True):
    image = Images.objects.get(id=id)

    filename = image.filename
    filename = posixpath.join(settings.BASE_DIR, filename)

    if raw or image.type in ['masterdark', 'masterflat', 'dcurrent', 'bias']:
        response = FileResponse(open(filename, 'rb'), content_type='application/octet-stream')
        response['Content-Disposition'] = 'attachment; filename='+os.path.split(filename)[-1]
        response['Content-Length'] = os.path.getsize(filename)
        return response
    else:
        data = fits.getdata(filename, -1).astype(np.double)
        header = fits.getheader(filename, -1)

        if image.type not in ['masterdark', 'masterflat']:
            dark = None

            if image.type not in ['dark']:
                cdark = find_calibration_image(image, 'masterdark')
                if cdark is not None:
                    dark = fits.getdata(cdark.filename, -1)

            if dark is not None:
                data,header = calibrate.calibrate(data, header, dark=dark) # Subtract dark and linearize

                if image.type not in ['skyflat']:
                    cflat = find_calibration_image(image, 'masterflat')
                    if cflat is not None:
                        flat = fits.getdata(cflat.filename, -1)
                        idx = flat > 0.5
                        data[idx] *= np.median(flat[idx])/flat[idx]

        s = BytesIO()
        fits.writeto(s, data, header)

        response = HttpResponse(s.getvalue(), content_type='application/octet-stream')
        response['Content-Disposition'] = 'attachment; filename=' + os.path.split(filename)[-1] + '.processed.fits'
        response['Content-Length'] = len(s.getvalue())
        return response

@permission_required('auth.can_view_images', raise_exception=True)
@cache_page(3600)
def images_nights(request):
    # nights = Images.objects.order_by('-night').values('night').annotate(count=Count('night'))
    nights = Images.objects.values('night').annotate(count=Count('id')).order_by('-night')

    # site = request.GET.get('site')
    # if site and site != 'all':
    #     nights = nights.filter(site=site)

    context = {'nights':nights}

    # sites = Images.objects.distinct('site').values('site')
    # context['sites'] = sites

    return TemplateResponse(request, 'nights.html', context=context)

@permission_required('auth.can_analyze_images', raise_exception=True)
# @cache_page(3600)
def image_analysis(request, id=0, mode='fwhm'):
    image = Images.objects.get(id=id)
    filename = image.filename
    filename = posixpath.join(settings.BASE_DIR, filename)

    data = fits.getdata(filename, -1).astype(np.double)
    header = fits.getheader(filename, -1)

    # Clean up the header from COMMENT and HISTORY keywords that may break things
    header.remove('COMMENT', remove_all=True, ignore_missing=True)
    header.remove('HISTORY', remove_all=True, ignore_missing=True)

    if image.type not in ['masterdark', 'masterflat']:
        dark = None

        if image.type not in ['dark']:
            cdark = find_calibration_image(image, 'masterdark')
            if cdark is not None:
                dark = fits.getdata(cdark.filename, -1)

        if dark is not None:
            data,header = calibrate.calibrate(data, header, dark=dark) # Subtract dark and linearize

            if image.type not in ['flat', 'skyflat']:
                cflat = find_calibration_image(image, 'masterflat')
                if cflat is not None:
                    flat = fits.getdata(cflat.filename, -1)
                    idx = flat > 0.5
                    data[idx] *= np.median(flat[idx])/flat[idx]

    if mode == 'zero':
        fig = Figure(facecolor='white', dpi=72, figsize=(16,8), tight_layout=True)
    else:
        fig = Figure(facecolor='white', dpi=72, figsize=(14,12), tight_layout=True)

    if mode == 'bg':
        # Extract the background
        import sep_x as sep
        bg = sep.Background(data.astype(np.double))

        ax = fig.add_subplot(111)
        utils.imshow(bg.back(), ax=ax, origin='lower')
        ax.set_title('%s - channel %s shutter %s %s %s - bg mean %.2f median %.2f rms %.2f' % (posixpath.split(filename)[-1], image.channel, image.shutter, image.filter, str(image.exposure), np.mean(bg.back()), np.median(bg.back()), np.std(bg.back())))

    # elif mode == 'fwhm':
    #     # Detect objects and plot their FWHM
    #     obj = survey.get_objects_sep(data, use_fwhm=True)
    #     idx = obj['flags'] == 0

    #     ax = fig.add_subplot(111)
    #     utils.binned_map(obj['x'][idx], obj['y'][idx], obj['fwhm'][idx], bins=16, statistic='median', ax=ax)
    #     ax.set_title('%s - %s %s %s %s - half flux diameter mean %.2f median %.2f pix' % (posixpath.split(filename)[-1], image.site, image.ccd, image.filter, str(image.exposure), np.mean(obj['fwhm']), np.median(obj['fwhm'])))

    # elif mode == 'wcs':
    #     # Detect objects
    #     obj = survey.get_objects_sep(data, use_fwhm=True, verbose=False)
    #     wcs = WCS(header)

    #     if wcs is not None:
    #         obj['ra'],obj['dec'] = wcs.all_pix2world(obj['x'], obj['y'], 0)

    #         pixscale = np.hypot(wcs.pixel_scale_matrix[0,0], wcs.pixel_scale_matrix[0,1])

    #         # Get stars from catalogue
    #         fram = Fram()
    #         ra0,dec0,sr0 = survey.get_frame_center(header=header)
    #         if sr0 < 3.0:
    #             cat = fram.get_stars(ra0, dec0, sr0, limit=100000, catalog='atlas', extra=['r > 8 and r < 15'])
    #         else:
    #             cat = fram.get_stars(ra0, dec0, sr0, limit=100000, extra=['vt > 5 and vt < 11'])
    #         x,y = wcs.all_world2pix(cat['ra'], cat['dec'], 0)

    #         sr = 5.0*pixscale*np.median(obj['fwhm'])

    #         # Match stars
    #         h = htm.HTM(10)
    #         m = h.match(obj['ra'],obj['dec'], cat['ra'],cat['dec'], sr, maxmatch=1)
    #         oidx = m[0]
    #         cidx = m[1]
    #         dist = m[2]*3600

    #         idx = obj['flags'][oidx] == 0

    #         ax = fig.add_subplot(111)
    #         utils.binned_map(obj['x'][oidx][idx], obj['y'][oidx][idx], dist[idx], show_dots=True, bins=16, statistic='median', ax=ax)

    #         ax.set_title('%s - %s %s %s - displacement mean %.1f median %.1f arcsec pixel %.1f arcsec' % (posixpath.split(filename)[-1], image.site, image.ccd, image.filter, np.mean(dist[idx]), np.median(dist[idx]), pixscale*3600))

    # elif mode == 'filters':
    #     mask = image > 30000
    #     if cdark is not None:
    #         mask |= dark > np.median(dark) + 3.0*np.std(dark)

    #     wcs = WCS(header)

    #     if wcs is not None:
    #         pixscale = np.hypot(wcs.pixel_scale_matrix[0,0], wcs.pixel_scale_matrix[0,1])

    #         if request.GET.get('aper'):
    #             obj = survey.get_objects_sep(data, wcs=wcs, aper=float(request.GET.get('aper')), use_fwhm=False, verbose=False)
    #         else:
    #             obj = survey.get_objects_sep(data, wcs=wcs, use_fwhm=True, verbose=False)

    #         # Get stars from catalogue
    #         fram = Fram()
    #         ra0,dec0,sr0 = survey.get_frame_center(header=header)
    #         if 'WF' not in header['CCD_NAME']:
    #             cat = fram.get_stars(ra0, dec0, sr0, limit=100000, catalog='atlas', extra=['r < 17'])
    #         else:
    #             cat = fram.get_stars(ra0, dec0, sr0, limit=100000, extra=['vt > 5 and vt < 11'])

    #         for i,fname in enumerate(['B', 'V', 'R', 'I']):
    #             ax = fig.add_subplot(2, 2, i+1)
    #             match = survey.match_objects(obj, cat, pixscale*np.median(obj['fwhm']), fname=fname)
    #             ax.errorbar(match['cB']-match['cV'], match['Y']-match['YY'], match['tmagerr'], fmt='.', capsize=0, alpha=0.2, color='gray')
    #             ax.plot((match['cB']-match['cV'])[match['idx']], (match['Y']-match['YY'])[match['idx']], '.', color='red', label=fname, alpha=1.0)
    #             ax.legend()
    #             ax.axhline(0, color='black', alpha=0.5)
    #             ax.set_xlabel('B-V')
    #             ax.set_ylabel('Instr - model')
    #             ax.set_xlim(-0.0, 2.0)
    #             ax.set_ylim(-1.5, 1.5)

    # elif mode == 'zero':
    #     mask = image > 30000
    #     if cdark is not None:
    #         mask |= dark > np.median(dark) + 3.0*np.std(dark)

    #     wcs = WCS(header)

    #     if wcs is not None:
    #         pixscale = np.hypot(wcs.pixel_scale_matrix[0,0], wcs.pixel_scale_matrix[0,1])

    #         if request.GET.get('aper'):
    #             obj = survey.get_objects_sep(data, wcs=wcs, aper=float(request.GET.get('aper')), use_fwhm=False, verbose=False)
    #         else:
    #             obj = survey.get_objects_sep(data, wcs=wcs, use_fwhm=True, verbose=False)

    #         # Get stars from catalogue
    #         fram = Fram()
    #         ra0,dec0,sr0 = survey.get_frame_center(header=header)
    #         if 'WF' not in header['CCD_NAME']:
    #             cat = fram.get_stars(ra0, dec0, sr0, limit=100000, catalog='atlas', extra=['r < 17'])
    #         else:
    #             cat = fram.get_stars(ra0, dec0, sr0, limit=100000, extra=['vt > 5 and vt < 11'])

    #         match = survey.match_objects(obj, cat, pixscale*np.median(obj['fwhm']), fname=header['FILTER'])

    #         ax = fig.add_subplot(321)
    #         ax.errorbar(match['cmag'], match['Y']-match['YY'], match['tmagerr'], fmt='.', capsize=0, color='blue', alpha=0.2)
    #         ax.plot(match['cmag'][match['idx']], (match['Y']-match['YY'])[match['idx']], '.', color='red', alpha=0.5)
    #         ax.axhline(0, ls=':', alpha=0.8, color='black')
    #         ax.set_xlabel('Catalogue mag')
    #         ax.set_ylabel('Instrumental - Model')
    #         ax.set_ylim(-1.5,1.5)

    #         ax = fig.add_subplot(323)
    #         ax.errorbar(match['cB']-match['cV'], match['Y']-match['YY'], match['tmagerr'], fmt='.', capsize=0, alpha=0.3)
    #         ax.plot((match['cB']-match['cV'])[match['idx']], (match['Y']-match['YY'])[match['idx']], '.', color='red', alpha=0.3)
    #         ax.axhline(0, ls=':', alpha=0.8, color='black')
    #         ax.set_xlabel('B-V')
    #         ax.set_ylabel('Instrumental - Model')
    #         ax.set_ylim(-1.5,1.5)
    #         ax.set_xlim(-1.0,4)

    #         ax = fig.add_subplot(325)
    #         ax.hist(match['mag'], bins=100)
    #         ax.set_xlabel('Catalogue mag')

    #         ax = fig.add_subplot(122)
    #         utils.binned_map(obj['x'][match['oidx']][match['idx']], obj['y'][match['oidx']][match['idx']], match['Y'][match['idx']], bins=8, aspect='equal', ax=ax)
    #         ax.set_title('filter %s aper %.1f' % (header['FILTER'], obj['aper']))

    canvas = FigureCanvas(fig)

    response = HttpResponse(content_type='image/jpeg')
    canvas.print_jpg(response)

    return response

@permission_required('auth.can_view_images', raise_exception=True)
@cache_page(3600)
def image_cutout(request, id=0, size=0, mode='view'):
    image = Images.objects.get(id=id)
    filename = image.filename
    filename = posixpath.join(settings.BASE_DIR, filename)

    # Cached calibrated pixel data, shared across cutouts from the same frame
    dark_image = find_calibration_image(image, 'masterdark')
    flat_image = find_calibration_image(image, 'masterflat') if dark_image is not None else None
    data, header = load_calibrated(image, dark_image, flat_image)

    ra,dec,sr = float(request.GET.get('ra')), float(request.GET.get('dec')), float(request.GET.get('sr'))

    wcs = WCS(header)
    x0,y0 = wcs.all_world2pix(ra, dec, sr)
    r0 = sr/np.hypot(wcs.pixel_scale_matrix[0,0], wcs.pixel_scale_matrix[0,1])

    crop,cropheader = utils.crop_image(data, x0, y0, r0, header)

    if mode == 'download':
        s = BytesIO()
        fits.writeto(s, crop, cropheader)

        response = HttpResponse(s.getvalue(), content_type='application/octet-stream')
        response['Content-Disposition'] = 'attachment; filename=crop_'+os.path.split(filename)[-1]
        response['Content-Length'] = len(s.getvalue())
        return response

    # Optional circle marking a position, e.g. the star a light curve point was
    # measured on. Its radius is in the pixels of the original frame - the same
    # units as the FWHM stored with the photometry, so that the photometric
    # aperture may be drawn without knowing the pixel scale of the channel.
    mark = None
    try:
        mark_x, mark_y = WCS(cropheader).all_world2pix(
            float(request.GET['mark_ra']), float(request.GET['mark_dec']), 0
        )
        mark = [float(mark_x), float(mark_y), float(request.GET.get('mark_radius', 0))]
    except (KeyError, TypeError, ValueError):
        pass

    if size:
        scale = size/crop.shape[1]

        if size > crop.shape[1]:
            crop = rescale(crop, scale, mode='reflect', anti_aliasing=False, order=0)
        else:
            crop = rescale(crop, scale, mode='reflect', anti_aliasing=True)

        # The mark has to follow the pixels it points at. Rescaling maps the
        # centre of an input pixel to (x + 0.5)*scale - 0.5 rather than to
        # x*scale, so leaving the half pixel out would shift the circle by half
        # of the upscaling - about a third of a frame pixel for the previews.
        if mark is not None:
            mark = [(mark[0] + 0.5)*scale - 0.5, (mark[1] + 0.5)*scale - 0.5, mark[2]*scale]

    # Rendered the same way as the image previews, so that the display options of
    # the interactive overlay work here as well
    return image_response(
        crop,
        stretch=request.GET.get('stretch', 'linear'),
        qq=[float(request.GET.get('qmin', 0.5)), float(request.GET.get('qmax', 99.75))],
        cmap=request.GET.get('cmap', 'Blues_r'),
        quality=int(request.GET.get('quality', 75)),
        mark=mark,
    )
