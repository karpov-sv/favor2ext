from django.http import HttpResponse
from django.template.response import TemplateResponse
from django.shortcuts import redirect
from django.urls import reverse
from django.views.decorators.cache import cache_page
from django.views.decorators.csrf import csrf_protect
from django.db.models import Count, Min, Sum, Avg

import datetime, re
from urllib.parse import urlencode


from django.contrib.auth.decorators import permission_required

from .models import Images
from .utils import redirect_get, db_query

# Favor2ext modules
from favor2.resolve import resolve

# All-sky mosaic co-added from the survey frames, in HiPS format
HIPS_URL = 'http://survey.favor2.info/favor2/hips/'

# CDS service rendering a cutout of any HiPS into a plain image
HIPS2FITS_URL = 'https://alasky.cds.unistra.fr/hips-image-services/hips2fits'

PREVIEW_FOV = 15.0/60  # Field of view of the position previews, in degrees
PREVIEW_SIZE = 200     # Requested size of the previews, in pixels


def hips2fits_url(hips, ra, dec, fov=PREVIEW_FOV, size=PREVIEW_SIZE):
    """URL of a rendered cutout of a HiPS around the given position."""
    return HIPS2FITS_URL + '?' + urlencode({
        'hips': hips,
        'ra': ra, 'dec': dec, 'fov': fov,
        'width': size, 'height': size,
        'projection': 'TAN', 'coordsys': 'icrs', 'format': 'png',
        'stretch': 'linear', 'min_cut': '2.5%', 'max_cut': '99.5%', 'cmap': 'Blues_r',
    })


def position_previews(ra, dec):
    """Small images of the sky around the position, to assess its crowding.

    The Mini-MegaTORTORA mosaic shows what the survey itself sees, where a
    pixel is about 13 arcsec, while the deeper and sharper DSS reveals the
    neighbours actually blended into that."""
    return [
        {'name': 'Mini-MegaTORTORA', 'url': hips2fits_url(HIPS_URL, ra, dec)},
        # {'name': 'DSS2 color', 'url': hips2fits_url('CDS/P/DSS2/color', ra, dec)},
    ]

# @cache_page(3600)
def index(request):
    context = {}

    context['nights'] = db_query('select min(night),max(night),count(*) from images', ())

    return TemplateResponse(request, 'index.html', context=context)


def sky_view(request):
    # Aladin resolves a survey by its URL - a custom identifier it does not know
    # fails to load and silently falls back to the default DSS layer
    hips_surveys = [
        {
            'id': HIPS_URL,
            'name': 'Mini-MegaTORTORA Sky Survey',
            'url': HIPS_URL,
        },
    ]

    # Initial view as declared in the HiPS properties, unless a position is requested
    try:
        ra = float(request.GET.get('ra'))
        dec = float(request.GET.get('dec'))
    except (TypeError, ValueError):
        ra, dec = 67.11864, -12.0

    try:
        fov = float(request.GET.get('fov'))
    except (TypeError, ValueError):
        fov = 2.25

    context = {
        'hips_surveys': hips_surveys,
        'default_survey': hips_surveys[0],
        'initial_ra': ra,
        'initial_dec': dec,
        'initial_fov': fov,
    }

    return TemplateResponse(request, 'sky.html', context=context)

# @cache_page(3600)
#@csrf_protect
def search(request, mode='images'):
    context = {}

    message,message_cutout = None,None

    if request.method == 'GET' and 'coords' in request.GET:# and (request.GET.get('coords') or request.GET.get('filename')):
        # Form submission handling

        params = {}

        for _ in ['type', 'shutter', 'filter', 'night1', 'night2', 'channel', 'maxdist', 'filename', 'coords', 'magerr', 'nstars', 'bv_forced', 'nofiltering', 'detailed', 'sigma', 'average', 'average_window', 'average_mode']:
            if request.GET.get(_) and request.GET.get(_) != 'all':
                params[_] = request.GET.get(_)

        coords = request.GET.get('coords')
        if request.GET.get('sr_value'):
            sr = float(request.GET.get('sr_value', 0.1))*{'arcsec':1/3600, 'arcmin':1/60, 'deg':1}.get(request.GET.get('sr_units', 'deg'), 1)
            params['sr'] = sr
            params['sr_value'] = request.GET.get('sr_value')
            params['sr_units'] = request.GET.get('sr_units')
        else:
            sr = 0

        if coords:
            name,ra,dec = resolve(coords)
        else:
            name,ra,dec = None,None,None

        if name:
            params['name'] = name
            params['ra'] = ra
            params['dec'] = dec

        if name or mode == 'images':
            if mode == 'cutouts':
                # Search cutouts only
                if sr > 1:
                    params['sr'] = 1

                return redirect_get('images_cutouts',  get=params)

            elif mode == 'photometry':
                # Search photometry database
                if sr > 5/60:
                    params['sr'] = 5/60
                    params['sr_value'] = 1
                    params['sr_units'] = 'arcmin'

                context['lc'] = reverse('photometry_lc') + '?' + urlencode(params)
                context['lc_json'] = reverse('photometry_json') + '?' + urlencode(params)
                context['lc_text'] = reverse('photometry_text') + '?' + urlencode(params)
                context['lc_mjd'] = reverse('photometry_mjd') + '?' + urlencode(params)
                context['lc_period'] = reverse('photometry_period') + '?' + urlencode(params)

                context['previews'] = position_previews(ra, dec)
                context['preview_fov'] = PREVIEW_FOV*60  # arcmin, for the caption

            elif mode == 'images':
                # Search full images
                if name and not sr:
                    context['message'] = "Search radius not set"
                else:
                    return redirect_get('images',  get=params)

        else:
            context['message'] = "Can't resolve query position: " + coords

        context.update(params)

    # Possible values for fields
    types = Images.objects.distinct('type').values('type')
    context['types'] = types

    shutters = Images.objects.distinct('shutter').values('shutter')
    context['shutters'] = shutters

    channels = Images.objects.distinct('channel').values('channel')
    context['channels'] = channels

    filters = Images.objects.distinct('filter').values('filter')
    context['filters'] = filters

    if mode == 'cutouts':
        return TemplateResponse(request, 'cutouts.html', context=context)
    elif mode == 'photometry':
        return TemplateResponse(request, 'photometry.html', context=context)
    else:
        return TemplateResponse(request, 'search.html', context=context)
