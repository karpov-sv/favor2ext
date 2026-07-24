from django.contrib.auth.decorators import permission_required
from django.http import JsonResponse
from django.template.response import TemplateResponse
from django.urls import reverse
from django.utils import timezone
from django.views.decorators.cache import cache_page
from django.views.decorators.http import require_GET

from .utils import db_query


STATS_CACHE_SECONDS = 3600


def _summary():
    return db_query(
        '''
        select count(*) as total_images,
               count(distinct night) as total_nights,
               min(night) as first_night,
               max(night) as last_night,
               min(time) as first_time,
               max(time) as last_time
        from images
        ''',
        (),
    ) or {}


def _timeline():
    # night is stored as 'YYYY_MM_DD'; group into 'YYYY-MM' months
    return db_query(
        '''
        select substr(night, 1, 4) || '-' || substr(night, 6, 2) as period,
               count(*) as count
        from images
        where night is not null
        group by 1
        order by 1
        ''',
        (),
        simplify=False,
    ) or []


def _channel_distribution():
    return db_query(
        '''
        select coalesce(channel::text, 'Unknown') as label,
               count(*) as count
        from images
        group by channel
        order by channel
        ''',
        (),
        simplify=False,
    ) or []


def _type_distribution():
    return db_query(
        '''
        select coalesce(nullif(type, ''), 'Unknown') as label,
               count(*) as count
        from images
        group by 1
        order by count desc, label
        ''',
        (),
        simplify=False,
    ) or []


def _archive_stats():
    return {
        'summary': _summary(),
        'timeline': _timeline(),
        'distributions': {
            'channels': _channel_distribution(),
            'types': _type_distribution(),
        },
        'generated_at': timezone.now(),
        'cache_seconds': STATS_CACHE_SECONDS,
    }


@require_GET
@permission_required('auth.can_view_images', raise_exception=True)
def stats(request):
    return TemplateResponse(
        request,
        'stats.html',
        context={'stats_json_url': reverse('stats_json')},
    )


@require_GET
@permission_required('auth.can_view_images', raise_exception=True)
@cache_page(STATS_CACHE_SECONDS)
def stats_json(request):
    return JsonResponse(_archive_stats())
