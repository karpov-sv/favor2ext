from django.db import connections, transaction
from django.shortcuts import redirect

import posixpath
import functools
import hashlib
import pickle
from urllib.parse import urlencode

from django.core.cache import cache
from django.contrib.auth.decorators import user_passes_test
from django.core.exceptions import PermissionDenied

_MISSING = object()


def memoize(timeout=600, make_key=None):
    """Cache a function's return value in the Django cache framework.

    `make_key` may be supplied to build a stable key from the arguments;
    otherwise the (module, qualname, args, kwargs) tuple is pickled and hashed.
    Note the result must be picklable and is considered fresh for `timeout`
    seconds -- fine for the read-mostly archive queries."""
    def decorator(func):
        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            if make_key:
                key = make_key(*args, **kwargs)
            else:
                key_data = (func.__module__, func.__qualname__, args, kwargs)
                key = f"{func.__module__}.{func.__qualname__}:{hashlib.md5(pickle.dumps(key_data)).hexdigest()}"

            result = cache.get(key, _MISSING)
            if result is not _MISSING:
                return result

            result = func(*args, **kwargs)
            cache.set(key, result, timeout)
            return result

        return wrapper
    return decorator


#@transaction.commit_on_success
@memoize(timeout=600)
def db_query(string, params, db='favor2', debug=False, simplify=True):
    connection = connections[db]

    cursor = connection.cursor()
    result = None

    if debug:
        print(cursor.mogrify(string, params))

    try:
        cursor.execute(string, params)
        try:
            columns = [col[0] for col in cursor.description]
            result = [dict(zip(columns, row)) for row in cursor.fetchall()]

            if simplify and len(result) == 1:
                if len(result[0]) == 1:
                    result = result[0][0]
                else:
                    result = result[0]
        except:
            # No data returned
            result = None
    except:
        import traceback
        traceback.print_exc()
        pass
    finally:
        cursor.close()

    return result

def permission_required_or_403(perm, login_url=None):
    """
    Decorator for views that checks whether a user has a particular permission
    enabled, redirecting to the log-in page if neccesary.
    If the raise_exception parameter is given the PermissionDenied exception
    is raised.
    """
    def check_perms(user):
        # First check if the user has the permission (even anon users)
        if user.has_perm(perm):
            return True
        # In case the 403 handler should be called raise the exception
        if user.is_authenticated:
            raise PermissionDenied
        # As the last resort, show the login form
        return False
    return user_passes_test(check_perms, login_url=login_url)

def permission_denied():
    raise PermissionDenied

def has_permission(request, perm):
    return request.user.has_perm(perm)

def assert_permission(request, perm):
    if not request.user.has_perm(perm):
        raise PermissionDenied

def assert_is_staff(request):
    if not request.user.is_staff:
        raise PermissionDenied

def redirect_get(url_or_view, *args, **kwargs):
    get_params = kwargs.pop('get', None)

    response = redirect(url_or_view, *args, **kwargs)
    if get_params:
        response['Location'] += '?' + urlencode(get_params)

    return response


class IgnorePermissionDeniedFilter:
    """Keep expected PermissionDenied (403) responses out of the error log."""
    def filter(self, record):
        # Django stores the exception info in record.exc_info
        if record.exc_info:
            exc_type, exc_value, _ = record.exc_info
            if isinstance(exc_value, PermissionDenied):
                return False
        return True
