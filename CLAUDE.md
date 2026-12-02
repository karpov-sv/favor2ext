# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

**favor2ext** is an astronomical data processing and archival system for the Mini-MegaTORTORA wide-field survey telescope. It processes FITS images stored on a remote cluster, performs photometric extraction, and serves data through a Django web interface.

Everything is **Python 3** — the pipeline scripts, the standalone tools and the Django `archive/` app; the numbered/duplicate legacy variants (`*1.py`) have been removed.

## Common Commands

```bash
# Install dependencies
pip install -r requirements.txt

# Search for images in the database by object name or coordinates
./search.py -o "Crab" --sr 0.5
./search.py --ra 83.82 --dec 22.01 --sr 1.0 -c 1

# Register FITS images into the database
./upload.py /path/to/fits/files/

# Extract forced photometry from a FITS image (writes photometry/<night>/<name>.parquet)
./extract_photometry_forced.py -H 147.231.11.123 /path/to/image.fits

# Upload extracted photometry parquet files into the database
./upload_photometry.py -H 147.231.11.123 photometry/<night>/*.parquet

# Create master superflats for a night range
./make_superflats.py --night1 20200101 --night2 20200131

# Sky coverage maps (HEALPix, PNG + FITS into sky_coverage/); --web also refreshes the front-page picture
./sky_coverage.py -H 147.231.11.123 --per-filter --web archive/static/survey_coverage.jpg

# Run the Django web server (development); manage.py lives at the repo root
python manage.py runserver

# One-time web setup: create the auth/session tables (sqlite 'default' DB),
# the custom permissions, and an admin account. The image/night/cutout pages
# are gated behind can_view_images / can_analyze_images (photometry stays public).
python manage.py migrate
python manage.py defaultpermissions
python manage.py createsuperuser

# Full processing chain: only unprocessed frames are submitted as SLURM jobs
./search.py -H 147.231.11.123 -t survey -f Clear --night1 2026_01_01 \
    | ./checker.py | xargs -L 100 sbatch single.sh

# Upload chain: only not-yet-uploaded parquet files are sent to the DB
find photometry -name '*.parquet' | ./checker_photometry.py \
    | xargs ./upload_photometry.py -H 147.231.11.123
```

## Architecture

### Data Flow Pipeline

1. Raw FITS images → `upload.py` registers metadata into the `images` PostgreSQL table.
2. `make_superflats.py` creates per-(channel, shutter) master flat/dark frames.
3. `extract_photometry_forced.py` performs **forced** photometry at Gaia catalogue positions:
   - `calibrate.py`: CCD non-linearity correction, bias/dark subtraction.
   - Source detection, WCS handling, grouped optimal aperture photometry and photometric
     calibration are done through the external **`stdpipe`** library (`stdpipe.astrometry`,
     `stdpipe.photometry`, `stdpipe.pipeline`). The C extraction uses `sep_x` — a locally
     patched SEP build with grouped optimal extraction, imported as `sep`.
   - Calibrates against Gaia DR3 synthetic photometry (`gaiadr3syn`), fitting a spatial
     zero point plus a single (linear) color term in B−V.
   - Writes one Parquet table per frame to `photometry/<night>/<basename>.parquet`. An empty
     file marks a frame that failed or should not be reprocessed. `<night>` follows the
     `get_night()` convention (`%Y_%m_%d`, day rolls over at local noon).
4. `upload_photometry.py` bulk-`COPY`s the Parquet rows into the DB (`photometry_staging`
   staging table → served `photometry_new`), touching a `<file>.parquet.upload` marker next
   to each uploaded file so it is not uploaded twice.

Sky mosaic (HiPS) branch, run on the cluster over the same frames:

5. `make_tesselation.py` splits calibrated frames into the cells of a fixed 2° sky
   tesselation (15"/pix + 30 pix overlap), scaling every cell to a common zero point of
   19.5 using the per-frame photometry (`zp`, `fwhm`, `color_term`, `std` from the Parquet
   file). Cells go to `cells/<zone>/<zone>_<zcell>/<frame>.fits` as `IMAGE` + `MASK`
   compressed HDUs; masked pixels are zeroed *except* saturated ones, which keep their
   values and are flagged `MASK_SATURATED` so the co-add may fill bright star cores.
6. `make_coadds_clipped.py` sigma-clips all the frames of a cell directory (in blocks, with
   bright planets rejected) into `<dir>.coadd.fits`, which then feeds the HiPS generator.
   It also reads the older single-HDU, NaN-masked cells.

Fast, path-based pipeline prefilters (read filenames on stdin, write survivors on stdout):
- `checker.py` — drops raw frames that already have a `photometry/<night>/<basename>.parquet`,
  so only unprocessed frames reach extraction. The night is taken from the frame's parent
  directory (the `AVG/<night>/...` layout), no FITS/DB access needed.
- `checker_photometry.py` — drops Parquet files that already have a `.upload` marker.

### Key Modules

The shared library lives in the **`favor2/`** package (importable as `favor2`); the top-level
`*.py` are executable scripts. `favor2/__init__.py` re-exports the `favor2.favor2` public API,
so `from favor2 import Favor2, get_night, parse_time` works, while other modules are submodules
(`from favor2 import calibrate`, `from favor2.resolve import resolve`).

- **`favor2/favor2.py`** — `Favor2` class (subclasses `stdpipe.db.DB`): DB queries, image
  retrieval, `get_stars()` catalogue cone searches (with an LRU-ish cache), night/time utilities.
- **`favor2/calibrate.py`** — Per-channel/shutter CCD calibration using log-space polynomial
  non-linearity correction plus bias/dark handling.
- **`favor2/resolve.py`** — Local object-name/coordinate resolver used by the Django app.
  `search.py` uses `stdpipe.resolve` instead.
- **`favor2/utils.py`, `favor2/lowess.py`** — plotting/stat helpers (`utils` is used by the web app).
- **`checker.py`, `checker_photometry.py`** — pipeline prefilters (see above).
- Source detection, catalogue cross-matching, WCS solving and photometric calibration live
  in the external **`stdpipe`** package; the former local `survey.py` / `match.py` / `db.py`
  modules are gone (their functionality moved there).

### Dependencies

Python dependencies are in `requirements.txt` (`pip install -r requirements.txt`). Most of the
scientific stack (numpy, scipy, astropy, matplotlib, statsmodels, astroscrappy, scikit-image,
`sep-x`) is pulled in transitively by **`stdpipe`**, so it is not listed separately. favor2ext
adds directly: `pyarrow` (Parquet I/O), `reproject`, `psycopg2-binary`, `python-decouple`, and
Django (`django`, `django-debug-toolbar`). `stdpipe` and `sep-x` are the author's own packages,
both available on PyPI.

### Database

PostgreSQL with Q3C extension for spatial indexing. Primary host: `147.231.26.36` (web/Django), processing host: `147.231.11.123` (batch jobs).

Key tables:
- `images`: FITS image metadata with `POLYGON` footprints and JSONB keywords; Q3C-indexed on `(ra, dec)`.
- `photometry_new`: served per-star calibrated photometry — `mag`/`magerr`, `flags`, `cat`
  (catalogue vs. free detection), `color_term`, `crowding` and shape metrics (`flux_radius`,
  `concentration`, `centroid_offset`), plus per-frame `std`, `zp_std`, `nstars`, `final_frac`.
- `photometry_staging`: staging table that bulk `COPY` uploads land in (default `-t` of
  `upload_photometry.py`).

Photometry flags: `extract_photometry_forced.py` OR-s its own low-bit flags into SEP's flag
column. Currently `FLAG_BLENDED = 0x1` (aperture significantly contaminated by catalogue
neighbours, per the `crowding` metric). SEP contributes the high bits (e.g. `0x200` masked,
`0x800` optimal-extraction failed).

### Calibration Files

Stored in `calibrations/` as per-(channel, shutter) FITS files:
- `shutter_X_channel_Y_bias.fits` — bias/dark frame
- `shutter_X_channel_Y_scale1_[0-4].fits`, `scale2_[0-4].fits` — non-linearity polynomial coefficients
- `blemish_shutter_X_channel_Y.fits` — permanently blemished-pixel mask

### Django Web App (`archive/`)

- `views.py` — index and search pages
- `views_images.py` — image browser, cutout generation (`/images/{id}/preview`, `/view`, `/download`), quality plots (`/bg`, `/fwhm`, `/wcs`, `/zero`)
- `views_photometry.py` — light curve plots (JPEG), JSON/text/MJD photometry exports
- `models.py` — ORM models for `Images` and `Photometry` tables
- `routers.py` — directs model queries to the `favor2` PostgreSQL database

The app imports the shared library as the `favor2` package (`from favor2 import calibrate, utils,
Favor2`); this relies on the repo root being on `sys.path` (the case when running via `manage.py`
from the repo root, or `wsgi.py`, which appends it explicitly).
Database connections use the `favor2` DB alias routed via `ArchiveRouter`.
