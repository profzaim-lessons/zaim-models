#!/usr/bin/env python3
"""Publish sampled deterministic GFS and IFS forecasts from model-issued GRIB2."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
import io
import json
import logging
from pathlib import Path
import re
import threading

import eccodes as ec
import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3.util import Retry

UTC = timezone.utc
BOUNDS = {"west": -20, "south": 18, "east": 35, "north": 38}
LATS = np.arange(BOUNDS['south'], BOUNDS['north'] + 1, dtype=int)
LONS = np.arange(BOUNDS['west'], BOUNDS['east'] + 1, dtype=int)
HOURS = tuple(range(6, 145, 6))
FILES = {"gfs": "NOAA GFS", "ecmwf": "ECMWF IFS"}
VARIABLES = {
    "temperature_2m_c": {"unit": "°C", "description": "2 m temperature"},
    "wind_u_10m_ms": {"unit": "m/s", "description": "10 m wind component, positive eastward"},
    "wind_v_10m_ms": {"unit": "m/s", "description": "10 m wind component, positive northward"},
    "pressure_msl_hpa": {"unit": "hPa", "description": "Mean sea-level pressure"},
    "total_precipitation_mm": {"unit": "mm", "description": "Total precipitation from run_utc through valid_utc, not an interval rate"},
}
NATIVE = {
    ('2t', 'heightAboveGround', 2): ('temperature_2m_c', 'K', lambda a: a - 273.15, 3),
    ('10u', 'heightAboveGround', 10): ('wind_u_10m_ms', 'm s**-1', lambda a: a, 3),
    ('10v', 'heightAboveGround', 10): ('wind_v_10m_ms', 'm s**-1', lambda a: a, 3),
    ('prmsl', 'meanSea', 0): ('pressure_msl_hpa', 'Pa', lambda a: a / 100, 3),
    ('msl', 'meanSea', 0): ('pressure_msl_hpa', 'Pa', lambda a: a / 100, 3),
}
ECMWF_ROOTS = ('https://ecmwf-forecasts.s3.eu-central-1.amazonaws.com', 'https://data.ecmwf.int/forecasts')
GFS_ROOT = 'https://noaa-gfs-bdp-pds.s3.amazonaws.com'
NOMADS = 'https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl'
SOURCES = {
    'gfs': {'provider': 'NOAA/NCEP', 'dataset': 'GFS 0.25° pgrb2', 'attribution': 'Source: NOAA/NCEP Global Forecast System (GFS).', 'documentation': 'https://www.nco.ncep.noaa.gov/pmb/products/gfs/nomads/'},
    'ecmwf': {'provider': 'ECMWF', 'dataset': 'Deterministic IFS Open Data 0.25° (oper/fc)',
              'attribution': 'This service is based on data and products of the European Centre for Medium-Range Weather Forecasts (ECMWF).',
              'homepage': 'https://www.ecmwf.int/', 'license': 'https://creativecommons.org/licenses/by/4.0/',
              'license_statement': 'This ECMWF data is published under a Creative Commons Attribution 4.0 International (CC BY 4.0).',
              'disclaimer': 'ECMWF does not accept any liability whatsoever for any error or omission in the data, their availability, or for any loss or damage arising from their use.',
              'modifications': 'Extracted selected grid points, converted units and rounded for JSON.',
              'documentation': 'https://www.ecmwf.int/en/forecasts/datasets/open-data'},
}
LOG = logging.getLogger('runs')
LOCAL = threading.local()


class BadData(ValueError):
    """Missing, invalid or mismatched published field."""


def z(dt):
    return dt.astimezone(UTC).strftime('%Y-%m-%dT%H:%M:%SZ')


def cycle_start(now):
    now = now.astimezone(UTC)
    return now.replace(hour=now.hour // 6 * 6, minute=0, second=0, microsecond=0)


def session():
    if not hasattr(LOCAL, 'session'):
        s = requests.Session()
        s.headers['User-Agent'] = 'Climat-Zaim-model-data/1.0 (scheduled open-data subset)'
        s.mount('https://', HTTPAdapter(max_retries=Retry(total=2, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504), allowed_methods={'GET'})))
        LOCAL.session = s
    return LOCAL.session


def get(url, **kw):
    r = session().get(url, timeout=(8, 35), **kw)
    try:
        r.raise_for_status()
    except Exception:
        r.close()
        raise
    return r


def byte_range(url, a, b):
    length = b - a + 1
    if a < 0 or not 0 < length <= 16_000_000:
        raise BadData('invalid GRIB index offset/length')
    with get(url, headers={'Range': f'bytes={a}-{b}', 'Accept-Encoding': 'identity'}, stream=True) as r:
        # Prevent an origin that ignores Range from downloading the full global file.
        if r.status_code != 206 or not re.fullmatch(rf'bytes {a}-{b}/\d+', r.headers.get('Content-Range', '')):
            raise BadData(f'wrong range response for {url}: HTTP {r.status_code}')
        data = r.raw.read(length + 1)
    if len(data) != length or not data.startswith(b'GRIB') or not data.endswith(b'7777'):
        raise BadData(f'truncated or invalid range from {url}')
    return data


def ecmwf_url(root, run, fh):
    prefix = f'{run:%Y%m%d}/{run:%H}z/ifs/0p25/oper/{run:%Y%m%d%H}0000-{fh}h-oper-fc'
    return f'{root}/{prefix}.grib2'


def ecmwf_index(url, run, fh):
    targets = {'2t', '10u', '10v', 'msl', 'tp'}
    rows = {}
    for line in get(url.removesuffix('.grib2') + '.index').text.splitlines():
        row = json.loads(line)
        p = row.get('param')
        if p in targets and row.get('levtype') == 'sfc' and row.get('type') == 'fc' and row.get('stream') == 'oper':
            if p in rows or row.get('date') != f'{run:%Y%m%d}' or row.get('time') != f'{run:%H}00' or str(row.get('step')) != str(fh):
                raise BadData('ambiguous/mismatched ECMWF index')
            a, n = int(row['_offset']), int(row['_length'])
            rows[p] = a, a + n - 1
    if rows.keys() != targets:
        raise BadData(f'ECMWF index missing {targets - rows.keys()}')
    return sorted(rows.values())


def gfs_url(run, fh):
    return f'{GFS_ROOT}/gfs.{run:%Y%m%d}/{run:%H}/atmos/gfs.t{run:%H}z.pgrb2.0p25.f{fh:03d}'


def gfs_index(url, run, fh):
    targets = {('TMP', '2 m above ground'), ('UGRD', '10 m above ground'), ('VGRD', '10 m above ground'), ('PRMSL', 'mean sea level'), ('APCP', 'surface')}
    rows = [line.split(':') for line in get(url + '.idx').text.splitlines()]
    spans = {}
    precip = {f'0-{fh} hour acc fcst'}
    if fh % 24 == 0:
        precip.add(f'0-{fh // 24} day acc fcst')
    for i, row in enumerate(rows):
        key = tuple(row[3:5])
        if key not in targets or row[2] != f'd={run:%Y%m%d%H}' or len(row) < 6:
            continue
        expect = precip if key == ('APCP', 'surface') else {f'{fh} hour fcst', f'{fh // 24} day fcst'} if fh % 24 == 0 else {f'{fh} hour fcst'}
        if row[5] not in expect:
            continue
        if i + 1 >= len(rows):
            raise BadData('selected field is at EOF in NOAA inventory')
        # f006 contains two messages describing 0-6h. Prefer the second, the cumulative family.
        spans[key] = int(row[1]), int(rows[i + 1][1]) - 1
    if spans.keys() != targets:
        raise BadData(f'NOAA inventory missing {targets - spans.keys()}')
    return sorted(spans.values())


def nominal_params(run, fh):
    return {'dir': f'/gfs.{run:%Y%m%d}/{run:%H}/atmos', 'file': f'gfs.t{run:%H}z.pgrb2.0p25.f{fh:03d}',
            'lev_2_m_above_ground': 'on', 'lev_10_m_above_ground': 'on', 'lev_mean_sea_level': 'on', 'lev_surface': 'on',
            **{f'var_{k}': 'on' for k in ('TMP', 'UGRD', 'VGRD', 'PRMSL', 'APCP')}, 'subregion': '',
            'leftlon': BOUNDS['west'], 'rightlon': BOUNDS['east'], 'toplat': BOUNDS['north'], 'bottomlat': BOUNDS['south']}


def coords_for(g):
    if ec.codes_get(g, 'gridType') != 'regular_ll' or ec.codes_get(g, 'jPointsAreConsecutive') or ec.codes_get(g, 'alternativeRowScanning'):
        raise BadData('unsupported GRIB scan order or grid')
    ni, nj = (ec.codes_get_long(g, k) for k in ('Ni', 'Nj'))
    x = ec.codes_get(g, 'longitudeOfFirstGridPointInDegrees')
    y = ec.codes_get(g, 'latitudeOfFirstGridPointInDegrees')
    dx = ec.codes_get(g, 'iDirectionIncrementInDegrees')
    dy = ec.codes_get(g, 'jDirectionIncrementInDegrees')
    if dx != 0.25 or dy != 0.25:
        raise BadData('GRIB grid increment differs from source contract')
    sx = -1 if ec.codes_get(g, 'iScansNegatively') else 1
    sy = 1 if ec.codes_get(g, 'jScansPositively') else -1
    xi = (sx * (LONS - x)) % 360 / dx
    yi = (LATS - y) / (sy * dy)
    xx, yy = np.rint(xi).astype(int), np.rint(yi).astype(int)
    if not np.allclose(xi, xx, rtol=0, atol=1e-5) or not np.allclose(yi, yy, rtol=0, atol=1e-5) or np.max(xx) >= ni or np.min(xx) < 0 or np.max(yy) >= nj or np.min(yy) < 0:
        raise BadData('1° target does not align with published GRIB coordinates')
    return (yy[:, None] * ni + xx).ravel()


def decode(data, model, run, fh):
    fields = {}
    with io.BytesIO(data) as f:
        # eccodes' file API requires fileno, so make each message directly from bytes.
        while section := f.read(16):
            if len(section) != 16 or section[:4] != b'GRIB' or section[7] != 2:
                raise BadData('invalid GRIB2 header')
            length = int.from_bytes(section[8:], 'big')
            if not 20 <= length <= len(data):
                raise BadData('invalid GRIB2 message length')
            rest = f.read(length - 16)
            if len(rest) != length - 16 or not rest.endswith(b'7777'):
                raise BadData('truncated GRIB2 message')
            g = ec.codes_new_from_message(section + rest)
            try:
                key = tuple(ec.codes_get(g, k) for k in ('shortName', 'typeOfLevel', 'level'))
                start, end = (ec.codes_get_long(g, k) for k in ('startStep', 'endStep'))
                style = ec.codes_get(g, 'stepType')
                if key == ('tp', 'surface', 0) and style == 'accum' and start == 0:
                    name = 'total_precipitation_mm'
                    unit = 'm' if model == 'ecmwf' else 'kg m**-2'
                    convert = (lambda a: a * 1000) if model == 'ecmwf' else (lambda a: a)
                    precision = 4
                elif key in NATIVE and style == 'instant':
                    name, unit, convert, precision = NATIVE[key]
                else:
                    continue
                if (ec.codes_get_long(g, 'dataDate') != int(f'{run:%Y%m%d}')
                    or ec.codes_get_long(g, 'dataTime') != int(f'{run:%H%M}')
                    or ec.codes_get_long(g, 'stepUnits') != 1 or end != fh
                    or (style == 'instant' and start != fh)
                    or ec.codes_get(g, 'units') != unit
                    or ec.codes_get_long(g, 'bitmapPresent')):
                    raise BadData(f'bad GRIB metadata or missing values: {key}')
                if name in ('wind_u_10m_ms', 'wind_v_10m_ms') and ec.codes_get_long(g, 'uvRelativeToGrid') != 0:
                    raise BadData('wind is not earth-relative')
                arr = convert(ec.codes_get_values(g)[coords_for(g)])
                if not np.all(np.isfinite(arr)):
                    raise BadData(f'nonfinite decoded data: {name}')
                rounded = np.round(arr, precision)
                rounded[rounded == 0] = 0  # normalize negative zero only
                # Do not clamp negative values or manufacture missing values.
                if name in fields:
                    if fh == 6 and model == 'gfs' and name == 'total_precipitation_mm':
                        LOG.debug('GFS f006 duplicate 0-6h APCP; using final message (cumulative family)')
                    else:
                        raise BadData(f'duplicate matching GRIB field: {name}')
                fields[name] = [int(a) if a.is_integer() else a for a in rounded.tolist()]
            finally:
                ec.codes_release(g)
    if fields.keys() != VARIABLES.keys():
        raise BadData(f'GRIB missing {VARIABLES.keys() - fields.keys()}')
    return {name: fields[name] for name in VARIABLES}


def frame(model, access, run, fh):
    if model == 'ecmwf':
        url = ecmwf_url(access, run, fh)
        data = b''.join(byte_range(url, a, b) for a, b in ecmwf_index(url, run, fh))
    elif access == GFS_ROOT:
        url = gfs_url(run, fh)
        data = b''.join(byte_range(url, a, b) for a, b in gfs_index(url, run, fh))
    else:
        with get(NOMADS, params=nominal_params(run, fh), stream=True) as r:
            url = r.url
            data = r.raw.read(8_000_001)
        if len(data) > 8_000_000:
            raise BadData('oversize NOMADS subset')
    return {'forecast_hour': fh, 'valid_utc': z(run + timedelta(hours=fh)), 'grib_url': url, 'values': decode(data, model, run, fh)}


def build(model, run, hours=HOURS):
    routes = ECMWF_ROOTS if model == 'ecmwf' else (GFS_ROOT, NOMADS)
    tail = hours[-1]
    for route in routes:
        try:
            final_frame = frame(model, route, run, tail)
            # Keep NOMADS request load sequential; use limited parallelism on range mirrors.
            with ThreadPoolExecutor(max_workers=1 if route == NOMADS else 4) as pool:
                previous = list(pool.map(lambda h: frame(model, route, run, h), hours[:-1]))
            source = SOURCES[model].copy()
            if model == 'ecmwf':
                source['copyright'] = f'© {run.year} European Centre for Medium-Range Weather Forecasts (ECMWF)'
            return {'schema_version': 1, 'model_id': model, 'model_name': FILES[model], 'run_utc': z(run),
                    'published_utc': z(datetime.now(UTC)), 'source': source, 'variable_list': list(VARIABLES),
                    'variables': VARIABLES, 'grid': {'bbox': BOUNDS, 'resolution_degrees': 1,
                    'latitudes': LATS.tolist(), 'longitudes': LONS.tolist(), 'value_order': 'latitude-major, south to north; longitude west to east'},
                    'frames': previous + [final_frame]}
        except (requests.RequestException, BadData, ec.GribInternalError, ValueError, KeyError) as e:
            LOG.warning('%s %s via %s unavailable: %s', model, z(run), route, e)
    raise BadData(f'{model} failed for {z(run)}')


def check_snapshot(payload, model, hours=HOURS):
    if payload.get('schema_version') != 1 or payload.get('model_id') != model or payload.get('model_name') != FILES[model] or payload.get('variable_list') != list(VARIABLES):
        raise BadData(f'invalid {model} schema')
    run = datetime.strptime(payload['run_utc'], '%Y-%m-%dT%H:%M:%SZ').replace(tzinfo=UTC)
    if run != cycle_start(run) or run > datetime.now(UTC):
        raise BadData(f'invalid {model} run timestamp')
    if model == 'ecmwf' and any(not payload.get('source', {}).get(key) for key in ('copyright', 'license', 'disclaimer', 'modifications')):
        raise BadData('missing ECMWF usage notices')
    grid = payload['grid']
    rows = payload['frames']
    if grid.get('latitudes') != LATS.tolist() or grid.get('longitudes') != LONS.tolist() or tuple(r['forecast_hour'] for r in rows) != hours:
        raise BadData(f'invalid {model} grid or forecast-hour list')
    for r in rows:
        if r['valid_utc'] != z(run + timedelta(hours=r['forecast_hour'])) or r['values'].keys() != VARIABLES.keys():
            raise BadData(f'invalid {model} frame')
        for name in VARIABLES:
            a = np.asarray(r['values'][name])
            if a.shape != (len(LATS) * len(LONS),) or a.dtype.kind not in 'fiu' or not np.all(np.isfinite(a)):
                raise BadData(f'invalid {model} values: {name}')
    return run


def last_good(base, model, hours):
    if not base:
        return None
    try:
        payload = get(f'{base.rstrip("/")}/{model}/latest.json').json()
        check_snapshot(payload, model, hours)
        return payload
    except (requests.RequestException, BadData, TypeError, KeyError, ValueError) as e:
        LOG.warning('Could not recover %s last-good: %s', model, e)
        return None


def update(model, now, base, hours):
    old = last_good(base, model, hours)
    old_run = check_snapshot(old, model, hours) if old else None
    for i in range(8):
        run = cycle_start(now) - timedelta(hours=i * 6)
        if old_run and run <= old_run:
            break
        try:
            payload = build(model, run, hours)
            check_snapshot(payload, model, hours)
            return payload, True
        except BadData as e:
            LOG.warning('%s', e)
    if old:
        LOG.warning('Preserving unchanged %s from %s', model, old['run_utc'])
        return old, False
    raise BadData(f'No complete {model} run and no validated last-good snapshot')


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data, separators=(',', ':'), ensure_ascii=False, allow_nan=False) + '\n', encoding='utf-8')
    tmp.replace(path)


def main():
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--last-good-base', help='URL of the previous site release, for preserving successful snapshots')
    p.add_argument('--sample-hour', type=int, choices=HOURS, help='Produce a single lead for a sample; never use for deployment')
    p.add_argument('--github-output', type=Path)
    args = p.parse_args()
    now, hours = datetime.now(UTC), (args.sample_hour,) if args.sample_hour else HOURS
    with ThreadPoolExecutor(max_workers=2) as pool:
        result = dict(zip(FILES, pool.map(lambda m: update(m, now, args.last_good_base, hours), FILES)))
    runs = {}
    for model, (payload, fresh) in result.items():
        path = args.output / model / 'latest.json'
        write_json(path, payload)
        runs[model] = payload['run_utc']
        LOG.info('%s run=%s fresh=%s bytes=%d', model, runs[model], fresh, path.stat().st_size)
    write_json(args.output / 'status.json', {'schema_version': 1, 'runs': runs, 'paths': {m: f'{m}/latest.json' for m in FILES}})
    if args.github_output:
        with args.github_output.open('a', encoding='utf-8') as f:
            print('updated=' + ('true' if any(fresh for _, fresh in result.values()) else 'false'), file=f)
            for model, run in runs.items():
                print(f'{model}_run={run}', file=f)


if __name__ == '__main__':
    main()
