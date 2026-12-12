import unittest
from datetime import datetime, timedelta, timezone
from unittest.mock import patch

import eccodes as ec
import numpy as np

import build as b


class ForecastTests(unittest.TestCase):
    def setUp(self):
        self.run = datetime(2026, 12, 12, 6, tzinfo=timezone.utc)

    def test_cycles(self):
        self.assertEqual(b.cycle_start(self.run + timedelta(hours=5, minutes=58)), self.run)
        self.assertEqual(b.HOURS, tuple(range(6, 145, 6)))

    def test_provider_paths(self):
        self.assertTrue(b.gfs_url(self.run, 6).endswith('/gfs.20261212/06/atmos/gfs.t06z.pgrb2.0p25.f006'))
        self.assertTrue(b.ecmwf_url(b.ECMWF_ROOTS[0], self.run, 144).endswith('/20261212/06z/ifs/0p25/oper/20261212060000-144h-oper-fc.grib2'))

    def test_grid_index_matches_published_coordinates(self):
        g = ec.codes_grib_new_from_samples('regular_ll_sfc_grib2')
        try:
            ec.codes_set_long(g, 'Ni', 1440)
            ec.codes_set_long(g, 'Nj', 721)
            for k, v in {'latitudeOfFirstGridPointInDegrees': 90, 'latitudeOfLastGridPointInDegrees': -90,
                         'longitudeOfFirstGridPointInDegrees': 0, 'longitudeOfLastGridPointInDegrees': 359.75,
                         'iDirectionIncrementInDegrees': .25, 'jDirectionIncrementInDegrees': .25}.items():
                ec.codes_set_double(g, k, v)
            ec.codes_set_long(g, 'jScansPositively', 0)
            ec.codes_set_values(g, np.zeros(1440 * 721))
            ix = b.coords_for(g)
            a = np.asarray(ec.codes_get_array(g, 'latitudes'))[ix].reshape(21, 56)
            x = np.asarray(ec.codes_get_array(g, 'longitudes'))[ix].reshape(21, 56)
            np.testing.assert_equal(a[:, 0], b.LATS)
            np.testing.assert_equal((x[0] + 180) % 360 - 180, b.LONS)
        finally:
            ec.codes_release(g)

    def test_reject_invalid_binary(self):
        with self.assertRaisesRegex(b.BadData, 'invalid GRIB2 header'):
            b.decode(b'not GRIB2', 'gfs', self.run, 24)
        with self.assertRaisesRegex(b.BadData, 'missing'):
            b.decode(b'', 'gfs', self.run, 24)

    def test_retain_last_good_without_relabelling(self):
        with patch.object(b, 'last_good', return_value={'run_utc': b.z(self.run)}), patch.object(b, 'check_snapshot', return_value=self.run), patch.object(b, 'build', side_effect=b.BadData('bad source')) as provider:
            payload, fresh = b.update('gfs', self.run + timedelta(hours=13), None, b.HOURS)
        self.assertFalse(fresh)
        self.assertEqual(payload['run_utc'], b.z(self.run))
        self.assertEqual(provider.call_count, 2)

    def test_gfs_prefers_cumulative_precip_over_interval(self):
        class Inv:
            text = '\n'.join([f'{i}:0:d=2026121206:{field}:24 hour fcst:' for i, field in enumerate(['TMP:2 m above ground', 'UGRD:10 m above ground', 'VGRD:10 m above ground', 'PRMSL:mean sea level'], 1)] + ['5:500:d=2026121206:APCP:surface:18-24 hour acc fcst:', '6:550:d=2026121206:APCP:surface:0-1 day acc fcst:', '7:700:d=2026121206:OTHER:surface:24 hour fcst:'])
        with patch.object(b, 'get', return_value=Inv()):
            spans = b.gfs_index('index', self.run, 24)
        self.assertIn((550, 699), spans)
        self.assertNotIn((500, 549), spans)


if __name__ == '__main__':
    unittest.main()
