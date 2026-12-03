"""Execute today's binary and read back its Gaussian matrix records.

Run `make test`; NumPy is required. All outputs use disposable directories.
These tests complement (and do not rely on) the archived Gaussian CAP logs.
"""
from pathlib import Path
import os
import math
import re
import subprocess
import tempfile
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ENV = dict(os.environ, OMP_NUM_THREADS='2', MKL_NUM_THREADS='1', OMP_DYNAMIC='FALSE')


def record(directory, name):
    matrix = next(Path(directory).glob('CAP_*.mat'))
    subprocess.run([str(ROOT/'tests/read_cap'), str(matrix), name],
                   cwd=directory, env=ENV, stdout=subprocess.DEVNULL, check=True)
    return np.loadtxt(Path(directory)/'record.txt', skiprows=1, ndmin=2)


def run_case(stem, angular=590, radial=200, extent=24, extra=(), threads=2,
             use_list=True, use_grid_file=True, default_rcut=True):
    with tempfile.TemporaryDirectory(prefix='cap-test-') as td:
        d = Path(td)
        mat_path = ROOT/f'tests/gaussian/{stem}.mat'
        if use_list:
            (d/'input.list').write_text(f'1\n{mat_path}\n')
            input_args = ['-f', 'input.list']
        else:
            input_args = [str(mat_path)]
        grid_args = ['--lebedev_grid', str(ROOT/f'lebedev/lebedev_{angular}.txt')] if use_grid_file else []
        extent_args = ['--r_max', str(extent)] if extent is not None else []
        extra_list = list(extra)
        if default_rcut and '--r_cut' not in extra_list and '--auto_rcut' not in extra_list and '--unit_potential' not in extra_list:
            extra_list = ['--r_cut', '3', *extra_list]
        result = subprocess.run([str(ROOT/'noCAPs2withCAPs'), *input_args,
            *grid_args, '--n_lebedev', str(angular), '--n_radial', str(radial),
            *extent_args, '--validate', *extra_list],
            cwd=d, env=dict(ENV, OMP_NUM_THREADS=str(threads)),
            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        if result.returncode:
            raise AssertionError(result.stdout)
        mats = list(d.glob('CAP_*.mat'))
        if len(mats) != 1:
            raise AssertionError(f'Expected 1 CAP matrix, got {[p.name for p in mats]}\n{result.stdout}')
        if '--output' in extra_list:
            expected = extra_list[extra_list.index('--output') + 1]
            if mats[0].name != expected:
                raise AssertionError(f'Expected {expected}, got {mats[0].name}')
        elif '--r_cut' in extra_list:
            cutoff = float(extra_list[extra_list.index('--r_cut') + 1])
            radius = f'{cutoff:.6f}'.rstrip('0').rstrip('.')
            expected = f'CAP_{stem}_rcut_{radius}.mat'
            if mats[0].name != expected:
                raise AssertionError(f'Expected {expected}, got {mats[0].name}')
        # Verify APO Vector was completely removed from both stdout and matrix file.
        if 'APO' in result.stdout:
            raise AssertionError(f'Unexpected APO output in log:\n{result.stdout}')
        overlap_error = float(re.search(r'max \|S_num - S_analytical\|\s*=\s*(\S+)', result.stdout)[1])
        records = {name: record(d, name) for name in [
            'numerical overlap',
            'Complex Absorbing Potential',
            'Alpha Complex Absorbing Potential',
            'Beta Complex Absorbing Potential',
        ]}
        return records, overlap_error, result.stdout


class ExecutableTests(unittest.TestCase):
    def test_output_override(self):
        records, error, _ = run_case('h_uhf', extra=['--output', 'CAP_custom.mat'])
        self.assertLess(error, 1e-8)
        self.assertTrue(np.isfinite(records['Complex Absorbing Potential']).all())

    def test_direct_mat_and_auto_parameters(self):
        # Run with direct .mat path, no --lebedev_grid, no --r_min/--r_max/--r_cut.
        records, error, out = run_case('n2_pure', angular=590, radial=200, extent=None,
                                       use_list=False, use_grid_file=False, default_rcut=False)
        self.assertLess(error, 1e-8)
        self.assertIn('MQCPack built-in', out)
        self.assertIn('Automatic initial r_max', out)
        self.assertIn('Automatic r_cut (bohr)', out)
        w = records['Complex Absorbing Potential']
        np.testing.assert_allclose(w, w.T, atol=2e-14, rtol=0)
        self.assertGreaterEqual(np.linalg.eigvalsh(w).min(), -2e-12)
        # guess=only fixture also contains a valid initial density -> automatic r_cut works cleanly.
        _, err_fb, out_fb = run_case('he2_spdfghi_cartesian', angular=590, radial=150, extent=None,
                                     use_list=False, use_grid_file=False, default_rcut=False)
        self.assertLess(err_fb, 1e-8)
        self.assertIn('Automatic r_cut (bohr)', out_fb)

    def test_gaussian_all_shells_and_written_records(self):
        for kind in ['pure', 'cartesian']:
            with self.subTest(kind=kind):
                records, error, _ = run_case('one_center_spdfghi_'+kind, extra=['--unit_potential'])
                self.assertLess(error, 3e-12)
                s, w = records['numerical overlap'], records['Complex Absorbing Potential']
                np.testing.assert_array_equal(s, w)
                for name, a in records.items():
                    self.assertTrue(np.isfinite(a).all(), name)
                    if 'Absorbing' in name:
                        np.testing.assert_array_equal(a, w)

    def test_analytic_one_center_r_squared(self):
        for kind in ['pure', 'cartesian']:
            with self.subTest(kind=kind):
                records, _, _ = run_case('one_center_spdfghi_'+kind, extra=['--r_cut', '0'])
                s, w = records['numerical overlap'], records['Complex Absorbing Potential']
                # A normalized, uncontracted l shell has <r^2> = (l+3/2)/(2 alpha) * S_block.
                offset = 5  # contracted S (1), then SP (4)
                for l, alpha in [(2, .7), (3, .6), (4, .5), (5, .4), (6, .35)]:
                    n = 2*l + 1 if kind == 'pure' else (l + 1)*(l + 2)//2
                    expected = (np.eye(n) if kind == 'pure' else s[offset:offset+n, offset:offset+n]) * (l + 1.5)/(2*alpha)
                    np.testing.assert_allclose(w[offset:offset+n, offset:offset+n],
                                               expected, atol=3e-12, rtol=0)
                    offset += n
                self.assertGreaterEqual(np.linalg.eigvalsh(w).min(), -1e-12)

    def test_analytic_one_center_finite_onset(self):
        # Incomplete Gaussian moments J_n(c) = integral_c^inf r^n exp(-p r^2) dr.
        def moment(n, p, c):
            if n == 0: return math.sqrt(math.pi/p)*math.erfc(math.sqrt(p)*c)/2
            if n == 1: return math.exp(-p*c*c)/(2*p)
            return c**(n-1)*math.exp(-p*c*c)/(2*p) + (n-1)*moment(n-2, p, c)/(2*p)
        for kind in ['pure', 'cartesian']:
            with self.subTest(kind=kind):
                records, _, _ = run_case('one_center_spdfghi_'+kind, radial=1000,
                                         extra=['--r_cut', '3', '--smoothing_length', '0.2'])
                s, w = records['numerical overlap'], records['Complex Absorbing Potential']
                offset = 5
                for l, alpha in [(2, .7), (3, .6), (4, .5), (5, .4), (6, .35)]:
                    n = 2*l + 1 if kind == 'pure' else (l + 1)*(l + 2)//2
                    power = 2*l + 2; p = 2*alpha; c = 3
                    rad = (moment(power+2, p, c) - 2*c*moment(power+1, p, c) + c*c*moment(power, p, c))/moment(power, p, 0)
                    expected = (np.eye(n) if kind == 'pure' else s[offset:offset+n, offset:offset+n]) * rad
                    np.testing.assert_allclose(w[offset:offset+n, offset:offset+n],
                                               expected, atol=3e-7, rtol=0)
                    offset += n

    def test_vdw_shift_and_profiles(self):
        # 1) --vdw_scale 0 must reproduce unshifted Smooth Voronoi exactly.
        base, _, _ = run_case('n2_pure', angular=302, radial=150, extra=['--r_cut', '3'], use_grid_file=False)
        zero_vdw, _, _ = run_case('n2_pure', angular=302, radial=150,
                                  extra=['--r_cut', '3', '--vdw_scale', '0'], use_grid_file=False)
        np.testing.assert_allclose(zero_vdw['Complex Absorbing Potential'],
                                   base['Complex Absorbing Potential'], atol=1e-13, rtol=0)

        # 2) On one-center He (R_vdW = 1.40 / 0.52917706 bohr), --vdw_shift with r_cut=1
        #    must equal unshifted Smooth Voronoi with r_cut = 1 + R_vdW(He).
        r_vdw_he = 1.40 / 0.52917706
        shifted, _, _ = run_case('one_center_spdfghi_pure', angular=302, radial=400,
                                 extra=['--r_cut', '1', '--vdw_shift'], use_grid_file=False)
        unshifted, _, _ = run_case('one_center_spdfghi_pure', angular=302, radial=400,
                                   extra=['--r_cut', f'{1.0 + r_vdw_he:.12f}'], use_grid_file=False)
        np.testing.assert_allclose(shifted['Complex Absorbing Potential'],
                                   unshifted['Complex Absorbing Potential'], atol=1e-12, rtol=0)

        # 3) Radial profiles: cubic, quartic, power, capped, manolopoulos -> symmetric & PSD.
        for prof_args in (['--profile', 'cubic'], ['--profile', 'quartic'],
                          ['--profile', 'power', '--power', '2.5'],
                          ['--profile', 'capped', '--cap_max', '2.0'],
                          ['--profile', 'manolopoulos', '--cap_width', '12.0']):
            with self.subTest(profile=prof_args):
                rec, err, _ = run_case('n2_pure', angular=302, radial=150,
                                       extra=['--r_cut', '3', *prof_args], use_grid_file=False)
                self.assertLess(err, 5e-6)
                w = rec['Complex Absorbing Potential']
                self.assertTrue(np.isfinite(w).all())
                np.testing.assert_allclose(w, w.T, atol=2e-14, rtol=0)
                self.assertGreaterEqual(np.linalg.eigvalsh(w).min(), -1e-12)
                if '--cap_max' in prof_args:
                    # Capped profile W <= 2.0 everywhere => W <= 2.0 * S in operator sense.
                    s = rec['numerical overlap']
                    self.assertGreaterEqual(np.linalg.eigvalsh(2.0*s - w).min(), -1e-10)

    def test_mapped_radial_quadrature(self):
        mapped, err_m, out = run_case('n2_pure', angular=590, radial=300, extent=None,
                                      extra=['--mapped_radial', '--radial_scale', '2.0', '--r_cut', '3'],
                                      use_grid_file=False)
        finite, _, _ = run_case('n2_pure', angular=590, radial=600, extent=35,
                                extra=['--r_cut', '3'], use_grid_file=False)
        self.assertIn('semi-infinite mapped Gauss-Legendre', out)
        self.assertLess(err_m, 2e-8)
        np.testing.assert_allclose(mapped['Complex Absorbing Potential'],
                                   finite['Complex Absorbing Potential'], atol=1e-6, rtol=1e-6)

    def test_becke_gaussian_overlap_and_psd(self):
        for stem in ['n2_pure', 'n2_cartesian', 'n2_pure_translated_rotated',
                     'h2_pure', 'h2_cartesian', 'h2_rotated']:
            with self.subTest(stem=stem):
                records, error, _ = run_case(stem, angular=1202, radial=300, extra=['--becke_grid'])
                self.assertLess(error, 2e-8)
                w = records['Complex Absorbing Potential']
                np.testing.assert_allclose(w, w.T, atol=2e-14, rtol=0)
                self.assertGreaterEqual(np.linalg.eigvalsh(w).min(), -2e-12)

    def test_off_axis_multicenter_high_angular_momentum(self):
        for kind in ['pure', 'cartesian']:
            with self.subTest(kind=kind):
                records, error, _ = run_case('he2_spdfghi_'+kind, angular=1202, radial=300)
                # Cross-center off-diagonal overlaps expose ordering and phases.
                self.assertLess(error, 2e-11)
                self.assertGreater(np.linalg.eigvalsh(records['Complex Absorbing Potential']).min(), 0)

    def test_default_becke_and_explicit_centroid(self):
        default, _, _ = run_case('n2_pure', radial=60)
        explicit, _, _ = run_case('n2_pure', radial=60, extra=['--becke_grid'])
        centroid, _, _ = run_case('n2_pure', radial=60, extra=['--centroid_grid'])
        for name in default:
            np.testing.assert_array_equal(default[name], explicit[name])
        self.assertGreater(np.max(np.abs(default['numerical overlap'] - centroid['numerical overlap'])), 1e-5)

    def test_automatic_extent(self):
        # One-center fixture: most diffuse exponent .22 (SP), l=1.
        extent = math.sqrt(52/(2*.22))
        auto, error, _ = run_case('one_center_spdfghi_pure', extent=None, extra=['--auto_rmax'])
        manual, _, _ = run_case('one_center_spdfghi_pure', extent=extent)
        self.assertLess(error, 3e-12)
        for name in auto:
            np.testing.assert_allclose(auto[name], manual[name], atol=2e-12, rtol=0)

    def test_thread_reproducibility(self):
        one, _, _ = run_case('n2_pure', radial=100, extra=['--becke_grid'], threads=1)
        four, _, _ = run_case('n2_pure', radial=100, extra=['--becke_grid'], threads=4)
        for name in one:
            np.testing.assert_array_equal(one[name], four[name])

    def test_zero_cap_and_simpson(self):
        records, error, _ = run_case('one_center_spdfghi_pure', radial=801,
                                     extra=['--equidistant_radial', '--r_cut', '100'])
        self.assertLess(error, 1e-10)
        self.assertEqual(np.max(np.abs(records['Complex Absorbing Potential'])), 0)

    def test_bad_inputs_fail(self):
        with tempfile.TemporaryDirectory(prefix='cap-bad-') as td:
            d = Path(td)
            (d/'zero.list').write_text('0\n')
            (d/'many.list').write_text('2\nmissing.mat\nmissing2.mat\n')
            (d/'input.list').write_text(f'1\n{ROOT}/tests/gaussian/n2_pure.mat\n')
            (d/'bad.grid').write_text('nan 0 1\n'*6)
            cases = [
                ['--auto_rmax', '--r_max', '20'],
                ['--auto_rcut', '--r_cut', '3'],
                ['--mapped_radial', '--r_max', '20'],
                ['--mapped_radial', '--equidistant_radial'],
                ['--profile', 'unknown_profile'],
                ['--power', '0.5'],
                ['--cap_max', '0'],
                ['--density_tail', '0'],
                ['--r_max', 'NaN'],
                ['--smoothing_length', '0'],
                ['--r_min', '-1'],
                ['--n_radial', '1'],
                ['--n_radial'],
                ['--unknown'],
                ['-f', 'zero.list'],
                ['-f', 'many.list'],
                ['-f', 'input.list', '--lebedev_grid', 'bad.grid', '--n_lebedev', '6'],
                ['-f', 'input.list', '--lebedev_grid', str(ROOT/'lebedev/lebedev_74.txt'), '--n_lebedev', '74'],
            ]
            for args in cases:
                with self.subTest(args=args):
                    p = subprocess.run([str(ROOT/'noCAPs2withCAPs'), *args], cwd=d, env=ENV,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=15)
                    self.assertNotEqual(p.returncode, 0, p.stdout.decode(errors='replace'))
                    self.assertFalse(list(d.glob('CAP_*.mat')))


if __name__ == '__main__':
    unittest.main()
