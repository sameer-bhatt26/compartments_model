"""Loading checks plus headless regression checks of the legacy solver."""

import ast
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np
from scipy.integrate import odeint

from internal.initial_amounts import convert_mass, split_initial_mass


MODEL_PATH = Path(__file__).resolve().parents[1] / 'internal' / 'model.py'


def load_function(name, namespace):
    # The legacy module opens Tk at import time. Compile the actual function
    # without executing its GUI setup, so these checks also run without a display.
    tree = ast.parse(MODEL_PATH.read_text())
    function = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
    exec(compile(ast.Module(body=[function], type_ignores=[]), str(MODEL_PATH), 'exec'), namespace)
    return namespace[name]


class InitialAmountsTests(unittest.TestCase):
    def test_project_loading(self):
        free, bound = split_initial_mass(120)
        self.assertAlmostEqual(free, 103.344)
        self.assertAlmostEqual(bound, 16.656)
        self.assertAlmostEqual(free + bound, 120)

    def test_mass_conversion_preserves_loading(self):
        # These two output conversions were incorrect for bound mass upstream.
        for unit, expected in [('mg', 120000), ('kg', 0.12)]:
            total = convert_mass(120, 'g', unit)
            self.assertAlmostEqual(total, expected)
            free, bound = split_initial_mass(total)
            self.assertAlmostEqual(free + bound, total)
            self.assertAlmostEqual(bound / total, 0.1388)
        self.assertAlmostEqual(convert_mass(120, 'ug', 'g'), 0.00012)

    def test_endpoints_and_invalid_loading(self):
        self.assertEqual(split_initial_mass(120, 0), (120, 0))
        self.assertEqual(split_initial_mass(120, 1), (0, 120))
        for total in [0, -1, float('nan'), float('inf')]:
            with self.subTest(total=total), self.assertRaises(ValueError):
                split_initial_mass(total)
        for fraction in [-0.01, 1.01, float('nan'), float('inf')]:
            with self.subTest(fraction=fraction), self.assertRaises(ValueError):
                split_initial_mass(120, fraction)

    def test_invalid_inputs_stop_calculation(self):
        ns = {name: Mock() for name in ['define_params', 'regression', 'show_results']}
        ns['check'] = Mock(return_value=False)
        load_function('run_calculation', ns)()
        for name in ['define_params', 'regression', 'show_results']:
            ns[name].assert_not_called()


class SolverLoadingTests(unittest.TestCase):
    def simulate(self, geometry, distributed, bound_fraction):
        free, bound = split_initial_mass(120, bound_fraction)
        flag = lambda value: SimpleNamespace(get=lambda: value)
        ns = dict(
            np=np, odeint=odeint, R0=1.0, N=4, h=2.0, slab_area=3.0,
            mass=120.0, mass_free=free, mass_bound=bound, count=2,
            t0=0.0, tm=0.1, ti=100, tolerance=0.01, SD=0.1, bins=2,
            geometry=geometry, define_functions=True,
            use_distribution=flag(distributed), enter_experimental_data=flag(False),
        )
        calculate = load_function('calculate', ns)
        # Fixed radii make distribution comparisons reproducible.
        with patch.object(np.random, 'normal', return_value=np.array([0.9, 1.1])):
            calculate(None, 0.01, 0.0)
        return ns

    def test_only_free_fraction_diffuses_in_every_solver_branch(self):
        cases = [('slab', False), ('cylinder', False), ('sphere', False),
                 ('cylinder', True), ('sphere', True)]
        for geometry, distributed in cases:
            with self.subTest(geometry=geometry, distributed=distributed):
                all_free = self.simulate(geometry, distributed, 0)
                project = self.simulate(geometry, distributed, 0.1388)
                all_bound = self.simulate(geometry, distributed, 1)
                self.assertGreater(all_free['Q1'][-1], 0)
                np.testing.assert_allclose(project['Q1'], 0.8612 * all_free['Q1'], rtol=1e-5)
                np.testing.assert_allclose(all_bound['Q1'], 0, atol=1e-12)
                radius = project['R0']
                volume = {'slab': 3 * radius, 'cylinder': np.pi * radius**2 * 2,
                          'sphere': 4 * np.pi * radius**3 / 3}[geometry]
                np.testing.assert_allclose(project['solver'][0] * volume, 103.344)


if __name__ == '__main__':
    unittest.main()
