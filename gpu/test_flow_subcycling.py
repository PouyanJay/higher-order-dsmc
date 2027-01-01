"""Deterministic tests of the shared flow planner. Run with python3 gpu/test_flow_subcycling.py."""

import math
import unittest

import flow
from flow_backends import FlowCpu, KEPT


def fixture(name="hdsmc-3", way="slots", zeta=0.4, averaged=0):
    gap = flow.gas_of_two_temperatures(1, 2, 32, zeta)
    gap.flies = False
    gap.averaged = averaged
    backend = FlowCpu(gap.particles)
    f = flow.Flow(backend, gap, name, seed=11, how=way)
    backend.starts[:] = [0, 64, 64]  # one dense cell and one empty cell
    return f


class Subcycling(unittest.TestCase):
    def test_equivalent_to_explicit_parts(self):
        reference = fixture("hdsmc-3-2")
        reference.step()
        self.assertEqual(reference.counted()["steps_with_extra_substeps"], 0)
        for way in ("slots", "packed", "cells", "tested", "unwaited"):
            with self.subTest(way=way):
                f = fixture()
                f.scheme.by = way
                f.scheme.budget = 300
                f.step()
                self.assertEqual(f.counted()["max_substeps"], 2)
                self.assertEqual(f.counted()["steps_with_extra_substeps"], 1)
                self.assertEqual(f.counted()["over_the_longest_step"], 0)
                self.assertEqual(bytes(f.backend.kept), bytes(reference.backend.kept))
                self.assertEqual(bytes(f.backend.velocities), bytes(reference.backend.velocities))

    def test_exact_endpoints_and_next_float(self):
        for name in ("nanbu", "hdsmc-2", "hdsmc-3", "stages-2", "stages-3"):
            f = fixture(name)
            b = f.backend
            b.starts[:] = [0, 33, 64]
            limit = flow.longest_step(name)
            for count in (1, 2, 4):
                b.scheme[1] = count * limit / 32
                self.assertEqual(b.required_parts(), count)
                b.scheme[1] = math.nextafter(b.scheme[1], math.inf)
                self.assertEqual(b.required_parts(), count + 1)

    def test_density_falls_and_requested_minimum_is_respected(self):
        f = fixture("hdsmc-3-2", zeta=0.8)
        f.step()
        self.assertEqual(f.backend.active_parts, 4)
        residuals = bytes(f.backend.kept)
        f.backend.starts[:] = [0, 32, 64]
        self.assertEqual(f.backend.required_parts(), 2)
        self.assertEqual(bytes(f.backend.kept), residuals)
        f.step()
        self.assertEqual(f.backend.active_parts, 2)
        self.assertEqual(f.counted()["steps_with_extra_substeps"], 1)
        self.assertEqual(f.counted()["over_the_longest_step"], 0)
        f = fixture("hdsmc-3-6")
        f.step()
        self.assertEqual(f.backend.active_parts, 6)

    def test_averaging_and_cell_volume(self):
        f = fixture(averaged=200)
        b = f.backend
        self.assertEqual(b.required_parts(), 2)  # n exceeds the running mean
        b.kept[7] = 90
        b.kept[KEPT + 7] = 200  # empty or singleton cells have no pairs
        b.starts[:] = [0, 63, 64]
        self.assertEqual(b.required_parts(), 3)
        f.step()
        self.assertEqual(f.counted()["over_the_longest_step"], 0)
        f = fixture()
        b = f.backend
        b.starts[:] = [0, 32, 64]
        numbers = list(b.scheme)
        numbers[16] = -1  # prescribed cell volume ratios
        b.set_scheme(numbers + [1.0, 3.0])
        self.assertEqual(b.required_parts(), 3)

    def test_invalid_inputs_and_bird(self):
        for name in ("hdsmc-3-0", "hdsmc-0", "hdsmc-3-1073741824"):
            with self.assertRaises(ValueError):
                fixture(name)
        with self.assertRaises(ValueError):
            fixture(averaged=0.5)
        f = fixture()
        for value in (-1, math.inf, math.nan, 1e30):
            f.backend.scheme[1] = value
            with self.assertRaises(ValueError):
                f.scheme.collide(1)
        f = fixture("bird-cells")
        f.step()
        self.assertNotIn("max_substeps", f.counted())


if __name__ == "__main__":
    unittest.main()
