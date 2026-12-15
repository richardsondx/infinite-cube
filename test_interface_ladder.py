import copy
import unittest

from interface_ladder import KIND, compare


def record(seed, extent, block, width, a, beta):
    return {
        "kind": KIND, "seed": seed, "beta": beta,
        "geometry": {"shape": [extent] * 4, "block": [block] * 4,
                     "spacing": a, "width": width,
                     "window_block_owners": [[0, 0, 0, 0], [0, 1, 0, 0]]},
        "registry": ["left_loop", "right_loop"],
        "measurement": "synthetic-empirical-fixture",
        "conditioning": "periodic-window",
        "G": [[1, 0], [0, 1]], "D": [[1, 0.2], [0.2, 0.5]],
        "analysis": {"candidate": [0, 1]},
    }


class LadderTest(unittest.TestCase):
    def setUp(self):
        self.a = record(1, 4, 1, 1, "1", 0)
        self.b = record(2, 8, 2, 2, "1/2", 0.4)
        self.b["analysis"]["candidate"] = [1, 0]

    def test_refinement_uses_frozen_direction_despite_new_candidate(self):
        result = compare([self.a, self.b], "refinement")
        self.assertEqual(result["continuum_conclusion"], "not evaluated")
        self.assertEqual(result["frozen_candidate"], [0, 1])
        np = [x["frozen_candidate_ratio"] for x in result["records"]]
        self.assertEqual(np, [0.5, 0.5])
        self.assertEqual(result["records"][1]["nominal_physical_loop_side"], "1")
        self.assertLess(result["records"][1]["holdout_span_minimum_descriptive"], 0.5)

    def test_volume(self):
        b = record(2, 8, 1, 1, "1", 0)
        self.assertEqual(compare([self.a, b], "volume")["mode"], "volume")
        b["beta"] = 1
        with self.assertRaisesRegex(ValueError, "fixed spacing/coupling"):
            compare([self.a, b], "volume")

    def test_refuses_unmatched_scale_or_reordered_data(self):
        with self.assertRaises(ValueError):
            compare([self.b, self.a], "refinement")
        self.b["geometry"]["width"] = 1
        with self.assertRaisesRegex(ValueError, "loop side"):
            compare([self.a, self.b], "refinement")

    def test_refuses_registry_changed_protocol_and_seed_reuse(self):
        for key, value in [("registry", ["right_loop", "left_loop"]),
                           ("seed", 1), ("measurement", "new"),
                           ("conditioning", "pin-specific")]:
            with self.subTest(key=key):
                b = copy.deepcopy(self.b)
                b[key] = value
                with self.assertRaises(ValueError):
                    compare([self.a, b], "refinement")

    def test_refuses_near_null_even_if_candidate_is_visible(self):
        self.b["G"] = [[1, 1], [1, 1]]
        with self.assertRaisesRegex(ValueError, "near-null"):
            compare([self.a, self.b], "refinement")

    def test_refuses_indefinite_D(self):
        self.b["D"] = [[1, 2], [2, 0.5]]
        with self.assertRaisesRegex(ValueError, "positive semidefinite"):
            compare([self.a, self.b], "refinement")

    def test_refuses_unmatched_windows(self):
        self.b["geometry"]["window_block_owners"] = [[0, 0, 0, 0], [0, 0, 1, 0]]
        with self.assertRaisesRegex(ValueError, "window owners"):
            compare([self.a, self.b], "refinement")


if __name__ == "__main__":
    unittest.main()
