"""Decision-tool tests for strict crossovers, numerical budgets and measured batches."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from image_choice import compare, faster_batches, forward_model


class Crossover(unittest.TestCase):
    def test_integer_boundaries_and_equal_costs(self):
        base = {"first_ns": 100, "reuse_ns": 20}
        for first, warm, expected in [
            (120, 10, {"from": 4, "through": None}), (119, 10, {"from": 3, "through": None}),
            (80, 30, {"from": 1, "through": 2}), (79, 30, {"from": 1, "through": 3}),
            (99, 20, {"from": 1, "through": None}), (100, 20, None), (110, 30, None),
        ]:
            with self.subTest(first=first, warm=warm):
                self.assertEqual(faster_batches({"first_ns": first, "reuse_ns": warm}, base), expected)

    def test_forward_only_floor(self):
        hybrid = {"reuse_ns": 100, "forward_fraction": 0.6}
        self.assertIsNone(forward_model(hybrid, {"reuse_ns": 40})["forward_speedup_to_tie"])
        self.assertEqual(forward_model(hybrid, {"reuse_ns": 70})["forward_speedup_to_tie"], 2.0)

    def test_payload_cap_and_observed_batches_are_independent_of_rss_and_model(self):
        mib = 1024**2
        row = {
            "side": 32, "kernel": 5, "fft_side": 16, "method": "radix2",
            "first_ns": 200, "reuse_ns": 100, "first_batch_ns": [200, 310, 535, 811],
            "explicit_bytes": mib, "rss_peak_bytes": 8 * mib,
        }
        rows = [row, {**row, "fft_side": 32, "explicit_bytes": mib + 1, "reuse_ns": 20}]
        within = compare(rows, 32, 5, cap_mib=1, images=4)["ranked"]
        self.assertEqual([r["fft_side"] for r in within], [16])
        self.assertEqual(within[0]["cost_ms"], 500 / 1e6)
        self.assertEqual(within[0]["observed_batch_ms"], 535 / 1e6)
        self.assertIsNone(compare(rows, 32, 5, images=3)["ranked"][0]["observed_batch_ms"])
        self.assertEqual(compare(rows, 32, 5, cap_mib=0)["ranked"], [])


if __name__ == "__main__":
    unittest.main()
