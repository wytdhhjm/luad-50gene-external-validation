"""Check bounds by direct pair counting, outcome enumeration and exhaustive lists."""
import csv
import itertools as it
from pathlib import Path
from random import Random
import unittest
import bounds


def direct_auc(p, target):
    cases = [risk for risk, value in zip(p, target) if value]
    controls = [risk for risk, value in zip(p, target) if not value]
    return sum((c > s) + 0.5*(c == s) for c in cases for s in controls) / (
        len(cases)*len(controls))


def possible_lists(p, k):
    # Every selected value must be at least as large as every omitted value.
    indices = set(range(len(p)))
    return [s for s in it.combinations(indices, k)
            if min(p[i] for i in s) >= max((p[j] for j in indices-set(s)), default=-1)]


class TestBounds(unittest.TestCase):
    def compare(self, a, b, y, k):
        unknown = [i for i, v in enumerate(y) if v is None]
        la, lb = possible_lists(a, k), possible_lists(b, k)
        auc, brier, gains = [], [], []
        for completed in it.product((0, 1), repeat=len(unknown)):
            target = list(y)
            for i, status in zip(unknown, completed):
                target[i] = status
            auc.append(direct_auc(b, target)-direct_auc(a, target))
            brier.append(sum((v-s)**2-(u-s)**2 for u, v, s in zip(a, b, target))/len(y))
            ca = [sum(target[i] for i in mask) for mask in la]
            cb = [sum(target[i] for i in mask) for mask in lb]
            gains.extend(v-u for u in ca for v in cb)
        actual = bounds.assignment_bounds(a, b, y)
        for key, values in (("auc", auc), ("brier", brier)):
            self.assertAlmostEqual(actual[key+"_min"], min(values), places=12)
            self.assertAlmostEqual(actual[key+"_max"], max(values), places=12)
        lists = bounds.list_bounds(a, b, y, k)
        self.assertEqual(lists["list_pairs"], len(la)*len(lb))
        self.assertEqual((lists["gain_min"], lists["gain_max"]), (min(gains), max(gains)))

    def test_synthetic(self):
        path = Path(__file__).with_name("synthetic.csv")
        with path.open() as source:
            rows = list(csv.DictReader(source))
        a, b = ([float(r[key]) for r in rows] for key in ("clinical", "ridge"))
        self.compare(a, b, [1, None, 0, 1, None, 0, 0, None, 1, 0, 0, 0], 3)
        result = bounds.evaluate(path, "example")
        self.assertEqual(tuple(result[k] for k in ("n", "observed_deaths", "unknown",
                         "alive_last_seen_at_36", "gain_min", "gain_max")), (12, 3, 3, 1, 0, 2))
        self.assertAlmostEqual(result["auc_max"], 0.125)
        self.assertAlmostEqual(result["brier_min"], -0.0585416667)

    def test_both_cutoffs_tied(self):
        self.compare([1, 1, 1, 0.2, 0.2], [0.5, 0.7, 0.5, 0.5, 0.5],
                     [None, 1, 0, 1, None], 2)

    def test_small_samples(self):
        rng = Random(429)
        for n in range(3, 9):
            for _ in range(30):
                a, b = ([rng.randint(0, 4)/4 for i in range(n)] for j in range(2))
                y = [0, 1]+rng.choices([None, None, 0, 1], k=n-2)
                self.compare(a, b, y, rng.randint(1, n))

    def test_invalid_data(self):
        for p in (float("nan"), float("inf"), -1, 1.1):
            with self.assertRaises(ValueError):
                bounds.assignment_bounds([0, p], [0, 1], [0, 1])
        with self.assertRaises(ValueError):
            bounds.assignment_bounds([0, 1], [0, 1], [None, 1])


if __name__ == "__main__":
    unittest.main()
