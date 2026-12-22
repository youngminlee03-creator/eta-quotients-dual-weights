"""Recompute the two tables and verify the counts and cusp-order checks."""

import csv
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent


def run_script(name, *args):
    result = subprocess.run(
        [sys.executable, str(HERE / name), *map(str, args)],
        capture_output=True, text=True, check=False
    )
    if result.returncode:
        raise AssertionError(f"{name} failed\n{result.stdout}\n{result.stderr}")
    return result.stdout


def records(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


class Reproduce(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.out = Path(temp.name)
        run_script("classify.py", "--out", cls.out)
        cls.counts = [
            {name: int(value) for name, value in row.items()}
            for row in records(cls.out / "counts.csv")
        ]
        cls.solutions = records(cls.out / "solutions.csv")

    def test_tables(self):
        # A Git checkout may convert CRLF to LF. Compare all other text exactly.
        for name in ("counts.csv", "solutions.csv"):
            with self.subTest(name=name):
                self.assertEqual((self.out / name).read_text(encoding="utf-8"),
                                 (HERE / name).read_text(encoding="utf-8"))

    def test_ranges(self):
        # Rows of the manuscript's successive-counts table, including both
        # sides of 36 and 1000. The final group counts N=4 for each k.
        groups = [
            ((1,), 1, 36, (18, 18, 879, 203, 203)),
            ((1,), 37, 999, (48, 38, 8367, 0, 0)),
            ((1,), 1000, 25200, (19, 4, 745, 0, 0)),
            ((2,), 1, 25200, (4, 4, 37, 4, 4)),
            ((3, 4, 5), 1, 25200, (3, 3, 4, 0, 0)),
        ]
        self.assertEqual(len(self.counts), 92)
        self.assertEqual(len({(r["k"], r["N"]) for r in self.counts}), 92)
        self.assertEqual(len({r["N"] for r in self.counts}), 86)
        for ks, lo, hi, expected in groups:
            rows = [r for r in self.counts if r["k"] in ks and lo <= r["N"] <= hi]
            actual = (len(rows), sum(r["odd_supports"] > 0 for r in rows),
                      sum(r["patterns"] for r in rows), sum(r["lines"] for r in rows),
                      sum(r["solutions"] for r in rows))
            with self.subTest(k=ks, lo=lo, hi=hi):
                self.assertEqual(actual, expected)
        self.assertEqual({r["N"] for r in self.counts if r["k"] == 2}, {2, 4, 6, 12})
        self.assertEqual({(r["k"], r["N"]) for r in self.counts if r["k"] > 2},
                         {(3, 4), (4, 4), (5, 4)})

    def test_large_levels(self):
        actual = {
            r["N"]: (r["odd_supports"], r["patterns"], r["max_dimension"])
            for r in self.counts if r["N"] >= 1000 and r["odd_supports"]
        }
        self.assertEqual(actual, {
            1008: (2, 0, 0), 1200: (4, 16, 10),
            1800: (2, 666, 11), 3600: (2, 63, 12)
        })

    def test_solutions(self):
        first = {4: 3, 6: 10, 8: 4, 9: 1, 12: 100, 16: 4, 18: 12,
                 20: 12, 24: 32, 36: 25}
        expected = {(1, level): count for level, count in first.items()}
        expected.update({(2, 2): 2, (2, 4): 2})
        actual = Counter((int(r["k"]), int(r["N"])) for r in self.solutions)
        self.assertEqual(dict(actual), expected)
        self.assertEqual(len(self.solutions), 207)
        for r in self.counts:
            self.assertEqual(r["solutions"], actual[r["k"], r["N"]])
        for r in self.solutions:
            if r["k"] == "1":
                self.assertGreater(next(x for x in map(int, r["r"].split()) if x), 0)

    def test_table_2_index(self):
        links = records(HERE / "aygin_toh_index.csv")
        first = {i for i, s in enumerate(self.solutions, 1) if s["k"] == "1"}
        self.assertEqual(len(links), len(first))
        self.assertEqual({int(r["solution_row"]) for r in links}, first)
        self.assertEqual(len({(r["N"], r["AT_label"]) for r in links}), 203)
        for r in links:
            s = self.solutions[int(r["solution_row"]) - 1]
            self.assertEqual(s["N"], r["N"])
            self.assertNotEqual(int(r["power"]), 0)
            self.assertEqual(Fraction(r["computed_log_constant"]),
                             int(r["power"]) * Fraction(s["C"]))

    def test_cusp_orders(self):
        report = run_script("check_cusps.py", self.out / "solutions.csv")
        self.assertIn("Verified 207 identities", report)
        self.assertIn("modularity, cusp orders and leading terms", report)


if __name__ == "__main__":
    unittest.main(verbosity=2)
