"""Run-level averaging and omission range display for the offline report."""
import unittest

from pair_report import sensitivity_table


class PairReportTest(unittest.TestCase):
    def test_equal_run_weights_and_extreme_omissions(self):
        runs = [("A", 1), ("A", 2), ("B", 1), ("B", 2)]
        data = {key: {4: {"n": n, "percent": v}} for key, n, v in zip(
            runs, (3000, 10, 200, 4), (0, 100, 20, 50))}
        table = sensitivity_table([4], ["A", "B"], runs, data)
        self.assertIn("<td>50.0%</td><td>35.0%</td><td>+15.0</td>", table)
        self.assertIn("<td>-50.0 to +80.0</td>", table)

    def test_omission_range_absent_for_single_run_group(self):
        runs = [("A", 1), ("B", 1), ("B", 2)]
        data = {key: {4: {"percent": 100}} for key in runs}
        table = sensitivity_table([4], ["A", "B"], runs, data)
        self.assertEqual(table.count("<td>"), 3)
        self.assertIn("<td>+0.0</td></tr>", table)


if __name__ == "__main__":
    unittest.main()
