import unittest

import numpy as np

import layercut as lc


class Agreement(unittest.TestCase):
    def setUp(self):
        self.ct = np.full((8, 19, 23), 60, np.uint8)
        self.labels = np.ones_like(self.ct)
        self.labels[2:6, 7, 7:13] = 2
        self.labels[2, 8, 7:13] = 0
        self.ct[3, 6:14, 8:12] = 250
        self.marks = np.zeros_like(self.ct, dtype=bool)
        self.marks[1, 4:10, 5:10] = True
        self.marks[5, 8:12, 7:15] = True
        self.marks[6, 4:7, 1:5] = True

    def test_vote_rules_and_axis_order(self):
        guided = lc.interpolate(self.ct, self.labels, self.marks)
        linear = lc.interpolate(self.ct, self.labels, self.marks, method="linear")
        nearest = self.marks.copy()
        nearest[2:4] = self.marks[1]
        nearest[4] = self.marks[5]
        votes = np.stack((guided, linear, nearest & (self.labels == 1))).sum(axis=0)
        self.assertTrue((votes == 2).any())
        for method, required in [("majority", 2), ("unanimous", 3)]:
            for i, axis in enumerate("zyx"):
                args = [np.moveaxis(a, 0, i) for a in (self.ct, self.labels, self.marks)]
                actual = np.moveaxis(lc.vote(*args, axis=axis, method=method), i, 0)
                np.testing.assert_array_equal(actual, votes >= required)
                np.testing.assert_array_equal(actual[[1,5,6]], self.marks[[1,5,6]])
                self.assertTrue(np.all(self.labels[actual] == 1))
                self.assertFalse(actual[[0,7]].any())

    def test_malformed_inputs(self):
        with self.assertRaises(ValueError):
            lc.vote(self.ct, self.labels, self.marks, method="best")
        with self.assertRaises(ValueError):
            lc.vote(self.ct, self.labels, np.zeros_like(self.marks))
        self.marks[2, 7, 10] = True
        with self.assertRaises(ValueError):
            lc.vote(self.ct, self.labels, self.marks)
