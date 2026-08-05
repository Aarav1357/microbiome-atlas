import unittest
from microbiome_atlas.core import bray_curtis, shannon, simpson


class EcologyTests(unittest.TestCase):
    def test_diversity_of_even_community(self):
        community = {"a": 1, "b": 1}
        self.assertAlmostEqual(shannon(community), 0.693147, places=5)
        self.assertAlmostEqual(simpson(community), 0.5)

    def test_bray_curtis_bounds(self):
        self.assertEqual(bray_curtis({"a": 1}, {"a": 5}), 0.0)
        self.assertEqual(bray_curtis({"a": 1}, {"b": 1}), 1.0)


if __name__ == "__main__":
    unittest.main()
