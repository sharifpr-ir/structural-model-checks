import unittest

from checks import results


class ExactAnswers(unittest.TestCase):
    def test_every_check(self):
        rows = list(results())
        self.assertEqual(len(rows), 23)
        for number, title, quantity, exact, computed in rows:
            with self.subTest(check=number, structure=title, quantity=quantity):
                self.assertAlmostEqual(computed / exact, 1, delta=1e-3)


if __name__ == "__main__":
    unittest.main()
