
import sympy as sp
import unittest

x = sp.symbols('x')
t = sp.symbols('t')

class TestODESolvers(unittest.TestCase):

    def test_first_order_1(self):
        y = 3 - 2 * sp.exp(-2*x)
        residual = sp.diff(y, x) + 2*y - 6
        self.assertEqual(sp.simplify(residual), 0)

    def test_first_order_2(self):
        y = 3 * sp.exp(x**2)
        residual = sp.diff(y, x) - 2*x*y
        self.assertEqual(sp.simplify(residual), 0)

    def test_second_order_distinct(self):
        equation = sp.Symbol('r')**2 - 3*sp.Symbol('r') + 2
        self.assertEqual(sp.solve(equation), [1, 2])

    def test_second_order_repeated(self):
        r = sp.Symbol('r')
        equation = r**2 - 4*r + 4
        self.assertEqual(sp.solve(equation), [2])

    def test_newton_cooling(self):
        k = sp.log(sp.Rational(13, 7)) / 10
        temperature = 25 + 65 * sp.exp(-k*30)
        self.assertAlmostEqual(float(temperature), 35.15, delta=0.02)

    def test_laplace_solution(self):
        y = 1 - 2*sp.exp(-t) + sp.exp(-2*t)
        residual = sp.diff(y, t, 2) + 3*sp.diff(y, t) + 2*y - 2
        self.assertEqual(sp.simplify(residual), 0)

if __name__ == "__main__":
    unittest.main()
