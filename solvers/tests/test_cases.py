
# ODE SOLVER TOOLKIT - TEST CASES
# Arusha Technical College

import sympy as sp

x = sp.symbols('x')
y = sp.Function('y')

def run_tests():

    tests = [
        {
            "name": "First Order Test 1",
            "equation": sp.Eq(sp.diff(y(x), x) + 2*y(x), 0),
            "initial": {y(0): 1}
        },
        {
            "name": "First Order Test 2",
            "equation": sp.Eq(sp.diff(y(x), x) + y(x), 3),
            "initial": {y(0): 0}
        },
        {
            "name": "Second Order Test 1",
            "equation": sp.Eq(
                sp.diff(y(x), x, 2) - 3*sp.diff(y(x), x) + 2*y(x), 0
            ),
            "initial": {}
        },
        {
            "name": "Second Order Test 2",
            "equation": sp.Eq(
                sp.diff(y(x), x, 2) + 4*y(x), 0
            ),
            "initial": {}
        },
        {
            "name": "Second Order Test 3",
            "equation": sp.Eq(
                sp.diff(y(x), x, 2) - 4*sp.diff(y(x), x) + 4*y(x), 0
            ),
            "initial": {}
        },
        {
            "name": "Second Order Test 4",
            "equation": sp.Eq(
                sp.diff(y(x), x, 2) + 3*sp.diff(y(x), x) + 2*y(x), 2
            ),
            "initial": {y(0): 0, sp.diff(y(x), x).subs(x, 0): 0}
        }
    ]

    print("\nODE SOLVER TOOLKIT - TEST RESULTS")
    print("="*65)

    passed = 0

    for test in tests:

        try:
            solution = sp.dsolve(
                test["equation"],
                y(x),
                ics=test["initial"] if test["initial"] else None
            )

            residual = sp.simplify(
                test["equation"].lhs.subs(
                    y(x), solution.rhs
                ) - test["equation"].rhs
            )

            # Verify derivatives after substitution
            expression = solution.rhs

            lhs = test["equation"].lhs.subs(
                y(x), expression
            )

            lhs = lhs.doit()

            result = sp.simplify(lhs - test["equation"].rhs)

            status = "PASS" if result == 0 else "FAIL"

            if status == "PASS":
                passed += 1

            print(f"\nTest: {test['name']}")
            print("Expected/Program solution:")
            sp.pprint(solution)
            print("Verification:", result)
            print("Status:", status)

        except Exception as error:
            print(f"\nTest: {test['name']}")
            print("Status: FAIL")
            print("Error:", error)

    print("\n" + "="*65)
    print(f"TOTAL TESTS: {len(tests)}")
    print(f"PASSED: {passed}")
    print(f"FAILED: {len(tests)-passed}")

if __name__ == "__main__":
    run_tests()