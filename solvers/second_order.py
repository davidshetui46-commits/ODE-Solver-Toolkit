
# SECOND ORDER DIFFERENTIAL EQUATION SOLVER
# ODE Solver Toolkit
# Arusha Technical College

import sympy as sp

# Define mathematical symbols
x = sp.symbols('x')
r = sp.symbols('r')

y = sp.Function('y')


def solve_second_order(a, b, c, forcing=0, test_name=""):
    """
    Solve a second-order differential equation:

    a*y'' + b*y' + c*y = f(x)

    Find characteristic roots, identify their type,
    calculate the general solution and verify it.
    """

    print("\n" + "=" * 65)
    print("SECOND ORDER DIFFERENTIAL EQUATION SOLVER")
    print("=" * 65)

    try:
        # Convert coefficients into SymPy expressions
        a = sp.sympify(a)
        b = sp.sympify(b)
        c = sp.sympify(c)
        forcing = sp.sympify(forcing)

        # Validate leading coefficient
        if a == 0:
            print("ERROR: Coefficient 'a' cannot be zero.")
            return

        # Construct differential equation
        equation = sp.Eq(
            a * sp.diff(y(x), x, 2)
            + b * sp.diff(y(x), x)
            + c * y(x),
            forcing
        )

        print(f"\nTest: {test_name}")
        print("\n1. DIFFERENTIAL EQUATION:")
        sp.pprint(equation)

        # Construct characteristic equation
        characteristic = a*r**2 + b*r + c

        print("\n2. CHARACTERISTIC EQUATION:")
        sp.pprint(sp.Eq(characteristic, 0))

        # Calculate roots
        roots = sp.solve(characteristic, r)

        print("\n3. CHARACTERISTIC ROOTS:")
        sp.pprint(roots)

        # Calculate discriminant
        discriminant = sp.simplify(b**2 - 4*a*c)

        print("\n4. ROOT CLASSIFICATION:")
        print("Discriminant =", discriminant)

        if discriminant.is_positive:
            print("Case: DISTINCT REAL ROOTS")

        elif discriminant.is_zero:
            print("Case: REPEATED REAL ROOTS")

        elif discriminant.is_negative:
            print("Case: COMPLEX ROOTS")

        else:
            print("Case: ROOT TYPE COULD NOT BE DETERMINED")

        # Solve the differential equation
        general_solution = sp.dsolve(equation, y(x))

        print("\n5. GENERAL SOLUTION:")
        sp.pprint(general_solution)

        # Verify the solution
        solution = general_solution.rhs

        residual = sp.simplify(
            a * sp.diff(solution, x, 2)
            + b * sp.diff(solution, x)
            + c * solution
            - forcing
        )

        print("\n6. VERIFICATION:")
        print("Substitution result:")
        sp.pprint(residual)

        if residual == 0:
            print("\nRESULT: VERIFIED SUCCESSFULLY!")
        else:
            print("\nRESULT: VERIFICATION FAILED!")

    except Exception as error:
        print("\nERROR: Unable to solve the equation.")
        print("Details:", error)


# ==============================================
# TEST CASE 1: DISTINCT REAL ROOTS
# y'' - 3y' + 2y = 0
# ==============================================

solve_second_order(
    a=1,
    b=-3,
    c=2,
    forcing=0,
    test_name="Distinct Real Roots"
)


# ==============================================
# TEST CASE 2: REPEATED REAL ROOTS
# y'' - 4y' + 4y = 0
# ==============================================

solve_second_order(
    a=1,
    b=-4,
    c=4,
    forcing=0,
    test_name="Repeated Real Roots"
)


# ==============================================
# TEST CASE 3: COMPLEX ROOTS
# y'' + 4y = 0
# ==============================================

solve_second_order(
    a=1,
    b=0,
    c=4,
    forcing=0,
    test_name="Complex Roots"
)
