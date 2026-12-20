
# FIRST ORDER DIFFERENTIAL EQUATION SOLVER
# ODE Solver Toolkit
# Arusha Technical College

import sympy as sp

# Define mathematical symbols
x = sp.symbols('x')
y = sp.Function('y')

def solve_first_order(rhs, initial_value, method, equation_name):
    """
    Solve a first-order differential equation.
    Display general solution, particular solution,
    and verify the result.
    """

    print("\n" + "=" * 60)
    print("FIRST ORDER DIFFERENTIAL EQUATION SOLVER")
    print("=" * 60)

    try:
        # Construct differential equation: dy/dx = rhs
        equation = sp.Eq(sp.diff(y(x), x), rhs)

        print(f"\nEquation: {equation}")
        print(f"Method used: {method}")

        # Find general solution
        general_solution = sp.dsolve(equation, y(x))

        print("\n1. GENERAL SOLUTION:")
        sp.pprint(general_solution)

        # Apply initial condition y(0) = initial_value
        particular_solution = sp.dsolve(
            equation,
            y(x),
            ics={y(0): initial_value}
        )

        print("\n2. PARTICULAR SOLUTION:")
        sp.pprint(particular_solution)

        # Verify the particular solution
        solution_expression = particular_solution.rhs

        verification = sp.simplify(
            sp.diff(solution_expression, x)
            - rhs.subs(y(x), solution_expression)
        )

        print("\n3. VERIFICATION:")
        print("Substituting the particular solution into the equation:")

        sp.pprint(verification)

        if verification == 0:
            print("\nRESULT: VERIFIED SUCCESSFULLY!")
            print("The particular solution satisfies the equation.")
        else:
            print("\nRESULT: VERIFICATION FAILED!")

    except Exception as error:
        print("\nERROR: Unable to solve this equation.")
        print("Details:", error)

# ------------------------------------------------
# TEST CASE 1: FIRST ORDER LINEAR EQUATION
# y' + 2y = e^x, y(0) = 1
# ------------------------------------------------

print("\n\nTEST CASE 1")

solve_first_order(
    rhs=sp.exp(x) - 2*y(x),
    initial_value=1,
    method="Integrating Factor Method",
    equation_name="Linear Differential Equation"
)

# ------------------------------------------------
# TEST CASE 2: SEPARABLE DIFFERENTIAL EQUATION
# y' = 2xy, y(0) = 3
# ------------------------------------------------

print("\n\nTEST CASE 2")

solve_first_order(
    rhs=2*x*y(x),
    initial_value=3,
    method="Separation of Variables",
    equation_name="Separable Differential Equation"
)