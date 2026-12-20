
# ODE SOLVER TOOLKIT
# Arusha Technical College
# Differential Equations - GSU 07312

import sympy as sp
import numpy as np
import matplotlib.pyplot as plt
import subprocess
import sys

x = sp.symbols('x')
t = sp.symbols('t')
r = sp.symbols('r')

y = sp.Function('y')


# ==========================================
# INPUT VALIDATION
# ==========================================

def get_number(message):
    while True:
        try:
            return float(input(message))
        except ValueError:
            print("Invalid input! Please enter a number.")


# ==========================================
# PART A: FIRST ORDER EQUATION
# y' + p*y = q
# ==========================================

def first_order_solver():

    print("\nFIRST ORDER DIFFERENTIAL EQUATION")
    print("Equation format: y' + p*y = q")

    p = get_number("Enter coefficient p: ")
    q = get_number("Enter constant q: ")
    initial = get_number("Enter initial value y(0): ")

    equation = sp.Eq(
        sp.diff(y(x), x) + p*y(x),
        q
    )

    solution = sp.dsolve(
        equation,
        y(x),
        ics={y(0): initial}
    )

    print("\nDifferential Equation:")
    sp.pprint(equation)

    print("\nParticular Solution:")
    sp.pprint(solution)

    residual = sp.simplify(
        sp.diff(solution.rhs, x)
        + p*solution.rhs - q
    )

    print("\nVerification:", residual)

    if residual == 0:
        print("PASS: Solution verified.")


# ==========================================
# PART B: SECOND ORDER EQUATION
# ay'' + by' + cy = 0
# ==========================================

def second_order_solver():

    print("\nSECOND ORDER DIFFERENTIAL EQUATION")
    print("Equation format: ay'' + by' + cy = 0")

    a = get_number("Enter coefficient a: ")
    b = get_number("Enter coefficient b: ")
    c = get_number("Enter coefficient c: ")

    if a == 0:
        print("Error: coefficient a cannot be zero.")
        return

    equation = sp.Eq(
        a*sp.diff(y(x), x, 2)
        + b*sp.diff(y(x), x)
        + c*y(x),
        0
    )

    characteristic = a*r**2 + b*r + c

    roots = sp.solve(characteristic, r)

    discriminant = b**2 - 4*a*c

    print("\nCharacteristic Equation:")
    sp.pprint(sp.Eq(characteristic, 0))

    print("\nRoots:")
    sp.pprint(roots)

    if discriminant > 0:
        print("Root type: Distinct real roots")
    elif discriminant == 0:
        print("Root type: Repeated real roots")
    else:
        print("Root type: Complex roots")

    solution = sp.dsolve(equation, y(x))

    print("\nGeneral Solution:")
    sp.pprint(solution)

    residual = sp.simplify(
        a*sp.diff(solution.rhs, x, 2)
        + b*sp.diff(solution.rhs, x)
        + c*solution.rhs
    )

    print("\nVerification:", residual)

    if residual == 0:
        print("PASS: Solution verified.")


# ==========================================
# PART C: NEWTON'S LAW OF COOLING
# ==========================================

def cooling_solver():

    print("\nNEWTON'S LAW OF COOLING")

    initial = get_number("Initial temperature: ")
    surrounding = get_number("Surrounding temperature: ")
    measured = get_number("Temperature after 10 minutes: ")
    final_time = get_number("Enter required time in minutes: ")

    if initial == surrounding:
        print("Error: Initial and surrounding temperatures cannot be equal.")
        return

    if (measured-surrounding)/(initial-surrounding) <= 0:
        print("Error: Temperature data cannot determine a positive cooling constant.")
        return

    k = -np.log(
        (measured-surrounding)/(initial-surrounding)
    ) / 10

    def exact(time):
        return surrounding + (initial-surrounding)*np.exp(-k*time)

    print(f"\nCooling constant: {k:.6f}")
    print(f"Analytical temperature: {exact(final_time):.4f} °C")

    def rate(time, temperature):
        return -k*(temperature-surrounding)

    def euler(h):
        steps = int(round(final_time/h))
        value = initial

        for i in range(steps):
            value += h*rate(i*h, value)

        return value

    def rk4(h):
        steps = int(round(final_time/h))
        value = initial

        for i in range(steps):
            time = i*h

            k1 = rate(time, value)
            k2 = rate(time+h/2, value+h*k1/2)
            k3 = rate(time+h/2, value+h*k2/2)
            k4 = rate(time+h, value+h*k3)

            value += h*(k1+2*k2+2*k3+k4)/6

        return value

    for h in [1.0, 0.5]:
        print(f"\nStep size: {h}")
        print(f"Euler: {euler(h):.6f} °C")
        print(f"RK4: {rk4(h):.6f} °C")


# ==========================================
# PART D: LAPLACE TRANSFORM
# ==========================================

def laplace_solver():

    print("\nLAPLACE TRANSFORM SOLVER")

    s = sp.symbols('s')

    Y = 2/(s*(s+1)*(s+2))

    print("\nY(s):")
    sp.pprint(Y)

    print("\nPartial Fractions:")
    sp.pprint(sp.apart(Y, s))

    solution = sp.inverse_laplace_transform(Y, s, t)

    print("\nInverse Laplace Solution:")
    sp.pprint(solution)

    print("\nLong-term limit:")
    sp.pprint(sp.limit(solution, t, sp.oo))

    values = np.linspace(0, 6, 200)

    function = sp.lambdify(t, solution, 'numpy')

    plt.plot(values, function(values), label="Laplace Solution")
    plt.title("Laplace Transform Solution")
    plt.xlabel("Time")
    plt.ylabel("y(t)")
    plt.grid(True)
    plt.legend()
    plt.show()


# ==========================================
# MAIN MENU
# ==========================================

def main():

    while True:

        print("\n")
        print("="*55)
        print("             ODE SOLVER TOOLKIT")
        print("             ARUSHA TECHNICAL COLLEGE")
        print("="*55)

        print("1. First Order Differential Equation")
        print("2. Second Order Differential Equation")
        print("3. Newton's Law of Cooling")
        print("4. Laplace Transform")
        print("5. Exit")

        print("="*55)

        choice = input("Enter your choice (1-5): ").strip()

        if choice == "1":
            first_order_solver()

        elif choice == "2":
            second_order_solver()

        elif choice == "3":
            cooling_solver()

        elif choice == "4":
            laplace_solver()

        elif choice == "5":
            print("\nThank you for using ODE Solver Toolkit!")
            break

        else:
            print("\nInvalid choice! Please select between 1 and 5.")


if __name__ == "__main__":
    main()
