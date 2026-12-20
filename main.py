
import sympy as sp
import numpy as np
import matplotlib.pyplot as plt
import math


# ==========================================
# ODE SOLVER TOOLKIT
# Main Menu
# ==========================================

x = sp.symbols('x')
t = sp.symbols('t')
y = sp.Function('y')


def get_number(message):
    """Get a valid numerical input from the user."""
    while True:
        try:
            return float(input(message))
        except ValueError:
            print("Invalid input! Please enter a number.")


# ==========================================
# PART A: FIRST ORDER DIFFERENTIAL EQUATION
# Equation: y' + p*y = q
# ==========================================

def first_order_solver():
    print("\n--- FIRST ORDER DIFFERENTIAL EQUATION ---")

    p = get_number("Enter coefficient p: ")
    q = get_number("Enter constant q: ")
    initial = get_number("Enter initial value y(0): ")

    equation = sp.Eq(sp.diff(y(x), x) + p*y(x), q)

    try:
        solution = sp.dsolve(
            equation,
            y(x),
            ics={y(0): initial}
        )

        print("\nDifferential Equation:")
        sp.pprint(equation)

        print("\nParticular Solution:")
        sp.pprint(solution)

        print("\nVerification:")
        residual = sp.simplify(
            sp.diff(solution.rhs, x)
            + p*solution.rhs - q
        )
        print("Residual =", residual)

    except Exception as error:
        print("Unable to solve equation:", error)


# ==========================================
# PART B: SECOND ORDER DIFFERENTIAL EQUATION
# Equation: ay'' + by' + cy = 0
# ==========================================

def second_order_solver():
    print("\n--- SECOND ORDER DIFFERENTIAL EQUATION ---")

    a = get_number("Enter coefficient a (not zero): ")

    while a == 0:
        print("Coefficient a cannot be zero.")
        a = get_number("Enter coefficient a: ")

    b = get_number("Enter coefficient b: ")
    c = get_number("Enter coefficient c: ")

    equation = sp.Eq(
        a*sp.diff(y(x), x, 2)
        + b*sp.diff(y(x), x)
        + c*y(x),
        0
    )

    print("\nDifferential Equation:")
    sp.pprint(equation)

    discriminant = b**2 - 4*a*c

    print("\nDiscriminant =", discriminant)

    if discriminant > 0:
        print("Classification: Distinct real roots")
    elif discriminant == 0:
        print("Classification: Repeated real roots")
    else:
        print("Classification: Complex roots")

    try:
        solution = sp.dsolve(equation, y(x))

        print("\nGeneral Solution:")
        sp.pprint(solution)

    except Exception as error:
        print("Unable to solve equation:", error)


# ==========================================
# PART C: NUMERICAL METHODS
# Newton's Law of Cooling
# ==========================================

def newton_cooling():
    print("\n--- NEWTON'S LAW OF COOLING ---")

    initial_temp = get_number("Enter initial temperature: ")
    surrounding_temp = get_number("Enter surrounding temperature: ")
    measured_temp = get_number(
        "Enter measured temperature after 10 minutes: "
    )
    final_time = get_number("Enter final time in minutes: ")

    if final_time < 0:
        print("Time cannot be negative.")
        return

    difference = initial_temp - surrounding_temp
    measured_difference = measured_temp - surrounding_temp

    if difference == 0 or measured_difference == 0:
        print("Invalid temperatures. Please check your values.")
        return

    ratio = measured_difference / difference

    if ratio <= 0 or ratio >= 1:
        print("For this cooling model, measured temperature must")
        print("be between the initial and surrounding temperatures.")
        return

    k = -math.log(ratio) / 10

    def exact_solution(time):
        return surrounding_temp + difference * math.exp(-k*time)

    def euler_method(h):
        current_time = 0
        temperature = initial_temp

        while current_time < final_time - 1e-10:
            step = min(h, final_time - current_time)

            derivative = -k * (temperature - surrounding_temp)

            temperature += step * derivative
            current_time += step

        return temperature

    def rk4_method(h):
        current_time = 0
        temperature = initial_temp

        def f(value):
            return -k * (value - surrounding_temp)

        while current_time < final_time - 1e-10:
            step = min(h, final_time - current_time)

            k1 = f(temperature)
            k2 = f(temperature + step*k1/2)
            k3 = f(temperature + step*k2/2)
            k4 = f(temperature + step*k3)

            temperature += (step/6)*(k1 + 2*k2 + 2*k3 + k4)
            current_time += step

        return temperature

    exact = exact_solution(final_time)

    print("\nCooling Constant k =", k)
    print("Analytical Temperature =", exact)

    print("\nNumerical Results:")

    for h in [1.0, 0.5]:
        euler = euler_method(h)
        rk4 = rk4_method(h)

        print(f"\nStep size h = {h}")
        print("Euler Result =", euler)
        print("RK4 Result =", rk4)
        print("Euler Error =", abs(exact - euler))
        print("RK4 Error =", abs(exact - rk4))

    times = np.linspace(0, final_time, 100)
    temperatures = [exact_solution(value) for value in times]

    plt.figure(figsize=(8, 5))
    plt.plot(times, temperatures, label="Analytical Solution")
    plt.xlabel("Time (minutes)")
    plt.ylabel("Temperature")
    plt.title("Newton's Law of Cooling")
    plt.legend()
    plt.grid(True)
    plt.savefig("newton_cooling_main.png")
    plt.show()


# ==========================================
# PART D: LAPLACE TRANSFORM
# y'' + 3y' + 2y = 2
# y(0)=0, y'(0)=0
# ==========================================

def laplace_solver():
    print("\n--- LAPLACE TRANSFORM SOLVER ---")

    s = sp.symbols('s')

    Y = 2 / (s * (s + 1) * (s + 2))

    print("\nLaplace Transform Y(s):")
    sp.pprint(Y)

    print("\nPartial Fractions:")
    sp.pprint(sp.apart(Y, s))

    solution = sp.inverse_laplace_transform(Y, s, t)

    print("\nInverse Laplace Transform:")
    sp.pprint(solution)

    print("\nVerification:")
    print("y(0) =", sp.simplify(solution.subs(t, 0)))
    print("y'(0) =", sp.simplify(sp.diff(solution, t).subs(t, 0)))

    time_values = np.linspace(0, 6, 100)
    y_values = [
        float(solution.subs(t, value))
        for value in time_values
    ]

    plt.figure(figsize=(8, 5))
    plt.plot(time_values, y_values, label="Laplace Solution")
    plt.xlabel("Time")
    plt.ylabel("y(t)")
    plt.title("Laplace Transform Solution")
    plt.legend()
    plt.grid(True)
    plt.savefig("laplace_main.png")
    plt.show()


# ==========================================
# MAIN MENU
# ==========================================

def main():

    while True:

        print("\n===================================")
        print("       ODE SOLVER TOOLKIT")
        print("===================================")
        print("1. First Order Differential Equation")
        print("2. Second Order Differential Equation")
        print("3. Numerical Methods - Newton Cooling")
        print("4. Laplace Transform")
        print("5. Exit")
        print("===================================")

        choice = input("Select an option (1-5): ").strip()

        if choice == "1":
            first_order_solver()

        elif choice == "2":
            second_order_solver()

        elif choice == "3":
            newton_cooling()

        elif choice == "4":
            laplace_solver()

        elif choice == "5":
            print("\nThank you for using ODE Solver Toolkit!")
            break

        else:
            print("\nInvalid choice! Please select between 1 and 5.")


if __name__ == "__main__":
    main()
