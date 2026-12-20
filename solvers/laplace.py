
# PART D: LAPLACE TRANSFORM SOLVER
# ODE Solver Toolkit
# Arusha Technical College

import sympy as sp
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# ==========================================
# 1. DEFINE SYMBOLS
# ==========================================

t, s = sp.symbols('t s', real=True)

y = sp.Function('y')

print("=" * 65)
print("LAPLACE TRANSFORM DIFFERENTIAL EQUATION SOLVER")
print("=" * 65)


# ==========================================
# 2. DEFINE THE DIFFERENTIAL EQUATION
# ==========================================

# y'' + 3y' + 2y = 2

initial_y = 0
initial_dy = 0

print("\n1. DIFFERENTIAL EQUATION:")

equation = (
    sp.diff(y(t), t, 2)
    + 3 * sp.diff(y(t), t)
    + 2 * y(t)
)

sp.pprint(sp.Eq(equation, 2))

print("\nInitial Conditions:")
print("y(0) = 0")
print("y'(0) = 0")


# ==========================================
# 3. APPLY LAPLACE TRANSFORM
# ==========================================

# L{y''} = s^2*Y(s) - s*y(0) - y'(0)
# L{y'}  = s*Y(s) - y(0)
# L{2}   = 2/s

Y = sp.symbols('Y')

laplace_equation = sp.Eq(
    s**2 * Y
    - s * initial_y
    - initial_dy
    + 3 * (s * Y - initial_y)
    + 2 * Y,
    2 / s
)

print("\n2. LAPLACE TRANSFORM EQUATION:")
sp.pprint(laplace_equation)


# ==========================================
# 4. SOLVE FOR Y(s)
# ==========================================

Y_solution = sp.solve(laplace_equation, Y)[0]

Y_solution = sp.factor(Y_solution)

print("\n3. SOLUTION IN S-DOMAIN:")
print("Y(s) =")
sp.pprint(Y_solution)


# ==========================================
# 5. PARTIAL FRACTIONS
# ==========================================

partial_fractions = sp.apart(Y_solution, s)

print("\n4. PARTIAL FRACTIONS:")
sp.pprint(partial_fractions)


# ==========================================
# 6. INVERSE LAPLACE TRANSFORM
# ==========================================

time_solution = sp.inverse_laplace_transform(
    Y_solution,
    s,
    t
)

time_solution = sp.simplify(time_solution)

print("\n5. INVERSE LAPLACE TRANSFORM:")

print("Final solution y(t) =")

sp.pprint(time_solution)


# ==========================================
# 7. VERIFY THE SOLUTION
# ==========================================

verification = sp.simplify(
    sp.diff(time_solution, t, 2)
    + 3 * sp.diff(time_solution, t)
    + 2 * time_solution
    - 2
)

print("\n6. VERIFICATION:")

print("Substitution result:")
sp.pprint(verification)

if verification == 0:
    print("\nRESULT: VERIFIED SUCCESSFULLY!")
else:
    print("\nRESULT: VERIFICATION FAILED!")


# Check initial conditions
initial_check_1 = sp.simplify(
    time_solution.subs(t, 0)
)

initial_check_2 = sp.simplify(
    sp.diff(time_solution, t).subs(t, 0)
)

print("\nInitial condition verification:")
print("y(0) =", initial_check_1)
print("y'(0) =", initial_check_2)


# ==========================================
# 8. NUMERICAL VALUES
# ==========================================

print("\n7. SOLUTION VALUES:")

for time in range(7):

    value = time_solution.subs(t, time)

    print(
        f"y({time}) = {float(value):.6f}"
    )


# ==========================================
# 9. PLOT THE SOLUTION
# ==========================================

time_values = np.linspace(0, 6, 300)

solution_function = sp.lambdify(
    t,
    time_solution,
    modules="numpy"
)

y_values = solution_function(time_values)

plt.figure(figsize=(10, 6))

plt.plot(
    time_values,
    y_values,
    linewidth=2.5,
    label="Laplace Transform Solution"
)

plt.title("Solution of Differential Equation Using Laplace Transform")

plt.xlabel("Time (t)")
plt.ylabel("y(t)")

plt.xlim(0, 6)

plt.grid(True)
plt.legend()

plt.tight_layout()

# Save graph
graph_folder = Path("graphs")
graph_folder.mkdir(exist_ok=True)

graph_path = graph_folder / "laplace_solution.png"

plt.savefig(graph_path, dpi=300)

print("\nGraph saved successfully:")
print(graph_path)

plt.show()


# ==========================================
# 10. LONG-TERM BEHAVIOUR
# ==========================================

long_term = sp.limit(
    time_solution,
    t,
    sp.oo
)

print("\n8. LONG-TERM BEHAVIOUR:")

print("Limit as t approaches infinity:")

sp.pprint(long_term)

print("\nThe solution approaches a constant value of 1.")
