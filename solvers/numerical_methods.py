
# PART C: PRACTICAL DYNAMICS AND NUMERICAL METHODS
# ODE Solver Toolkit
# Arusha Technical College

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# ==========================================
# 1. NEWTON'S LAW OF COOLING DATA
# ==========================================

T_initial = 90.0
T_surrounding = 25.0
T_after_10 = 60.0

t_start = 0.0
t_end = 30.0

# Calculate cooling constant k
k = -np.log(
    (T_after_10 - T_surrounding) /
    (T_initial - T_surrounding)
) / 10.0

print("=" * 65)
print("NEWTON'S LAW OF COOLING")
print("=" * 65)

print(f"Initial temperature: {T_initial} °C")
print(f"Surrounding temperature: {T_surrounding} °C")
print(f"Temperature after 10 minutes: {T_after_10} °C")
print(f"Cooling constant k: {k:.6f}")

# ==========================================
# 2. ANALYTICAL SOLUTION
# ==========================================

def analytical_solution(t):
    """
    Exact solution of Newton's law of cooling.
    """

    return (
        T_surrounding
        + (T_initial - T_surrounding) * np.exp(-k * t)
    )

# Calculate temperature after 30 minutes
temperature_30 = analytical_solution(t_end)

print("\nANALYTICAL SOLUTION")
print(f"Temperature after 30 minutes: {temperature_30:.4f} °C")

# ==========================================
# 3. DIFFERENTIAL EQUATION
# ==========================================

def cooling_rate(t, T):
    """
    Newton's law of cooling:
    dT/dt = -k(T - Ts)
    """

    return -k * (T - T_surrounding)

# ==========================================
# 4. EULER METHOD
# ==========================================

def euler_method(function, t0, y0, h, end_time):
    """
    Solve a differential equation using
    the Euler numerical method.
    """

    number_of_steps = int(round((end_time - t0) / h))

    t_values = np.linspace(t0, end_time, number_of_steps + 1)

    y_values = np.zeros(number_of_steps + 1)
    y_values[0] = y0

    for i in range(number_of_steps):

        y_values[i + 1] = (
            y_values[i]
            + h * function(t_values[i], y_values[i])
        )

    return t_values, y_values

# ==========================================
# 5. RUNGE-KUTTA FOURTH ORDER (RK4)
# ==========================================

def rk4_method(function, t0, y0, h, end_time):
    """
    Solve a differential equation using
    the fourth-order Runge-Kutta method.
    """

    number_of_steps = int(round((end_time - t0) / h))

    t_values = np.linspace(t0, end_time, number_of_steps + 1)

    y_values = np.zeros(number_of_steps + 1)
    y_values[0] = y0

    for i in range(number_of_steps):

        t = t_values[i]
        y = y_values[i]

        # Calculate four Runge-Kutta slopes
        k1 = function(t, y)

        k2 = function(
            t + h / 2,
            y + h * k1 / 2
        )

        k3 = function(
            t + h / 2,
            y + h * k2 / 2
        )

        k4 = function(
            t + h,
            y + h * k3
        )

        # Update solution
        y_values[i + 1] = y + (
            h / 6
        ) * (
            k1 + 2*k2 + 2*k3 + k4
        )

    return t_values, y_values

# ==========================================
# 6. SOLVE USING TWO STEP SIZES
# ==========================================

step_sizes = [1.0, 0.5]

results = {}

for h in step_sizes:

    # Euler solution
    euler_t, euler_y = euler_method(
        cooling_rate,
        t_start,
        T_initial,
        h,
        t_end
    )

    # RK4 solution
    rk4_t, rk4_y = rk4_method(
        cooling_rate,
        t_start,
        T_initial,
        h,
        t_end
    )

    # Exact values at the same time points
    exact_values = analytical_solution(euler_t)

    # Calculate absolute errors
    euler_errors = np.abs(exact_values - euler_y)
    rk4_errors = np.abs(exact_values - rk4_y)

    results[h] = {
        "euler_t": euler_t,
        "euler_y": euler_y,
        "rk4_t": rk4_t,
        "rk4_y": rk4_y,
        "euler_error": np.max(euler_errors),
        "rk4_error": np.max(rk4_errors)
    }

# ==========================================
# 7. DISPLAY MAXIMUM ERRORS
# ==========================================

print("\n" + "=" * 65)
print("NUMERICAL METHODS COMPARISON")
print("=" * 65)

print(
    f"{'Method':<15}"
    f"{'Step Size':<15}"
    f"{'Maximum Error':<20}"
)

print("-" * 50)

for h in step_sizes:

    print(
        f"{'Euler':<15}"
        f"{h:<15}"
        f"{results[h]['euler_error']:<20.8f}"
    )

    print(
        f"{'RK4':<15}"
        f"{h:<15}"
        f"{results[h]['rk4_error']:<20.8f}"
    )

# ==========================================
# 8. DISPLAY FINAL TEMPERATURES
# ==========================================

print("\nFINAL TEMPERATURE AFTER 30 MINUTES")

print(f"Analytical: {analytical_solution(30):.6f} °C")

for h in step_sizes:

    print(
        f"Euler (h={h}): "
        f"{results[h]['euler_y'][-1]:.6f} °C"
    )

    print(
        f"RK4 (h={h}): "
        f"{results[h]['rk4_y'][-1]:.6f} °C"
    )

# ==========================================
# 9. PLOT ALL SOLUTIONS
# ==========================================

t_exact = np.linspace(t_start, t_end, 300)
T_exact = analytical_solution(t_exact)

plt.figure(figsize=(11, 7))

# Analytical solution
plt.plot(
    t_exact,
    T_exact,
    label="Analytical Solution",
    linewidth=3
)

for h in step_sizes:

    # Euler graph
    plt.plot(
        results[h]["euler_t"],
        results[h]["euler_y"],
        marker="o",
        markersize=3,
        linestyle="--",
        label=f"Euler Method (h={h})"
    )

    # RK4 graph
    plt.plot(
        results[h]["rk4_t"],
        results[h]["rk4_y"],
        marker=".",
        markersize=3,
        linestyle=":",
        label=f"RK4 Method (h={h})"
    )

plt.title("Newton's Law of Cooling - Numerical Comparison")

plt.xlabel("Time (minutes)")
plt.ylabel("Temperature (°C)")

plt.legend()
plt.grid(True)

plt.tight_layout()

# Create graphs directory if it does not exist
graph_folder = Path("graphs")
graph_folder.mkdir(exist_ok=True)

# Save graph
graph_path = graph_folder / "newton_cooling_comparison.png"

plt.savefig(graph_path, dpi=300)

print(f"\nGraph saved successfully: {graph_path}")

plt.show()

# ==========================================
# 10. INTERPRETATION
# ==========================================

print("\nINTERPRETATION")
print("The sample temperature decreases towards the")
print("surrounding temperature of 25 degrees Celsius.")

print("RK4 is generally more accurate than Euler")
print("because it uses four slope estimates per step.")
print("Smaller step sizes generally improve accuracy.")