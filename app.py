
from flask import Flask, render_template, request
import sympy as sp
import math
from flask import Flask, render_template, request
import sympy as sp
import math

app = Flask(__name__)

t = sp.symbols('t', real=True, nonnegative=True)
s = sp.symbols('s')
x = sp.symbols('x')
y = sp.Function('y')


@app.route("/")
def home():
    return render_template("index.html")


@app.route("/dashboard")
def dashboard():
    return render_template("dashboard.html")


@app.route("/first-order", methods=["GET", "POST"])
def first_order():
    solution = None
    equation = None
    residual = None
    error = None

    if request.method == "POST":
        try:
            p = float(request.form["p"])
            q = float(request.form["q"])
            initial = float(request.form["initial"])

            differential_equation = sp.Eq(
                sp.diff(y(x), x) + p*y(x),
                q
            )

            result = sp.dsolve(
                differential_equation,
                y(x),
                ics={y(0): initial}
            )

            equation = sp.latex(differential_equation)
            solution = sp.latex(result)

            check = sp.simplify(
                sp.diff(result.rhs, x)
                + p*result.rhs - q
            )

            residual = str(check)

        except (ValueError, TypeError):
            error = "Please enter valid numerical values."

        except Exception:
            error = "Unable to solve this equation. Please check your inputs."

    return render_template(
        "first_order.html",
        equation=equation,
        solution=solution,
        residual=residual,
        error=error
    )


@app.route("/second-order", methods=["GET", "POST"])
def second_order():
    equation = None
    characteristic = None
    discriminant = None
    classification = None
    roots = None
    solution = None
    error = None

    if request.method == "POST":
        try:
            a = float(request.form["a"])
            b = float(request.form["b"])
            c = float(request.form["c"])

            if a == 0:
                raise ValueError("Coefficient a must not be zero.")

            ode = sp.Eq(
                a * sp.diff(y(x), x, 2)
                + b * sp.diff(y(x), x)
                + c * y(x),
                0
            )

            D = b**2 - 4*a*c
            lam = sp.symbols("lambda")

            char_eq = sp.Eq(a*lam**2 + b*lam + c, 0)
            root_values = sp.solve(a*lam**2 + b*lam + c, lam)

            if D > 1e-10:
                classification = "Distinct real roots"
            elif D < -1e-10:
                classification = "Complex conjugate roots"
            else:
                classification = "Repeated real roots"

            result = sp.dsolve(ode, y(x))

            equation = sp.latex(ode)
            characteristic = sp.latex(char_eq)
            discriminant = str(D)
            roots = ", ".join(
                [str(sp.simplify(root)) for root in root_values]
            )
            solution = sp.latex(result)

        except ValueError as exc:
            error = str(exc)

        except Exception:
            error = "Unable to solve this equation. Check your inputs."

    return render_template(
        "second_order.html",
        equation=equation,
        characteristic=characteristic,
        discriminant=discriminant,
        classification=classification,
        roots=roots,
        solution=solution,
        error=error
    )


@app.route("/numerical", methods=["GET", "POST"])
def numerical():
    error = None
    results = None
    graph_data = None
    cooling_constant = None

    if request.method == "POST":
        try:
            initial_temp = float(request.form["initial_temp"])
            surrounding_temp = float(request.form["surrounding_temp"])
            measured_temp = float(request.form["measured_temp"])
            final_time = float(request.form["final_time"])

            # Validate input
            if final_time <= 0:
                raise ValueError("Final time must be greater than zero.")

            difference = initial_temp - surrounding_temp
            measured_difference = measured_temp - surrounding_temp

            if difference == 0:
                raise ValueError(
                    "Initial and surrounding temperatures cannot be equal."
                )

            ratio = measured_difference / difference

            if not 0 < ratio < 1:
                raise ValueError(
                    "For cooling, measured temperature must be "
                    "between initial and surrounding temperatures."
                )

            # Calculate cooling constant
            k = -math.log(ratio) / 10
            cooling_constant = round(k, 6)

            # Analytical solution
            def exact_solution(time):
                return surrounding_temp + difference * math.exp(-k * time)

            # Euler method
            def euler_method(h):
                time = 0.0
                temperature = initial_temp

                while time < final_time - 1e-10:
                    step = min(h, final_time - time)

                    derivative = -k * (temperature - surrounding_temp)

                    temperature += step * derivative
                    time += step

                return temperature

            # Runge-Kutta 4th Order method
            def rk4_method(h):
                time = 0.0
                temperature = initial_temp

                def f(value):
                    return -k * (value - surrounding_temp)

                while time < final_time - 1e-10:
                    step = min(h, final_time - time)

                    k1 = f(temperature)
                    k2 = f(temperature + step * k1 / 2)
                    k3 = f(temperature + step * k2 / 2)
                    k4 = f(temperature + step * k3)

                    temperature += (
                        step / 6
                    ) * (k1 + 2*k2 + 2*k3 + k4)

                    time += step

                return temperature

            exact = exact_solution(final_time)

            # Compare both methods using two step sizes
            results = []

            for h in [1.0, 0.5]:
                euler = euler_method(h)
                rk4 = rk4_method(h)

                results.append({
                    "step": h,
                    "analytical": round(exact, 6),
                    "euler": round(euler, 6),
                    "rk4": round(rk4, 6),
                    "euler_error": round(abs(exact - euler), 6),
                    "rk4_error": round(abs(exact - rk4), 6)
                })

            # Graph data
            number_of_points = 101

            times = [
                final_time * i / (number_of_points - 1)
                for i in range(number_of_points)
            ]

            graph_data = {
                "time": times,
                "analytical": [
                    exact_solution(value) for value in times
                ]
            }

            # Calculate Euler and RK4 at h = 0.5
            # and record values at matching graph times.
            euler_values = [initial_temp]
            rk4_values = [initial_temp]

            euler_temp = initial_temp
            rk4_temp = initial_temp
            current_time = 0.0
            h = final_time / (number_of_points - 1)

            def f(value):
                return -k * (value - surrounding_temp)

            for _ in range(number_of_points - 1):
                # Euler
                euler_temp += h * f(euler_temp)
                euler_values.append(euler_temp)

                # RK4
                k1 = f(rk4_temp)
                k2 = f(rk4_temp + h*k1/2)
                k3 = f(rk4_temp + h*k2/2)
                k4 = f(rk4_temp + h*k3)

                rk4_temp += (h/6) * (
                    k1 + 2*k2 + 2*k3 + k4
                )

                rk4_values.append(rk4_temp)
                current_time += h

            graph_data["euler"] = euler_values
            graph_data["rk4"] = rk4_values

        except ValueError as exc:
            error = str(exc)

        except Exception:
            error = "An unexpected error occurred. Please check your inputs."

    return render_template(
        "numerical.html",
        error=error,
        results=results,
        graph_data=graph_data,
        cooling_constant=cooling_constant
    )


@app.route("/laplace", methods=["GET", "POST"])
def laplace():
    equation = None
    transform = None
    partial_fractions = None
    solution = None
    residual = None
    graph_data = None
    error = None

    # Default values
    a_value = 1
    b_value = 3
    c_value = 2
    d_value = 2
    y0_value = 0
    dy0_value = 0

    if request.method == "POST":
        try:
            a_value = float(request.form.get("a"))
            b_value = float(request.form.get("b"))
            c_value = float(request.form.get("c"))
            d_value = float(request.form.get("d"))
            y0_value = float(request.form.get("y0"))
            dy0_value = float(request.form.get("dy0"))

            if a_value == 0:
                raise ValueError("Coefficient a cannot be zero.")

            # Laplace transform symbols
            s = sp.symbols("s")
            t = sp.symbols("t", real=True, nonnegative=True)

            a = sp.Float(a_value)
            b = sp.Float(b_value)
            c = sp.Float(c_value)
            d = sp.Float(d_value)
            y0 = sp.Float(y0_value)
            dy0 = sp.Float(dy0_value)

            # Laplace transform of the equation
            Y = sp.simplify(
                (d / s + a * (s * y0 + dy0) + b * y0)
                / (a * s**2 + b * s + c)
            )

            partial = sp.apart(Y, s)

            result = sp.inverse_laplace_transform(Y, s, t)

            equation = (
                f"{a_value}y'' + {b_value}y' + "
                f"{c_value}y = {d_value}"
            )

            transform = sp.latex(Y)
            partial_fractions = sp.latex(partial)
            solution = sp.latex(result)

            initial_y = sp.simplify(result.subs(t, 0))
            initial_dy = sp.simplify(
                sp.diff(result, t).subs(t, 0)
            )

            residual = sp.simplify(
                a * sp.diff(result, t, 2)
                + b * sp.diff(result, t)
                + c * result - d
            )

            time_values = [i * 6 / 100 for i in range(101)]
            y_values = [
                float(sp.re(result.subs(t, value).evalf()))
                for value in time_values
            ]

            graph_data = {
                "time": time_values,
                "values": y_values
            }

        except Exception as exc:
            error = "Calculation error: " + str(exc)

    return render_template(
        "laplace.html",
        equation=equation,
        transform=transform,
        partial_fractions=partial_fractions,
        solution=solution,
        residual=residual,
        graph_data=graph_data,
        error=error,
        a_value=a_value,
        b_value=b_value,
        c_value=c_value,
        d_value=d_value,
        y0_value=y0_value,
        dy0_value=dy0_value
    )

if __name__ == "__main__":
    app.run(debug=True, port=5000)
