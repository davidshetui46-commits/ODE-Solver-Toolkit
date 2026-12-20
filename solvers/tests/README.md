# ODE Solver Toolkit

## 1. Project Description

ODE Solver Toolkit is a Python-based application developed to solve Ordinary Differential Equations (ODEs).

The system provides both a Console Application and a Web Application. It helps students solve differential equations, understand mathematical solutions, and visualize numerical results.

## 2. Project Objectives

- To solve first-order differential equations.
- To solve second-order differential equations.
- To solve differential equations using Laplace transforms.
- To implement Euler and Runge-Kutta 4th Order (RK4) numerical methods.
- To visualize mathematical solutions using graphs.
- To provide an easy-to-use interface for students.

## 3. Technologies Used

- Python
- Flask
- SymPy
- NumPy
- SciPy
- Matplotlib
- HTML
- CSS
- JavaScript
- Chart.js

## 4. System Modules

### First Order ODE Solver

Solves first-order differential equations and displays their general or particular solutions.

### Second Order ODE Solver

Solves second-order linear differential equations with constant coefficients and classifies characteristic roots as distinct real, repeated, or complex.

### Numerical Methods

Uses Euler and Runge-Kutta 4th Order (RK4) methods to approximate solutions and compare numerical results with analytical solutions.

### Laplace Transform Solver

Uses Laplace transforms, partial fractions, and inverse Laplace transforms to solve differential equations.

## 5. Installation Requirements

- Python 3
- Visual Studio Code
- Web browser
- Internet connection for installing Python packages

## 6. Installation Instructions

Clone or download the project.

Open the project folder in Visual Studio Code.

Create a virtual environment:

```bash
python -m venv venv
```

Activate it on Windows PowerShell:

```powershell
.\venv\Scripts\Activate.ps1
```

Install required libraries:

```bash
pip install flask sympy numpy scipy matplotlib
```

## 7. Running the Web Application

Run:

```bash
python app.py
```

Open your browser and visit:

http://127.0.0.1:5000

## 8. Running the Console Application

If the console entry file `main.py` has been created, run:

```bash
python main.py
```

## 9. Project Structure

```text
ODE_Solver_Toolkit/
│
├── app.py
├── main.py
├── README.md
├── requirements.txt
│
├── solvers/
│   ├── first_order.py
│   ├── second_order.py
│   ├── numerical_methods.py
│   └── laplace.py
│
├── templates/
│   ├── index.html
│   ├── dashboard.html
│   ├── first_order.html
│   ├── second_order.html
│   ├── numerical.html
│   └── laplace.html
│
├── static/
│   ├── css/
│   ├── js/
│   └── images/
│
├── graphs/
└── venv/
```

Note: The structure should be updated to match the actual files in the project.

## 10. Testing

The application should be tested using different first-order and second-order equations, numerical models, and Laplace transform problems.

At least six test cases should be documented, including expected and actual results.

## 11. Conclusion

ODE Solver Toolkit provides an educational platform for solving and understanding Ordinary Differential Equations using symbolic and numerical methods. It combines mathematical computation, visualization, and a user-friendly interface.
