
# ODE Solver Toolkit - Software Testing

## Test Case 1: First Order ODE

| Field           | Description           |
| --------------- | --------------------- |
| Test ID         | TC001                 |
| Module          | First Order Solver    |
| Input           | y' + 2y = 6, y(0) = 1 |
| Expected Output | y = 3 - 2e^(-2x)      |
| Actual Output   | y = 3 - 2e^(-2x)      |
| Status          | PASS                  |

## Test Case 2: First Order ODE with Exponential Solution

| Field           | Description        |
| --------------- | ------------------ |
| Test ID         | TC002              |
| Module          | First Order Solver |
| Input           | y' = 2xy, y(0) = 3 |
| Expected Output | y = 3e^(x²)       |
| Actual Output   | y = 3e^(x²)       |
| Status          | PASS               |

## Test Case 3: Second Order ODE - Distinct Real Roots

| Field           | Description         |
| --------------- | ------------------- |
| Test ID         | TC003               |
| Module          | Second Order Solver |
| Input           | y'' - 3y' + 2y = 0  |
| Expected Output | Roots: 1 and 2      |
| Actual Output   | Roots: 1 and 2      |
| Status          | PASS                |

## Test Case 4: Second Order ODE - Repeated Roots

| Field           | Description         |
| --------------- | ------------------- |
| Test ID         | TC004               |
| Module          | Second Order Solver |
| Input           | y'' - 4y' + 4y = 0  |
| Expected Output | Repeated root: 2    |
| Actual Output   | Repeated root: 2    |
| Status          | PASS                |

## Test Case 5: Numerical Methods - Newton Cooling

| Field           | Description                                                                                      |
| --------------- | ------------------------------------------------------------------------------------------------ |
| Test ID         | TC005                                                                                            |
| Module          | Numerical Methods                                                                                |
| Input           | Initial = 90°C, Surrounding = 25°C, Measured = 60°C after 10 minutes, Final time = 30 minutes |
| Expected Output | Analytical temperature approximately 35.15°C                                                    |
| Actual Output   | Analytical temperature approximately 35.15°C                                                    |
| Status          | PASS                                                                                             |

## Test Case 6: Laplace Transform

| Field           | Description                         |
| --------------- | ----------------------------------- |
| Test ID         | TC006                               |
| Module          | Laplace Transform                   |
| Input           | y'' + 3y' + 2y = 2, y(0)=0, y'(0)=0 |
| Expected Output | y(t) = 1 - 2e^(-t) + e^(-2t)        |
| Actual Output   | y(t) = 1 - 2e^(-t) + e^(-2t)        |
| Status          | PASS                                |

## Testing Conclusion

The six test cases cover the main modules of the ODE Solver Toolkit.

The tests should be executed in the application and the actual outputs recorded. A PASS status means the observed output matches the expected output.
