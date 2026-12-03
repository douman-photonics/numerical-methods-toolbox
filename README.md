# Numerical Methods Toolbox

A MATLAB-based collection of classical numerical algorithms for scientific computing, numerical analysis, and engineering applications.

## Overview

This project implements and evaluates fundamental numerical methods for solving mathematical problems. The main focus is on numerical accuracy, computational performance, and convergence behavior.

The implementations are developed in MATLAB and include representative algorithms for root finding, numerical integration, numerical differentiation, and ordinary differential equations.

## Implemented Methods

### 1. Root Finding

- Bisection Method
- Newton-Raphson Method
- Secant Method

### 2. Numerical Integration

- Trapezoidal Rule
- Simpson's 1/3 Rule

### 3. Numerical Differentiation

- Forward Difference
- Backward Difference
- Central Difference

### 4. Ordinary Differential Equations (ODEs)

- Euler Method
- Heun Method
- Fourth-Order Runge-Kutta (RK4)

## Convergence Analysis

The convergence properties of Euler, Heun, and RK4 methods are examined using the following initial-value problem:

$$
\frac{dy}{dt}=-2y,\qquad y(0)=1,\qquad 0\leq t\leq 2
$$

The analytical solution is:

$$
y(t)=e^{-2t}
$$

The absolute error is evaluated for different numbers of integration steps. The observed convergence orders approach the theoretical values as the step size decreases.

| $$Method$$ | $$Theoretical Order$$ | $$Mean Observed Order$$ |
|:---|:---:|:---:|
| $$Euler$$ | $$1$$ | $$0.9500$$ |
| $$Heun$$ | $$2$$ | $$2.1035$$ |
| $$RK4$$ | $$4$$ | $$4.0938$$ |

These results are consistent with the expected convergence rates of the three numerical methods.

## Project Structure

```text
numerical-methods-toolbox/
├── src/
│   ├── numerical_methods_toolbox.m
│   └── convergence_analysis.m
├── results/
│   ├── root-findings.png
│   ├── numerical_integration.png
│   ├── ode_solvers.png
│   └── convergence_analysis.png
├── README.md
└── .gitignore
```

## Requirements

- MATLAB R2024a or later recommended.
- No additional MATLAB toolboxes are required for the core implementations.

## How to Run

1. Clone or download this repository.
2. Open MATLAB.
3. Navigate to the `src` directory.
4. Run the main script:

```matlab
numerical_methods_toolbox
```

To perform the convergence analysis, run:

```matlab
convergence_analysis
```

## Results

### Root Finding

<p align="center">
  <img src="results/root-findings.png" width="400">
</p>

### Numerical Integration

<p align="center">
  <img src="results/numerical_integration.png" width="400">
</p>

### ODE Solvers

<p align="center">
  <img src="results/ode_solvers.png" width="400">
</p>

### Convergence Analysis

<p align="center">
  <img src="results/convergence_analysis.png" width="400">
</p>

## Author

**Douman**  
PhD Student in Photonics  
University of Tabriz

Research Interests: Photonic Crystals, Nonlinear Optics, Excitonic Physics, and Scientific Computing.

## References

1. Chapra, S. C., & Canale, R. P. (2021). *Numerical Methods for Engineers* (8th ed.). McGraw-Hill Education.

2. Burden, R. L., Faires, J. D., & Burden, A. M. (2015). *Numerical Analysis* (10th ed.). Cengage Learning.

## License

This project is intended for educational and research purposes.
