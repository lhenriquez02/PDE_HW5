# PDE HW5 — Allen-Cahn Equation

Solutions for MATH550A (Sprinkle), Homework 3: **Time Integration**.

Solve the 2D Allen-Cahn equation (a model of phase separation, e.g. oil/water)
on the unit square with homogeneous Neumann boundary conditions, using finite
differences in space and operator splitting in time:

1. **Basic operator splitting** — finite difference discretization with
   Δx = Δy, ε = Δx, random initial data, split into a diffusion step and the
   analytically solvable ODE step.
2. **Conservative Allen-Cahn** — add the β(t)√F(φ) correction term so total
   mass is exactly conserved, and show it numerically.
3. **Extensions** — implicit/adaptive time stepping, adaptive mesh refinement,
   other reaction-diffusion systems, interface curvature, etc.
