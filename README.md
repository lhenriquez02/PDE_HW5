# PDE HW5 — Allen-Cahn Equation

Solutions for MATH550A (Sprinkle), Homework 3: **Time Integration**.

Solve the 2D Allen-Cahn equation (a model of phase separation, e.g. oil/water)
on the unit square with homogeneous Neumann boundary conditions, using finite
differences in space and operator splitting in time:

1. **Basic operator splitting** — finite difference discretization with
   Δx = Δy, ε = Δx, random initial data, split into a diffusion step
   (backward Euler) and the analytically solvable reaction step.
2. **Conservative Allen-Cahn** — add the β(t)√F(φ) correction term so total
   mass is exactly conserved, and show it numerically.
3. **Charlie's Rule** — animate the conservative solution: the phase field
   with its φ = 0 interface alongside the total mass over time.

## Repository layout

- `report.tex` / `report.pdf` — write-up with derivations and figures
- `Scripts/problem1.m` — basic operator splitting solver
- `Scripts/problem2.m` — conservative Allen-Cahn solver and figures
- `Scripts/problem3.m` — animation of the conservative solution
- `Scripts/animation.gif` — generated animation
- `Graphics/` — figures included in the report
