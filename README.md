# 3D Ultrasonic FDTD Simulation

This MATLAB project implements a 3D Finite-Difference Time-Domain (FDTD) simulation of ultrasonic wave propagation using the Westervelt equation. It supports nonlinear effects, PML boundaries, and configurable array sources.

---

## **Project Structure**

- `Param_setGlobalConstant.m` – Defines global physical constants.
- `FW_FD.m` – Main FDTD solver for pressure field evolution.
- `run_simulation.m` – Example script to set parameters, initialize arrays, and run the solver.
- `plot_result.m` – Plot the result at y-z plane.
- `README.md` – This file.

---

## **Setup Instructions**

1. Open MATLAB (R2020b or newer recommended).
2. Add project folder to MATLAB path:
   ```matlab
   addpath('path_to_project_folder');
