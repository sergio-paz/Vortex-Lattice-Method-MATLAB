# Vortex Lattice Method (VLM) Wing Aerodynamics Solver

## Overview
This repository contains a numerical solver written in MATLAB for analysing the aerodynamic characteristics of finite wings. It utilises the **Vortex Lattice Method (VLM)**, a powerful panel method based on potential flow theory, to estimate lift distribution, induced drag, and overall aerodynamic performance of lifting surfaces.

This project was originally developed in March 2023 as part of the engineering coursework at the **Universidad Politécnica de Madrid (UPM)**.

## Contact
**Sergio Paz Garcia** MSc Computational Fluid Dynamics Student, Cranfield University  
[Connect on LinkedIn](https://www.linkedin.com/in/sergio-paz-garcia-1872a0243/) | [sergiopazgarcia01@gmail.com]

## Features & Theoretical Framework
* **Language:** MATLAB
* **Algorithm:** Vortex Lattice Method (VLM)
* **Flow Regime:** Incompressible, inviscid, and irrotational potential flow (valid for $M < 0.3$).
* **Normalisation:** The free-stream velocity is normalised ($U_{\infty} = 1.0$) to directly compute dimensionless aerodynamic coefficients ($C_L$, $C_M$, $C_{D_i}$). Compressibility effects are not accounted for in this base version.
* **Capabilities:** Evaluates swept, tapered, and twisted wing geometries.

## Project Structure
(To be updated as the code evolves)

## Acknowledgements 
* **Academic Foundation**: This project is built upon the aerodynamic principles and numerical modelling techniques taught at the Universidad Politécnica de Madrid (UPM).