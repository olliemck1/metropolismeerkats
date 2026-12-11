# Metropolis-Hastings & 1D Ising Model

**Computational Mathematics II — Group Project (The Meerkats)**  
**Authors:** Oliver McKenna, Isaac Pottinger, Liam Martin, Alexander Koeung, Atharva Saith  
**Supervisor:** J. Giansiracusa (Durham University)

---

## Overview

This repository contains the MATLAB scripts used to generate all simulations, figures, and numerical results for our Computational Mathematics II group project on the Metropolis-Hastings algorithm and the one-dimensional Ising model.

## Repository Contents

* **`Task1_*.m`** — Implements a random-walk Metropolis-Hastings sampler targeting $p(x) \propto e^{-5(x-0.5)^2}\cos(3\pi x) + 1$ on $[0, 1]$, generating trace plots and convergence histograms against the numerically normalised target PDF ($n = 10^3, 10^4, 10^5$).
* **`Metropolis_Hasting_Q2.m`** — Simulates the 1D nearest-neighbour Ising model ($N = 100$) with periodic boundary conditions, comparing simulated $\mathbb{E}[|\mu|]$ against the exact finite-$N$ analytical solution and plotting magnetisation histograms across temperatures ($T = 0.5, 1.5, 3.5$).
* **`Metropolis_Hasting_Q3.m`** — Simulates the 1D long-range Ising model with power-law interactions $J_{ij} = |i - j|^{-a}$ across decay exponents $a \in \{0.8, 1.3, 1.7, 2.5\}$ and system sizes $N = 100$ and $N = 1000$ to investigate phase transition behaviour for $1 < a \le 2$.

## How to Run

1. Open MATLAB (tested on R2024a or later; no additional toolboxes required).
2. Navigate to the root directory of this repository.
3. Run each script directly from the MATLAB Command Window or Editor:
