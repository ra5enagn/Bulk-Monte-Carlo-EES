# Bulk-Monte-Carlo-EES
## Silicon Bulk Electron Monte Carlo Transport Simulator with Electron–Electron Scattering

---

## 1. Overview

This repository contains a **bulk silicon electron transport Monte Carlo simulator** implemented in **MATLAB**, incorporating **phonon scattering** and **electron–electron scattering (EES)** using a **two-particle (pairwise) approach**.

The simulator solves the **semiclassical Boltzmann Transport Equation (BTE)** for electrons under a **uniform applied electric field**, evolving electron momentum and energy through alternating **free-flight and stochastic scattering events**.

Transport observables such as **drift velocity, kinetic energy, and distribution functions** are computed after the system reaches steady state.

This codebase is designed for:
- bulk silicon transport studies
- algorithm development and verification
- instructional and research use
- extension to multi-particle and self-consistent frameworks

---

## 2. Band Structure Model

### 2.1 Conduction Band Approximation
- Silicon conduction band modeled using a **multi-valley effective mass approximation**
- Three equivalent valleys
- Valley-dependent effective mass tensor

### 2.2 Energy–Wavevector Relation

Parabolic band:
E = ħ²k² / (2m*)

Non-parabolic correction (optional):
E(1 + αE) = ħ²k² / (2m*)

where:
- α = non-parabolicity parameter (`alpha_nonpara`)
- m* = conductivity effective mass

---

## 3. Free-Flight Dynamics

During free flight, the electron wavevector evolves as:

ħ dk/dt = qE

Velocity is computed from:
v = (1/ħ) ∇ₖ E(k)

The free-flight time τ is sampled from:
τ = -ln(r) / Γ_total

where:
- r ∈ (0,1) is a uniform random number
- Γ_total is the total scattering rate at the current energy

---

## 4. Scattering Mechanisms

### 4.1 Acoustic Phonon Scattering
- Elastic process
- Energy-dependent scattering rate
- Momentum randomized isotropically

### 4.2 Intervalley Phonon Scattering
- f-type and g-type transitions
- Absorption and emission processes
- Discrete phonon energies
- Valley index updated after scattering

### 4.3 Electron–Electron Scattering (EES)

- Implemented using a **two-particle pairing approach**
- Electrons processed in sequential pairs (j, j+1)
- Scattering rate depends on:
  - relative wavevector difference
  - Debye screening length
  - carrier concentration

Momentum exchange conserves total momentum within each interacting pair.

---

## 5. Two-Particle EES Algorithm

For each electron pair:
1. Compute EES scattering rate
2. Combine EES rate with phonon scattering rates
3. Perform roulette-wheel selection
4. If EES is selected:
   - apply momentum transfer symmetrically
   - conserve total momentum
   - update energies consistently

This approach provides a computationally efficient approximation to carrier–carrier interaction physics.

---

## 7. Execution Flow

Run the full simulation using:

```matlab
runner
