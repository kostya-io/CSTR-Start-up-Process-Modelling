# CSTR Start-up Process Modelling

First-principles dynamic mathematical modelling and MATLAB simulation of a jacketed exothermic reactor start-up process.

## Process Overview
This repository models the unsteady-state start-up of an exothermic continuous stirred-tank reactor (CSTR) producing target chemical **C** from reactants **A** and **B**:
* **Initial State:** The vessel begins completely empty ($h_0 = 0\text{ m}$, $V_0 = 0$) with only the inlet feed stream active.
* **Level-Switching Logic:** Effluent outflow remains zero during semi-batch filling until the liquid level reaches the design overflow height ($h_{\text{design}} = 5\text{ m}$), transitioning the system smoothly into continuous operation.
* **Thermal & Reaction Dynamics:** Exothermic heat of reaction is removed via an external cooling water jacket, coupled with temperature-dependent Arrhenius kinetics:

$$
k_i = k_{i,0} \exp\left(-\frac{E_i}{RT}\right)
$$

## Repository Structure

| File | Description |
| :--- | :--- |
| `CSTR_DynamicSimulation.m` | Solves the coupled system of ODEs for reactor liquid level ($h$), component concentrations ($C_A, C_B, C_C$), reactor temperature ($T$), and cooling jacket temperature ($T_j$). Implements the level-switching condition and verifies model behaviour against limiting cases. |
| `StartUpTime.m` | Solves the steady-state algebraic equations using `fsolve` (`TolFun = 1e-8`, `TolX = 1e-8`) and determines the start-up duration required for product concentration $C_C$ to enter and remain within $\pm 5\%$ of its true steady-state value. |

## Key Numerical Considerations
* **Singularity Avoidance:** Because the reactor starts empty ($V = 0$), dividing by volume in the component and energy balances creates a numerical singularity at $t = 0$. The solver handles small initial volumes safely before liquid accumulates.
* **Discontinuity Handling:** Implements conditional outlet flow switching at $h = h_{\text{design}}$ without destabilising the ODE integrator.

## Simulation Results

### 1. Product Concentration & Steady-State Start-Up Duration

<img width="1395" height="912" alt="DynamicSimulation" src="https://github.com/user-attachments/assets/2c95a9be-f1cd-4225-86f9-6fc4faf873f6" />

> **Figure 1:** Product concentration trajectory ($C_C$) evaluated against the true steady-state solution ($C_{C,\text{ss}} \approx 0.224\text{ M}$, dashed horizontal line) and its $\pm 5\%$ tolerance band (dotted horizontal lines). Although $C_C$ initially crosses the steady-state value around $t \approx 500\text{ s}$ and peaks near $0.247\text{ M}$ during semi-batch filling, the vertical dashed line at **$t \approx 1670\text{ s}$** marks the true start-up duration—the point after which $C_C$ enters and permanently remains within $\pm 5\%$ of steady state.

### 2. Dynamic Component Concentrations & Reactor Filling Profile

<img width="1412" height="912" alt="StartUpTime" src="https://github.com/user-attachments/assets/d804bcab-4e1d-4867-abfc-a03f2a5fb773" />

> **Figure 2:** Transient component concentrations ($C_A, C_B, C_C$ in $\text{M}$) and reactor liquid level ($h$ in $\text{m}$) over $4000\text{ s}$. 
> * **Hydrodynamic Transition (Bottom):** Starting from an empty vessel ($h_0 = 0\text{ m}$), the liquid level rises linearly during semi-batch filling until reaching the design overflow level ($h_{\text{design}} = 5\text{ m}$) at $t \approx 1000\text{ s}$, where effluent outflow initiates and maintains constant volume.
> * **Reaction Dynamics (Top):** Reactants $C_A$ and $C_B$ are consumed as product $C_C$ forms, showing a slight overshoot near $t \approx 1000\text{ s}$ at the onset of continuous outflow before settling into steady-state operation ($C_A \approx 0.41\text{ M}$, $C_B \approx 0.28\text{ M}$, $C_C \approx 0.22\text{ M}$).

## How to Run
1. Clone or download this repository.
2. Open MATLAB and set your working directory to the repository folder.
3. Run `CSTR_DynamicSimulation` in the Command Window to generate dynamic start-up concentration, level, and temperature profiles.
4. Run `StartUpTime` to compute steady-state convergence and start-up duration metrics.

