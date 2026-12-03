# CSTR Start-up Process Modelling

First-principles dynamic mathematical modelling and MATLAB simulation of a jacketed exothermic reactor start-up process.

## Process Overview
The system models the unsteady-state start-up of a continuous stirred-tank reactor (CSTR) producing component **C** from feed **A** (with intermediate/by-product **B**):
* **Initial State:** The vessel starts completely empty ($V_0 = 0$) with only an inlet feed stream active.
* **Level-Switching Logic:** Outlet flow remains zero until the liquid level reaches the overflow weir height ($h_{\max} = 1\text{ m}$), transitioning the unit smoothly from semi-batch filling to continuous operation.
* **Thermal Dynamics:** Exothermic reaction heat is removed via an external cooling water jacket, coupled with Arrhenius reaction kinetics:

$$
k_i = k_{i,0} \exp\left(-\frac{E_i}{RT}\right)
$$

## Repository Structure

| File | Description |
| :--- | :--- |
| `CSTR_DynamicSimulation.m` | Solves the coupled system of ODEs for reactor liquid level ($h$), component concentrations ($C_A, C_B, C_C$), reactor temperature ($T$), and jacket temperature ($T_j$). Implements the level-switching condition and verifies model behaviour against limiting cases. |
| `StartUpTime.m` | Solves the steady-state algebraic equations using `fsolve` (tightened to `1e-8` tolerances) and determines the start-up duration required for product concentration $C_C$ to reach within 5% of its true steady-state value. |

## Key Numerical Considerations
* **Singularity Avoidance:** Because the reactor starts empty ($V = 0$), dividing by volume in the component and energy balances creates a numerical singularity at $t = 0$. The solver handles small initial volumes safely before liquid accumulates.
* **Discontinuity Handling:** Implements conditional outlet flow switching at $h = h_{\max}$ without destabilising the ODE integrator.

## How to Run
1. Clone or download this repository.
2. Open MATLAB and set your working directory to the repository folder.
3. Run `CSTR_DynamicSimulation` in the Command Window to generate dynamic start-up concentration, level, and temperature profiles.
4. Run `StartUpTime` to compute steady-state convergence and start-up duration metrics.
