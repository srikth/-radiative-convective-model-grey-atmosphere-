# Radiative–Convective Model of a Grey Atmosphere

**Numerical Modelling of Atmospheric Energy Balance, Radiative Forcing, and Water-Vapour Feedback**

## Overview

This project implements a one-dimensional radiative–convective equilibrium model of a grey atmosphere using Python.

The model investigates how atmospheric temperature profiles respond to changes in longwave radiative forcing and examines the influence of water-vapour feedback on surface warming and climate sensitivity.

A multilayer atmospheric framework is developed to simulate radiative energy transfer, convective adjustment, and surface energy balance. The model compares three climate configurations:

1. Baseline atmospheric equilibrium.
2. Radiative forcing without water-vapour feedback.
3. Radiative forcing with water-vapour feedback.

The objective is to understand the physical mechanisms governing atmospheric temperature distribution and the amplification of warming through positive water-vapour feedback.

## Research Objectives

- Develop a numerical radiative–convective equilibrium model.
- Simulate vertical atmospheric temperature profiles.
- Investigate longwave radiative transfer through atmospheric layers.
- Examine the effects of radiative forcing on surface temperature.
- Implement convective adjustment using a critical atmospheric lapse rate.
- Evaluate water-vapour feedback and its influence on climate sensitivity.
- Quantify the amplification of surface warming under different feedback conditions.

## Physical Model and Methodology

### 1. Grey Atmosphere Representation

The atmosphere is represented using 30 vertical layers, with atmospheric pressure decreasing with altitude.

The model uses a simplified grey-atmosphere approximation in which longwave radiative absorption and emission are represented through layer-dependent optical depths.

The Stefan–Boltzmann law describes thermal radiation:

\[
F=\sigma T^4
\]

where:

- \(\sigma\) is the Stefan–Boltzmann constant.
- \(T\) is the absolute temperature.

### 2. Radiative Transfer

Radiative energy transfer is calculated using upward and downward longwave fluxes.

Each atmospheric layer absorbs and emits radiation according to its effective emissivity:

\[
\epsilon_i=1-\exp(-1.66\tau_i)
\]

where \(\tau_i\) represents the optical depth of the atmospheric layer.

The model calculates radiative heating and cooling throughout the atmosphere and determines the outgoing longwave radiation (OLR).

### 3. Convective Adjustment

Convective adjustment is implemented to maintain atmospheric stability.

The model uses a critical lapse rate of:

\[
\Gamma=6.5\ \text{K/km}
\]

When the temperature difference between adjacent atmospheric layers exceeds the specified lapse-rate limit, the temperatures are adjusted using heat-capacity-weighted energy redistribution.

This process represents the simplified redistribution of thermal energy through convection.

### 4. Radiative Forcing

A radiative forcing perturbation is introduced by increasing atmospheric optical depth.

The target forcing is:

\[
F=3.7\ \text{W/m}^2
\]

This corresponds to the conventional approximate radiative forcing associated with a doubling of atmospheric CO₂ concentration.

A bisection algorithm determines the optical-depth increase required to achieve the target forcing.

### 5. Water-Vapour Feedback

Water-vapour feedback is incorporated by allowing atmospheric water-vapour optical depth to increase exponentially with surface temperature.

The parameterization is:

\[
\tau_{wv}=\tau_{wv,0}
\exp[\beta(T_s-T_{s,0})]
\]

where:

- \(\tau_{wv,0}\) is the reference water-vapour optical depth.
- \(\beta\) is the temperature-dependent water-vapour response parameter.
- \(T_s\) is the surface temperature.
- \(T_{s,0}\) is the baseline surface temperature.

This allows the model to compare atmospheric warming with and without water-vapour feedback.

## Simulation Scenarios

Three configurations are evaluated:

| Scenario | Description |
|---|---|
| Baseline | Initial radiative–convective equilibrium |
| No feedback | Radiative forcing with fixed water-vapour optical depth |
| Water-vapour feedback | Radiative forcing with temperature-dependent water-vapour optical depth |

The model evaluates changes in surface temperature, atmospheric temperature profiles, and radiative energy balance.

## Results and Visualization

### Radiative–Convective Equilibrium

The resulting temperature profiles illustrate the vertical atmospheric temperature structure under the three simulation scenarios.

![Radiative Convective Equilibrium](rce_profiles.png)

### Key Observations

- The atmosphere exhibits a decrease in temperature with increasing altitude.
- Radiative forcing modifies the atmospheric temperature distribution.
- Water-vapour feedback introduces additional longwave optical depth as surface temperature increases.
- The feedback scenario produces greater surface warming than the no-feedback scenario in the model.
- Comparing the scenarios demonstrates how positive water-vapour feedback can amplify the climate response to radiative forcing.

### Climate Sensitivity

The model calculates surface temperature response per unit radiative forcing:

\[
\lambda=\frac{\Delta T_s}{F}
\]

where:

- \(\Delta T_s\) is the change in surface temperature.
- \(F\) is the applied radiative forcing.

A feedback amplification factor is also calculated:

\[
A=\frac{\Delta T_{s,\text{feedback}}}
{\Delta T_{s,\text{no feedback}}}
\]

These quantities provide a numerical comparison of climate responses under different feedback assumptions.

## Technology Stack

| Tool | Application |
|---|---|
| Python | Numerical modelling and simulation |
| NumPy | Array operations and numerical computation |
| Matplotlib | Atmospheric temperature profile visualization |
| Stefan–Boltzmann Law | Thermal radiation modelling |
| Radiative Transfer | Atmospheric energy exchange |
| Bisection Method | Radiative forcing calibration |
| Convective Adjustment | Atmospheric stability modelling |

## Installation and Execution

### 1. Clone the repository

```bash
git clone https://github.com/srikth/-radiative-convective-model-grey-atmosphere-.git
```

### 2. Navigate to the project directory

```bash
cd -radiative-convective-model-grey-atmosphere-
```

### 3. Install dependencies

```bash
pip install numpy matplotlib
```

### 4. Run the simulation

```bash
python main.py
```

The program calculates:

- Baseline surface temperature.
- Top-of-atmosphere energy imbalance.
- Optical-depth increase required for the target radiative forcing.
- Surface warming without water-vapour feedback.
- Surface warming with water-vapour feedback.
- Climate feedback amplification factor.

The simulation also generates the atmospheric temperature profile visualization:

`rce_profiles.png`

## Project Structure

```text
radiative-convective-model-grey-atmosphere/
│
├── main.py
├── rce_profiles.png
└── README.md
```

## Model Parameters

| Parameter | Value |
|---|---:|
| Atmospheric layers | 30 |
| Solar constant | 1361 W/m² |
| Planetary albedo | 0.30 |
| Critical lapse rate | 6.5 K/km |
| Atmospheric scale height | 7.5 km |
| Reference CO₂-like optical depth | 0.8 |
| Reference water-vapour optical depth | 0.85 |
| Water-vapour response parameter | 0.07 K⁻¹ |
| Target radiative forcing | 3.7 W/m² |
| Surface heat capacity | 1 × 10⁶ J/m²/K |

## Limitations and Future Work

This implementation is an illustrative simplified atmospheric model rather than a comprehensive climate prediction system.

Potential improvements include:

- Introducing wavelength-dependent radiative transfer.
- Incorporating realistic atmospheric temperature and humidity observations.
- Modelling additional greenhouse gases.
- Improving water-vapour feedback using physically based humidity profiles.
- Exploring different atmospheric lapse rates.
- Investigating cloud and surface-albedo feedback mechanisms.
- Comparing model outputs with observational and reanalysis datasets.
- Performing sensitivity analysis across atmospheric optical-depth parameters.

## Conclusion

This project demonstrates the application of numerical methods and physical modelling to atmospheric science.

By combining radiative transfer, convective adjustment, and temperature-dependent water-vapour optical depth, the model provides an illustrative framework for investigating atmospheric thermal structure, radiative forcing, and positive climate feedback mechanisms.

**Research Areas:** Atmospheric Physics | Climate Modelling | Radiative Transfer | Computational Physics | Numerical Simulation | Scientific Computing

---

**Author:** Srikanth Shanmugam

**GitHub:** [@srikth](https://github.com/srikth)

**Repository:** [Radiative–Convective Grey Atmosphere Model](https://github.com/srikth/-radiative-convective-model-grey-atmosphere-)
