# Course Tree -- mini-climate-physics

## Prerequisites

```
Calculus (PDEs) + Linear Algebra
    |
Classical Mechanics -> Thermodynamics -> Statistical Physics
    |                    |
    +---- Electromagnetism (radiative transfer)
    |
Geophysical Fluid Dynamics
    |
Climate Physics
    |
    +--- Carbon Cycle
    +--- Paleoclimate
    +--- Climate Impacts / TCRE
```

## Dependency Graph (Internal)

```
climate_physics.h (types + constants)
    |
    +--- energy_balance.c
    +--- radiation.c
    +--- thermodynamics.c
    +--- fluid_dynamics.c
    +--- carbon_cycle.c
    +--- paleoclimate.c
    +--- climate_utility.c
```

## Knowledge Prerequisites

1. Energy Balance: Stefan-Boltzmann, energy conservation
2. Radiation: Planck function, EM spectrum, integral calculus
3. Thermodynamics: First Law, ideal gas, Clausius-Clapeyron
4. Fluid Dynamics: Coriolis, Navier-Stokes on rotating sphere
5. Carbon Cycle: Mass balance, chemical equilibria
6. Paleoclimate: Orbital mechanics, isotope geochemistry
