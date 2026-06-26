# Course Tree — mini-medical-physics

## Prerequisite Dependencies

```
mini-medical-physics/
│
├── Requires: mini-classical-mechanics (Hamiltonian mechanics)
│             └── For: Bloch equations (spin dynamics)
│
├── Requires: mini-electromagnetism (Maxwell's equations)
│             └── For: Larmor precession (B field), Faraday's law (RF coils)
│                       EM wave propagation (ultrasound analogy)
│
├── Requires: mini-quantum-mechanics (spin, angular momentum)
│             └── For: NMR quantum description (spin-1/2)
│
├── Requires: mini-nuclear-physics (isotopes, decay)
│             └── For: Radioactive decay, radiopharmaceuticals
│
├── Requires: mini-fluid-dynamics
│             └── For: Blood flow Doppler, acoustic wave propagation
│
├── Requires: mini-computational-physics (MC, RK4)
│             └── For: Monte Carlo transport, Bloch ODE integration
│
└── Requires: mini-solid-state-physics
              └── For: Scintillator/PMT physics, semiconductor detectors
```

## Internal Module Dependencies

```
medical_physics.h (types, constants, utilities)
│
├── radiology_physics.h → radiology_physics.c
│   └── (X-ray attenuation, HU, CTDI, Compton, PE)
│
├── radiation_dosimetry.h → radiation_dosimetry.c
│   └── (Bethe-Bloch, PDD, TMR, MU, ICRP weighting)
│
├── mri_physics.h → mri_physics.c
│   └── (Bloch RK4, signal equations, k-space, slice selection)
│
├── nuclear_medicine.h → nuclear_medicine.c
│   └── (Decay, MIRD, SUV, PET physics)
│
├── ultrasound_physics.c
│   └── (Impedance, attenuation, Doppler, resolution)
│
├── radiation_protection.c
│   └── (Shielding, ALARA, barrier design)
│
├── image_quality.c
│   └── (SNR/CNR, MTF, DQE, Rose model)
│
├── monte_carlo.c
│   └── (Photon transport, variance reduction)
│
└── medical_physics_util.c
    └── (Math: interpolation, integration, stats)
```
