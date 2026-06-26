# Gap Report — mini-medical-physics

## Current Gaps

### L8: Advanced Topics (2 items implemented out of 6 planned)

| # | Topic | Priority | Status |
|---|-------|----------|--------|
| 1 | Track-length estimator (MC variance reduction) | HIGH | ✅ Implemented |
| 2 | Dual-energy material decomposition | MED | ✅ Implemented |
| 3 | PET NECR analysis | MED | ✅ Implemented |
| 4 | Interaction forcing (MC variance reduction) | MED | ✅ Implemented |
| 5 | 4D-CT motion management | LOW | ❌ Not implemented |
| 6 | IMRT/VMAT fluence optimization | LOW | ❌ Not implemented |

### L9: Research Frontiers (documented only)

| # | Topic | Priority | Status |
|---|-------|----------|--------|
| 1 | FLASH radiotherapy | LOW | 📝 Documented |
| 2 | MR-linac integration | LOW | 📝 Documented |
| 3 | AI/ML in medical imaging | LOW | 📝 Documented |

## Resolved Gaps (during this completion round)

All L1-L7 gaps resolved. Core physics implementations cover:
- Radiological physics: attenuation, HU, CT dosimetry
- Radiation dosimetry: Bethe-Bloch, PDD, TMR, MU calculation
- MRI physics: Bloch equations, signal equations, slice selection
- Nuclear medicine: decay, MIRD, SUV, PET physics
- Ultrasound: impedance, attenuation, Doppler, resolution
- Radiation protection: shielding, ALARA, barrier design
- Image quality: SNR/CNR, MTF, DQE, Rose model
- Monte Carlo: photon transport, variance reduction
