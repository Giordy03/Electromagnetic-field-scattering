# Electromagnetic-field-scattering
Non-destructive testing of a single layer of polymer material

## Project overview 
This project implements forward and inverse electromagnetic scattering problems for non-destructive testing of a single magnetic polymer layer. Using TE-polarized plane waves at 4 GHz, the system determines layer properties (permeability and thickness) from reflection coefficient measurements at multiple incident angles.

### Forward problem
- Solve boundary conditions for reflection and transmission coefficients
- Express solutions in matrix form
- Compute angular dependence of coefficients (0° - 90°)
- Verify energy conservation using Poynting vector

### Inverse problem
- Determine unknown permeability (μᵣ₂) and thickness (h) from measurements
- Use reflection coefficients at two incident angles
- Create 2D search space and minimise the error metric
- Analyse solution uniqueness and parameter sensitivity
- Study optimal angle selection strategy

#### University Information
- **University**: Technische Universiteit Delft, Netherlands 
- **Course**: Electromagnetism - Track scattering of EM waves
- **Department**: Department of Microelectronics 
- **Semester/Year**: Fall semester 2025-2026
