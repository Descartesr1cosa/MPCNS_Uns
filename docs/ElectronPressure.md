# Electron pressure

Use the same physics.txt setting in coarse and fine stages. Start with the
existing templates, which have Hall and ambipolar coupling enabled.

```text
bool is_Electron_Pressure 1
bool is_Ambipolar_Efield 1
bool is_Hall_Efield 1
```

All three models use the existing dimensionless pressure scale and gamma.
The electron pressure starts from the sum of ion pressures unless a scalar
cell field named `p_e` is present in init_fields. The existing field `p`
remains the ion pressure sum. Only the evolved mode writes `p_e` to VTK and
global fields. Native CPU restarts also store the last implicit edge correction
when available. Mesh refinement transfers cell pressure and drops the edge guess.

For smooth adiabatic flow, q = p_e^(1/gamma) satisfies a continuity equation.
The solver upwinds q with the face-averaged electron velocity u+ - alpha J.
The coefficient alpha is the same tapered Hall coefficient used by induction.
The extra CFL limit includes the electron drift and sqrt(gamma p_e / n_eff).
Inflow prescribes the ion pressure sum (including lunar wave changes).
Outflow extrapolates, walls block transport, and the absorbing Moon admits
outward loss only. Cell pressure gradients supply the ambipolar force and work.
The original edge pressure differences and CT operators use the same p_e.

Mars sends p_e/(n_e k_B) in physical units to the reaction network, transfers
electron sources out of the ion energy equations, deposits 1 eV per photoelectron
and treats recombination loss implicitly. Mercury adds the internal energy of
new electrons at the configured neutral temperature. The Moon is adiabatic.
These are reduced sources. No electron heat conduction, electron-ion thermal
equilibration, CO2 cooling, or resistive electron heating is included.
The method is first order in electron transport and does not impose a
shock heating partition or exact total energy conservation.

References: Toth et al. (2012), eqs. 45–51 and 25. Ma et al. (2019), eq. 9.

Build test_electron and run ctest -R test_electron. For face data use
`mpirun -np 2 ./tests/test_electron 64 output_prefix_` in the build folder.
The test uses a wrapped halo on the Cartesian single-step stencil, 8 z layers,
the production ambipolar EMF and Faraday update, and a manufactured Hall drift.
