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
These are the default sources in evolved mode. For the additional Mars
thermal exchanges see below. Electron heat conduction and resistive electron
heating are outside this model.
The method is first order in electron transport and does not impose a
shock heating partition or exact total energy conservation.

References: Toth et al. (2012), eqs. 45–51 and 25. Ma et al. (2019), eq. 9.

Build test_electron and run ctest -R test_electron. For face data use
`mpirun -np 2 ./tests/test_electron 64 output_prefix_` in the build folder.
The test uses a wrapped halo on the Cartesian single-step stencil, 8 z layers,
the production ambipolar EMF and Faraday update, and a manufactured Hall drift.

## Mars thermal sources

Use these settings together in the Mars stages and rebuild the solver.
Regenerate GPU bundles when changing parameters. Old bundles keep the
thermal sources off through the zero-valued reserved integer.

    bool is_Electron_Pressure 1
    bool is_Mars_Electron_Thermal 1
    int  mars_electron_Tn_K 134

The Mars switch defaults to 0 and requires evolved electron pressure.
Tn must be a positive integer in kelvin. Ma et al. (2019), equations
8 and 9 (https://doi.org/10.1029/2019JA027091), use 134 K at solar maximum
and 117 K at minimum. This parameter only sets the electron-neutral bath.
It does not switch atmospheric profiles, chemical production temperatures
or wall_T. All ten singly charged ions participate in this implementation.

After the local chemistry solve use number densities in cm^-3, seconds and
kelvin. Set C = 1e6 ne kB / p_ref and D = 1 + dt L / ne for the electron
loss rate L in cm^-3 s^-1. Predict pbar from photoheating and recombination.
Freeze frequencies at Te = pbar / C for the following backward Euler solve.
For each collision partner j set a_j = 2 me / (me + mj).
Use T = max(50, Te) and x = min(6000, T). Only rates use these fit limits.
The upper limit prevents the elastic H fit from reversing sign in hot plasma.

    K = 54.5 / T^1.5
    nu_CO2 = 3.68e-8 n_CO2 (1 + 4.1e-11 |4500-x|^2.93)
    nu_O = 8.9e-11 n_O (1 + 5.7e-4 x) sqrt(x)
    nu_H = 4.5e-9 n_H (1 - 1.35e-4 x) sqrt(x)
    lambda_R,V = (gamma-1) eV_J / kB (5.8e-14, 3.35e-14) n_CO2 / sqrt(T)
    b = dt (sum_j a_j nu_j + lambda_R + lambda_V)
    beta_i = dt a_i K ne
    w_i = beta_i / (1 + beta_i)
    pe_new = (D pbar + b C Tn + sum_i w_i pi) / (D + b + sum_i w_i ni / ne)
    pi_new = pi + w_i ((ni / ne) pe_new - pi)

Here pi is the post-chemistry ion pressure. Re-solve for saturated donors
at the pressure floor. Exchange has opposite signs in electron and ion
internal energy. The neutral bath is fixed. Each ion keeps its kinetic
energy. VTK includes T_e_K in evolved mode. With thermal sources on, the
additional S_ei_Pa_s, S_en_Pa_s, S_CO2_rot_Pa_s and S_CO2_vib_Pa_s fields
are instantaneous rates at the output state. Positive heats electrons.
They are not time-integrated increments or floor corrections.

Momentum rates follow Schunk and Nagy (2009), Table 4.6 and equation 4.144.
CO2 rotational and vibrational energy loss coefficients use Matta et al.
(2014), Appendix A12-A13, https://sirius.bu.edu/withers/pppp/pdf/matta2014a.pdf .
The conversion from energy rates to pressure rates includes gamma-1 once.
