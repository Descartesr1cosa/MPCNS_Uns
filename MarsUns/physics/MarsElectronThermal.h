#pragma once
// Local pressure source of Ma et al. (2019), eqs. 8-9. No spatial operators.
// Used without changes by the MPI solver and the CUDA Mars kernel.
#include "MarsSpecies.h"
#include <cmath>

#ifdef __CUDACC__
#define MARS_THERMAL_HD __host__ __device__ inline
#else
#define MARS_THERMAL_HD inline
#endif

namespace MARS {
namespace thermal {

constexpr double electron_mass = 9.1093837015e-31; // kg
constexpr double eV_J = 1.602176634e-19;

struct Rates {
    double elastic, rotation, vibration; // electron temperature relaxation frequencies [1/s]
    double coulomb;                      // electron-ion momentum coefficient [cm^3/s]
};

MARS_THERMAL_HD double transfer(double mass)
{
    return 2.0 * electron_mass / (electron_mass + mass);
}

// Inputs: K, cm^-3, kg, J/K. Only the three major neutrals of Ma (2019).
// Keep low-energy fits bounded outside the thermal ionosphere. Do not
// clip the actual temperature differences or set the state to the fit limit.
MARS_THERMAL_HD Rates rates(double Te, double gamma, double kB,
                            const double *neutral, const double *mass)
{
    const double t = fmax(Te, 50.0);
    const double x = fmin(t, 6000.0);
    // Schunk & Nagy (2009) Table 4.6 and Eq. 4.144, singly charged ions.
    const double co2 = 3.68e-8 * neutral[CO2] * (1.0 + 4.1e-11 * pow(fabs(4500.0-x), 2.93));
    const double o = 8.9e-11 * neutral[O] * (1.0 + 5.7e-4*x) * sqrt(x);
    const double h = 4.5e-9 * neutral[H] * (1.0 - 1.35e-4*x) * sqrt(x);
    // Matta et al. (2014) A12/A13 are energies in eV cm^-3 s^-1.
    // Divide by ne kB, multiply by gamma-1 once to get pressure relaxation.
    const double scale = (gamma-1.0) * eV_J / kB * neutral[CO2] / sqrt(t);
    return {transfer(mass[CO2])*co2 + transfer(mass[O])*o + transfer(mass[H])*h,
            5.8e-14*scale, 3.35e-14*scale, 54.5/(t*sqrt(t))};
}

// pe is the photoheated, recombined predictor. Retain its BE denominator
// so that recombination uses the final electron pressure in the joint solve.
// pi and pe have the same pressure units. capacity = ne kB in those units/K.
// With no neutral bath or chemistry the sum of ion and electron p is invariant.
MARS_THERMAL_HD void exchange(double &pe, double *pi, const double *ni, double ne,
                               const double *mass, double capacity, double Tn,
                               const Rates &r, double dt_s, double recomb_den, double floor_p)
{
    const double b = dt_s * (r.elastic + r.rotation + r.vibration);
    double rhs = recomb_den*pe + b*capacity*Tn;
    double diag = recomb_den + b;
    double w[NumSpecies];
    for (unsigned s=0; s<NumSpecies; ++s) {
        const double beta = dt_s * transfer(mass[s]) * r.coulomb * ne;
        w[s] = ni[s] > 0.0 ? beta/(1.0+beta) : 0.0;
        rhs += w[s]*pi[s];
        diag += w[s]*(ni[s]/ne);
    }
    // Eliminate all ion temperatures. A trace ion already at its floor
    // cannot donate additional energy. Remove saturated donors and re-solve.
    unsigned fixed = 0;
    for (unsigned pass=0; pass<=NumSpecies; ++pass) {
        pe = rhs/diag;
        if (pe < floor_p) pe = floor_p;
        const unsigned before = fixed;
        for (unsigned s=0; s<NumSpecies; ++s) {
            if (fixed & (1u<<s)) continue;
            const double fraction = ni[s]/ne;
            if (pi[s]+w[s]*(fraction*pe-pi[s]) < floor_p) {
                rhs += (pi[s]-floor_p)-w[s]*pi[s];
                diag -= w[s]*fraction;
                fixed |= 1u<<s;
            }
        }
        if (fixed == before) break;
    }
    for (unsigned s=0; s<NumSpecies; ++s)
        pi[s] = (fixed & (1u<<s)) ? floor_p : pi[s]+w[s]*((ni[s]/ne)*pe-pi[s]);
}

// Called after the chemistry density solve. Only ion internal energies
// and electron pressure change. Each cell is independent.
MARS_THERMAL_HD bool update(double &pe, double *const *U, const double *mass,
                            const double *neutral, double gamma, double kB,
                            double rho_ref, double p_ref, double Tn, double dt_s,
                            double recomb_den, double floor_p)
{
    double ni[NumSpecies], pi[NumSpecies], kinetic[NumSpecies], ne=0.0;
    for (unsigned s=0; s<NumSpecies; ++s) {
        const double *u=U[s];
        ni[s] = u[0]*rho_ref*1.e-6/mass[s];
        ne += ni[s];
        kinetic[s] = 0.5*(u[1]*u[1]+u[2]*u[2]+u[3]*u[3])/u[0];
        pi[s] = fmax(floor_p,(gamma-1.)*(u[4]-kinetic[s]));
    }
    if (!(ne > 0.0)) return false;
    const double capacity = ne*1.e6*kB/p_ref;
    const Rates r=rates(pe/capacity,gamma,kB,neutral,mass);
    exchange(pe,pi,ni,ne,mass,capacity,Tn,r,dt_s,recomb_den,floor_p);
    if (!std::isfinite(pe)) return false;
    for (unsigned s=0; s<NumSpecies; ++s) {
        U[s][4] = kinetic[s]+pi[s]/(gamma-1.0);
        if (!std::isfinite(U[s][4])) return false;
    }
    return true;
}
} // namespace thermal
} // namespace MARS
#undef MARS_THERMAL_HD
