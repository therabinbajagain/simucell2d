#ifndef SIMUCELL2D_EDGE_LAWS_HPP
#define SIMUCELL2D_EDGE_LAWS_HPP

#include <cmath>
#include <vector>

/*
    The constitutive laws of one ECM edge, written as pure functions so a test can call
    the same arithmetic the solver runs.

    Symbols
        E      Young modulus of the matrix                     [Pa]
        h      thickness of the sheet the line sections         [m]
        nu     Poisson ratio                                    [-]
        eta    viscosity of the matrix                          [Pa s]
        K      edge stiffness, force per unit extension         [N/m]
        eta_e  edge dashpot constant                            [N s/m]
        l0     rest length of the edge                          [m]
        l      current length of the edge                       [m]
        lam    stretch of the edge, l / l0                      [-]
        mu0    small strain shear modulus                       [Pa]

    Forces are per metre of depth. A positive force is tensile, so it pulls the two ends
    of the edge towards each other.
*/

namespace sc2d
{
    namespace ecm
    {
        // A bar of cross section h by one metre of depth
        inline double edge_stiffness(const double E, const double h, const double l0) noexcept
        {
            return (l0 > 0.0) ? E * h / l0 : 0.0;
        }

        inline double edge_viscosity(const double eta, const double h, const double l0) noexcept
        {
            return (l0 > 0.0) ? eta * h / l0 : 0.0;
        }

        inline double relaxation_time(const double eta_e, const double K) noexcept
        {
            return (K > 0.0) ? eta_e / K : 0.0;
        }

        //--------------------------------------------------------------------------------
        // Hookean, and the spring branch of Kelvin-Voigt
        inline double spring_force(const double K, const double extension) noexcept
        {
            return K * extension;
        }

        inline double spring_energy(const double K, const double extension) noexcept
        {
            return 0.5 * K * extension * extension;
        }

        //--------------------------------------------------------------------------------
        // Kelvin-Voigt dashpot, in parallel with the spring
        inline double kvm_dashpot_force(const double eta_e, const double v_rel) noexcept
        {
            return eta_e * v_rel;
        }

        inline double kvm_dashpot_heat(const double eta_e, const double v_rel, const double dt) noexcept
        {
            return eta_e * v_rel * v_rel * dt;
        }
    }
}

#endif
