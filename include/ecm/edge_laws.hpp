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

        //--------------------------------------------------------------------------------
        // Maxwell: the spring sits in series with the dashpot, so its rest length relaxes
        // towards the current length. The update is exact at fixed length, so any step works.
        inline double maxwell_decay(const double dt, const double tau) noexcept
        {
            return (tau > 0.0) ? std::exp(-dt / tau) : 0.0;
        }

        struct maxwell_step
        {
            double rest;      // updated internal rest length [m]
            double extension; // extension carried by the spring [m]
            double heat;      // energy lost in the dashpot over the step [J per metre of depth]
        };

        inline maxwell_step maxwell_relax(double rest, const double l0, const double growth_increment,
                                          const double l, const double decay, const double K) noexcept
        {
            rest += l0 * growth_increment;
            const double before = rest;
            rest = l + (rest - l) * decay;
            const double heat = 0.5 * K * ((l - before) + (l - rest)) * (rest - before);
            return {rest, l - rest, heat};
        }

        //--------------------------------------------------------------------------------
        // Ogden, incompressible and in plane strain: the depth stretch is one and the
        // thickness takes up the volume change. mu0 is the small strain shear modulus;
        // when the deck gives none it is taken from E and nu.
        inline double ogden_mu0_from(const double E, const double nu, const double mu_given) noexcept
        {
            if (mu_given > 0.0) return mu_given;
            return E / (2.0 * (1.0 + nu));
        }

        // One term with mu_1 chosen so that the small strain shear modulus is mu0
        inline double ogden_mu1(const double mu0, const double alpha) noexcept
        {
            return (alpha != 0.0) ? 2.0 * mu0 / alpha : 0.0;
        }

        inline double ogden_edge_force(const double mu0, const double alpha, const double h,
                                       const double lam) noexcept
        {
            if (lam <= 0.0) return 0.0;
            const double mu1 = ogden_mu1(mu0, alpha);
            return h * mu1 * (std::pow(lam, alpha - 1.0) - std::pow(lam, -alpha - 1.0));
        }

        inline double ogden_edge_energy(const double mu0, const double alpha, const double h,
                                        const double l0, const double lam) noexcept
        {
            if (lam <= 0.0 || alpha == 0.0) return 0.0;
            const double mu1 = ogden_mu1(mu0, alpha);
            return h * l0 * (mu1 / alpha) * (std::pow(lam, alpha) + std::pow(lam, -alpha) - 2.0);
        }

        // Bending modulus of a thin plate of thickness h, used when the deck gives a multiplier
        inline double plate_bending_modulus(const double E, const double h, const double nu) noexcept
        {
            return E * h * h * h / (12.0 * (1.0 - nu * nu));
        }
    }
}

#endif
