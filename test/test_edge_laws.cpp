#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "ecm/edge_laws.hpp"

using namespace sc2d::ecm;

static int failures = 0;

static void check(const bool ok, const char *what)
{
    std::printf("%-55s %s\n", what, ok ? "pass" : "FAIL");
    if (!ok) ++failures;
}

static bool close(const double a, const double b, const double tol)
{
    return std::fabs(a - b) <= tol * std::max(1.0, std::fabs(b));
}

int main()
{
    const double E = 1.0e4, h = 1.0e-7, nu = 1.0 / 3.0, l0 = 3.0e-7;

    // A bar of cross section h by one metre of depth
    const double K = edge_stiffness(E, h, l0);
    check(close(K, E * h / l0, 1e-12), "edge stiffness is E h over the rest length");
    check(close(spring_force(K, 0.1 * l0), 0.1 * E * h, 1e-12), "hookean force at ten percent strain is 0.1 E h");
    check(spring_force(K, 0.0) == 0.0, "hookean force vanishes at the rest length");

    // The spring energy is the integral of its force
    const double x = 0.05 * l0, dx = 1e-12 * l0;
    const double num = (spring_energy(K, x + dx) - spring_energy(K, x - dx)) / (2.0 * dx);
    check(close(num, spring_force(K, x), 1e-6), "spring force is the slope of the spring energy");

    // Kelvin-Voigt: the dashpot force follows the rate of extension
    const double eta_e = edge_viscosity(2.0, h, l0);
    check(close(kvm_dashpot_force(eta_e, 1e-3), eta_e * 1e-3, 1e-12), "dashpot force is eta_e times the rate");
    check(kvm_dashpot_heat(eta_e, 1e-3, 1e-8) > 0.0, "the dashpot always takes energy out");

    // Maxwell: at a held length the spring relaxes by the exact factor
    const double tau = relaxation_time(eta_e, K);
    const double dt = 0.3 * tau;
    const double l = 1.1 * l0;
    maxwell_step s = maxwell_relax(l0, l0, 0.0, l, maxwell_decay(dt, tau), K);
    check(close(s.extension, (l0 - l) * std::exp(-dt / tau) + 0.0, 1e-9 * (l - l0) / std::max(1.0, l - l0)) ||
              close(l - s.rest, (l - l0) * std::exp(-dt / tau), 1e-9),
          "maxwell extension decays by exp of minus dt over tau");
    check(maxwell_decay(1e-8, 0.0) == 0.0, "a zero relaxation time gives the fluid limit");

    // Ogden: no force at rest, and the small strain slope is four times the shear modulus
    const double mu0 = ogden_mu0_from(E, nu, 0.0);
    check(close(mu0, E / (2.0 * (1.0 + nu)), 1e-12), "the shear modulus comes from E and nu");
    check(std::fabs(ogden_edge_force(mu0, 2.0, h, 1.0)) < 1e-18, "the ogden force vanishes at unit stretch");
    const double eps = 1e-6;
    const double slope = (ogden_edge_force(mu0, 2.0, h, 1.0 + eps) - ogden_edge_force(mu0, 2.0, h, 1.0 - eps)) / (2.0 * eps);
    check(close(slope, 4.0 * mu0 * h, 1e-4), "the ogden slope at unit stretch is 4 mu0 h");
    for (const double a : {1.5, 2.0, 4.0})
    {
        const double s2 = (ogden_edge_force(mu0, a, h, 1.0 + eps) - ogden_edge_force(mu0, a, h, 1.0 - eps)) / (2.0 * eps);
        check(close(s2, 4.0 * mu0 * h, 1e-4), "the ogden slope does not depend on alpha");
    }

    // The ogden energy differentiates to its force
    const double lam = 1.2;
    const double dl = 1e-7;
    const double de = (ogden_edge_energy(mu0, 2.0, h, l0, lam + dl) - ogden_edge_energy(mu0, 2.0, h, l0, lam - dl)) / (2.0 * dl * l0);
    check(close(de, ogden_edge_force(mu0, 2.0, h, lam), 1e-5), "the ogden force is the slope of its energy");

    std::printf("%s\n", failures == 0 ? "all edge law checks passed" : "edge law checks failed");
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
