#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "mesh/body.hpp"
#include "parameters.hpp"

using namespace sc2d;

static int failures = 0;

static void check(const bool ok, const char *what)
{
    std::printf("%-55s %s\n", what, ok ? "pass" : "FAIL");
    if (!ok) ++failures;
}

static bool close(const double a, const double b, const double tol)
{
    return std::fabs(a - b) <= tol * std::max(1e-30, std::fabs(b));
}

// A ring of nodes, pushed off the circle so no term is evaluated at a symmetric point
static body make_ring(const cell_type_parameters &t, const size_t n, const double r)
{
    body b;
    b.ctype = &t;
    b.kind = t.kind;
    b.nodes.resize(n);
    for (size_t i = 0; i < n; ++i)
    {
        const double a = 2.0 * M_PI * static_cast<double>(i) / static_cast<double>(n);
        const double rr = r * (1.0 + 0.07 * std::sin(3.0 * a));
        b.nodes[i].pos = vec2(rr * std::cos(a), rr * std::sin(a));
    }
    b.edge_type.assign(n, 0);
    b.orient();
    b.target_area = b.area;
    b.target_perimeter = b.perimeter;
    return b;
}

int main()
{
    cell_type_parameters t;
    t.name = "epithelial";
    t.bulk_modulus = 2.5e3;
    t.area_elasticity_modulus = 0.0;
    t.target_isoperimetric_ratio = 0.0;
    edge_type_parameters s;
    s.surface_tension = 1.0e-3;
    s.bending_modulus = 1.0e-15;
    t.edge_types = {s};

    // Geometry of a fine circle
    {
        cell_type_parameters plain = t;
        plain.edge_types[0].bending_modulus = 0.0;
        body c = make_ring(plain, 2000, 5.0e-6);
        for (size_t i = 0; i < c.n(); ++i)
        {
            const double a = 2.0 * M_PI * static_cast<double>(i) / static_cast<double>(c.n());
            c.nodes[i].pos = vec2(5.0e-6 * std::cos(a), 5.0e-6 * std::sin(a));
        }
        c.update_geometry();
        check(c.area > 0.0, "a counter clockwise outline has a positive area");
        check(close(c.area, M_PI * 25.0e-12, 1e-5), "the area of a fine circle matches pi r squared");
        check(close(c.perimeter, 2.0 * M_PI * 5.0e-6, 1e-5), "the perimeter of a fine circle matches 2 pi r");
        check(close(c.edge_normal(0).norm(), 1.0, 1e-12), "the edge normal is a unit vector");
        const vec2 n0 = c.edge_normal(0);
        check(n0.dot(c.nodes[0].pos.normalized()) > 0.0, "the edge normal points out of the outline");
    }

    const double step = 1.0e-12;

    // The pressure force is the gradient of pressure times area
    {
        body c = make_ring(t, 40, 5.0e-6);
        c.update_geometry();
        const double p = 1.0e3;
        c.pressure = p;
        c.reset_forces();
        c.apply_pressure();
        double worst = 0.0, scale = 0.0;
        for (size_t i = 0; i < c.n(); ++i)
        {
            for (int d = 0; d < 2; ++d)
            {
                const double keep = d == 0 ? c.nodes[i].pos.x : c.nodes[i].pos.y;
                double &coord = d == 0 ? c.nodes[i].pos.x : c.nodes[i].pos.y;
                coord = keep + step; c.update_geometry(); const double ap = c.area;
                coord = keep - step; c.update_geometry(); const double am = c.area;
                coord = keep; c.update_geometry();
                const double grad = p * (ap - am) / (2.0 * step);
                const double have = d == 0 ? c.nodes[i].force.x : c.nodes[i].force.y;
                worst = std::max(worst, std::fabs(have - grad));
                scale = std::max(scale, std::fabs(grad));
            }
        }
        check(worst < 1e-6 * scale, "the pressure force is the gradient of pressure times area");
    }

    // The line tension force is minus the gradient of the tension energy
    {
        body c = make_ring(t, 40, 5.0e-6);
        c.update_geometry();
        c.reset_forces();
        c.apply_tension_and_perimeter_elasticity();
        double worst = 0.0, scale = 0.0;
        for (size_t i = 0; i < c.n(); ++i)
            for (int d = 0; d < 2; ++d)
            {
                double &coord = d == 0 ? c.nodes[i].pos.x : c.nodes[i].pos.y;
                const double keep = coord;
                double ep = 0.0, em = 0.0;
                {
                    coord = keep + step; c.update_geometry();
                    body q = c; q.reset_forces(); q.apply_tension_and_perimeter_elasticity(); ep = q.tension_energy;
                    coord = keep - step; c.update_geometry();
                    body r = c; r.reset_forces(); r.apply_tension_and_perimeter_elasticity(); em = r.tension_energy;
                    coord = keep; c.update_geometry();
                }
                const double grad = -(ep - em) / (2.0 * step);
                const double have = d == 0 ? c.nodes[i].force.x : c.nodes[i].force.y;
                worst = std::max(worst, std::fabs(have - grad));
                scale = std::max(scale, std::fabs(grad));
            }
        check(worst < 1e-5 * scale, "the tension force is minus the gradient of the tension energy");
    }

    // The bending force is minus the gradient of the bending energy
    {
        body c = make_ring(t, 40, 5.0e-6);
        c.update_geometry();
        c.reset_forces();
        c.apply_bending();
        double worst = 0.0, scale = 0.0;
        for (size_t i = 0; i < c.n(); ++i)
            for (int d = 0; d < 2; ++d)
            {
                double &coord = d == 0 ? c.nodes[i].pos.x : c.nodes[i].pos.y;
                const double keep = coord;
                coord = keep + step;
                body q = c; q.reset_forces(); q.apply_bending(); const double ep = q.bending_energy;
                coord = keep - step;
                body r = c; r.reset_forces(); r.apply_bending(); const double em = r.bending_energy;
                coord = keep;
                const double grad = -(ep - em) / (2.0 * step);
                const double have = d == 0 ? c.nodes[i].force.x : c.nodes[i].force.y;
                worst = std::max(worst, std::fabs(have - grad));
                scale = std::max(scale, std::fabs(grad));
            }
        check(worst < 1e-4 * scale, "the bending force is minus the gradient of the bending energy");
    }

    // The perimeter spring force is minus the gradient of its energy
    {
        cell_type_parameters ts = t;
        ts.area_elasticity_modulus = 1.0e-10;
        ts.edge_types[0].surface_tension = 0.0;
        ts.edge_types[0].bending_modulus = 0.0;
        body c = make_ring(ts, 40, 5.0e-6);
        c.target_perimeter = 0.9 * c.perimeter;
        c.reset_forces();
        c.apply_tension_and_perimeter_elasticity();
        double worst = 0.0, scale = 0.0;
        for (size_t i = 0; i < 5; ++i)
            for (int d = 0; d < 2; ++d)
            {
                double &coord = d == 0 ? c.nodes[i].pos.x : c.nodes[i].pos.y;
                const double keep = coord;
                coord = keep + step;
                body q = c; q.update_geometry(); q.reset_forces(); q.apply_tension_and_perimeter_elasticity();
                const double ep = q.perimeter_energy;
                coord = keep - step;
                body r = c; r.update_geometry(); r.reset_forces(); r.apply_tension_and_perimeter_elasticity();
                const double em = r.perimeter_energy;
                coord = keep; c.update_geometry();
                const double grad = -(ep - em) / (2.0 * step);
                const double have = d == 0 ? c.nodes[i].force.x : c.nodes[i].force.y;
                worst = std::max(worst, std::fabs(have - grad));
                scale = std::max(scale, std::fabs(grad));
            }
        check(worst < 1e-5 * scale, "the perimeter spring force is minus the gradient of its energy");
    }

    // A circle at its target area carries the Laplace pressure of the plane
    {
        cell_type_parameters lap = t;
        lap.edge_types[0].bending_modulus = 0.0;
        body c = make_ring(lap, 400, 5.0e-6);
        for (size_t i = 0; i < c.n(); ++i)
        {
            const double a = 2.0 * M_PI * static_cast<double>(i) / static_cast<double>(c.n());
            c.nodes[i].pos = vec2(5.0e-6 * std::cos(a), 5.0e-6 * std::sin(a));
        }
        c.update_geometry();
        c.target_area = c.area * std::exp((1.0e-3 / 5.0e-6) / lap.bulk_modulus);
        c.update_pressure();
        check(close(c.pressure, 1.0e-3 / 5.0e-6, 1e-6), "the pressure that balances a tension gamma is gamma over r");
    }


    // Self contact pushes a pinched outline apart, and its force is the gradient of its energy
    {
        cell_type_parameters sc = t;
        sc.edge_types[0].surface_tension = 0.0;
        sc.edge_types[0].bending_modulus = 0.0;
        sc.self_repulsion_strength = 1.0e10;
        sc.self_contact_cutoff = 5.0e-7;

        // A flattened ellipse, so the two long sides sit inside the cutoff of each other
        body c;
        c.ctype = &sc;
        const size_t m = 200;
        c.nodes.resize(m);
        for (size_t i = 0; i < m; ++i)
        {
            const double a = 2.0 * M_PI * static_cast<double>(i) / static_cast<double>(m);
            c.nodes[i].pos = vec2(5.0e-6 * std::cos(a), 1.5e-7 * std::sin(a));
        }
        c.edge_type.assign(m, 0);
        c.orient();
        c.update_geometry();
        c.reset_forces();
        c.apply_self_contact();
        check(c.self_contact_energy > 0.0, "self contact fires on a pinched outline");
        check(c.self_contact_max_penetration > 0.0, "self contact reports how deep the fold is");

        // The two sides are pushed apart, so the force on a top node points up
        size_t top = 0;
        for (size_t i = 0; i < m; ++i) if (c.nodes[i].pos.y > c.nodes[top].pos.y) top = i;
        check(c.nodes[top].force.y > 0.0, "the node on one side is pushed away from the other");

        double worst = 0.0, scale = 0.0;
        for (size_t i = 0; i < 12; ++i)
            for (int d = 0; d < 2; ++d)
            {
                double &coord = d == 0 ? c.nodes[i].pos.x : c.nodes[i].pos.y;
                const double keep = coord;
                coord = keep + step;
                body q = c; q.reset_forces(); q.apply_self_contact(); const double ep = q.self_contact_energy;
                coord = keep - step;
                body r = c; r.reset_forces(); r.apply_self_contact(); const double em = r.self_contact_energy;
                coord = keep;
                const double grad = -(ep - em) / (2.0 * step);
                const double have = d == 0 ? c.nodes[i].force.x : c.nodes[i].force.y;
                worst = std::max(worst, std::fabs(have - grad));
                scale = std::max(scale, std::fabs(grad));
            }
        check(worst < 1e-4 * scale, "the self contact force is minus the gradient of its energy");

        // A round outline wide enough never touches itself
        body open_ring = make_ring(sc, 60, 5.0e-6);
        open_ring.reset_forces();
        open_ring.apply_self_contact();
        check(open_ring.self_contact_energy == 0.0, "a round outline reports no self contact");
    }

    // The matrix rest state remodels towards the current length and grows with its stress
    {
        ecm_material m;
        m.kind = law::Hookean;
        m.E = 1.0e4; m.h = 1.0e-7; m.nu = 1.0 / 3.0;
        m.remodelling_time = 1.0e-5;

        body line;
        line.material = &m;
        line.nodes.resize(4);
        const double l0 = 1.0e-6, stretch = 1.2;
        line.nodes[0].pos = vec2(0.0, 0.0);
        line.nodes[1].pos = vec2(stretch * l0, 0.0);
        line.nodes[2].pos = vec2(stretch * l0, stretch * l0);
        line.nodes[3].pos = vec2(0.0, stretch * l0);
        line.edge_type.assign(4, 0);
        line.orient();
        line.rest_length.assign(4, l0);
        line.rest_inner.assign(4, l0);
        line.update_geometry();

        const double dt = 2.0e-6;
        line.reset_forces();
        line.apply_edge_laws(dt);
        const double expected = stretch * l0 + (l0 - stretch * l0) * std::exp(-dt / m.remodelling_time);
        check(close(line.rest_length[0], expected, 1e-9), "remodelling relaxes the rest length towards the current one");

        ecm_material g = m;
        g.remodelling_time = 0.0;
        g.growth_viscosity = 1.0e3;
        g.growth_homeostatic = 0.0;
        g.growth_only = true;
        body grown = line;
        grown.material = &g;
        grown.rest_length.assign(4, l0);
        grown.rest_inner.assign(4, l0);
        grown.reset_forces();
        grown.apply_edge_laws(dt);
        const double force = (g.E * g.h / l0) * (stretch * l0 - l0);
        const double rate = (force / g.h) / g.growth_viscosity;
        check(close(grown.rest_length[0], l0 * (1.0 + rate * dt), 1e-9), "growth lengthens the rest state with the stress it carries");

        ecm_material shrink = g;
        shrink.growth_homeostatic = 1.0e9; // far above the stress carried, so the rate is negative
        body held = line;
        held.material = &shrink;
        held.rest_length.assign(4, l0);
        held.rest_inner.assign(4, l0);
        held.reset_forces();
        held.apply_edge_laws(dt);
        check(held.rest_length[0] == l0, "with growth only the rest state never shortens");
    }


    // A matrix ring built round carries no bending stress until it is deformed
    {
        ecm_material m;
        m.kind = law::Hookean;
        m.E = 1.0e4; m.h = 1.0e-7; m.nu = 1.0 / 3.0;
        m.B = 1.0e-15;

        body ring;
        ring.material = &m;
        const size_t mm = 120;
        ring.nodes.resize(mm);
        for (size_t i = 0; i < mm; ++i)
        {
            const double a = 2.0 * M_PI * static_cast<double>(i) / static_cast<double>(mm);
            ring.nodes[i].pos = vec2(1.0e-5 * std::cos(a), 1.0e-5 * std::sin(a));
        }
        ring.edge_type.assign(mm, 0);
        ring.orient();
        ring.update_geometry();

        ring.reset_forces();
        ring.apply_bending();
        const double flat_rest = ring.bending_energy;
        check(flat_rest > 0.0, "with a flat rest state a round ring carries bending energy");

        ring.capture_rest_turn();
        ring.reset_forces();
        ring.apply_bending();
        check(ring.bending_energy < 1e-12 * flat_rest, "with the rest state from the outline it carries none");
        double worst_force = 0.0;
        for (const node &nd : ring.nodes) worst_force = std::max(worst_force, nd.force.norm());
        body flat_ring = ring;
        flat_ring.rest_turn.clear();
        flat_ring.reset_forces();
        flat_ring.apply_bending();
        double flat_force = 0.0;
        for (const node &nd : flat_ring.nodes) flat_force = std::max(flat_force, nd.force.norm());
        check(worst_force < 1e-9 * flat_force, "and no bending force either");

        // Deform it and the force comes back as the gradient of the energy
        ring.nodes[10].pos += vec2(4.0e-7, 2.0e-7);
        ring.nodes[40].pos -= vec2(3.0e-7, 1.0e-7);
        ring.update_geometry();
        ring.reset_forces();
        ring.apply_bending();
        check(ring.bending_energy > 0.0, "deforming it brings the bending energy back");

        double worst = 0.0, scale = 0.0;
        for (size_t i = 8; i < 14; ++i)
            for (int d = 0; d < 2; ++d)
            {
                double &coord = d == 0 ? ring.nodes[i].pos.x : ring.nodes[i].pos.y;
                const double keep = coord;
                coord = keep + step;
                body q = ring; q.reset_forces(); q.apply_bending(); const double ep = q.bending_energy;
                coord = keep - step;
                body r = ring; r.reset_forces(); r.apply_bending(); const double em = r.bending_energy;
                coord = keep;
                const double grad = -(ep - em) / (2.0 * step);
                const double have = d == 0 ? ring.nodes[i].force.x : ring.nodes[i].force.y;
                worst = std::max(worst, std::fabs(have - grad));
                scale = std::max(scale, std::fabs(grad));
            }
        check(worst < 1e-4 * scale, "the bending force about a curved rest state is still the gradient");
    }

    std::printf("%s\n", failures == 0 ? "all geometry checks passed" : "geometry checks failed");
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
