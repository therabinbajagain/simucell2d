#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>

#include "contact/contact_coupling.hpp"

using namespace sc2d;

static int failures = 0;

static void check(const bool ok, const char *what)
{
    std::printf("%-55s %s\n", what, ok ? "pass" : "FAIL");
    if (!ok) ++failures;
}

// A square of side l with its lower left corner at c, walked counter clockwise
static std::shared_ptr<body> square(const cell_type_parameters &t, const vec2 &c, const double l,
                                    const size_t per_side)
{
    auto b = std::make_shared<body>();
    b->ctype = &t;
    b->kind = t.kind;
    const vec2 corner[4] = {c, c + vec2(l, 0.0), c + vec2(l, l), c + vec2(0.0, l)};
    for (int k = 0; k < 4; ++k)
        for (size_t i = 0; i < per_side; ++i)
        {
            node nd;
            nd.pos = corner[k] + (corner[(k + 1) % 4] - corner[k]) * (static_cast<double>(i) / per_side);
            nd.mass = 1.0e-9;
            b->nodes.push_back(nd);
        }
    b->edge_type.assign(b->n(), 0);
    b->orient();
    b->target_area = b->area;
    b->target_perimeter = b->perimeter;
    return b;
}

int main()
{
    cell_type_parameters t;
    t.name = "epithelial";
    t.kind = EPITHELIAL;
    edge_type_parameters apical, lateral, basal;
    apical.surface_tension = 1.0e-3;
    lateral.global_id = 1; lateral.surface_tension = 1.0e-3; lateral.coupled_adhesion_energy = 4.0e-4;
    basal.global_id = 2; basal.surface_tension = 1.0e-3;
    t.edge_types = {apical, lateral, basal};

    const double gap = 2.0e-7;
    auto a = square(t, vec2(0.0, 0.0), 4.0e-6, 8);
    auto b = square(t, vec2(4.0e-6 + gap, 0.0), 4.0e-6, 8);
    std::vector<std::shared_ptr<body>> bodies = {a, b};

    contact_coupling coupling(5.0e-7, false);
    coupling.run(bodies);

    check(coupling.pairs > 0, "the two faces that look at each other are paired");

    // Only the facing sides are paired
    size_t coupled_a = 0;
    for (size_t i = 0; i < a->n(); ++i) if (a->coupled[i]) ++coupled_a;
    check(coupled_a > 0 && coupled_a <= a->n() / 4 + 2, "only the side facing the other cell is paired");

    bool right_side = true;
    for (size_t i = 0; i < a->n(); ++i)
        if (a->coupled[i] && a->edge_normal(i).x < 0.5) right_side = false;
    check(right_side, "the paired edges are the ones whose normal points at the neighbour");

    bool labelled = true;
    for (size_t i = 0; i < a->n(); ++i) if (a->coupled[i] && a->edge_type[i] != 1) labelled = false;
    check(labelled, "a paired side between two cells is labelled lateral");

    // The tension of a paired side is lowered by the adhesion energy of its type
    a->update_geometry();
    a->reset_forces();
    a->apply_tension_and_perimeter_elasticity();
    const double with_coupling = a->tension_energy;
    std::vector<char> keep = a->coupled;
    a->coupled.assign(a->n(), 0);
    a->reset_forces();
    a->apply_tension_and_perimeter_elasticity();
    const double without = a->tension_energy;
    a->coupled = keep;
    const double expected_drop = lateral.coupled_adhesion_energy * 4.0e-6;
    check(std::fabs((without - with_coupling) - expected_drop) < 0.2 * expected_drop,
          "the paired side carries its tension minus the adhesion energy");

    // Tied nodes end the step with the same force and the same mass
    a->reset_forces(); b->reset_forces();
    for (node &nd : a->nodes) nd.force = vec2(1.0e-6, 0.0);
    for (node &nd : b->nodes) nd.force = vec2(-3.0e-6, 0.0);
    coupling.transfer(bodies, true);

    bool shared = true;
    for (size_t i = 0; i < a->n(); ++i)
    {
        if (!a->coupled[i]) continue;
        const vec2 f1 = a->nodes[i].force, f2 = a->nodes[a->next(i)].force;
        if (std::fabs(f1.x - (-1.0e-6)) > 1e-12 || std::fabs(f2.x - (-1.0e-6)) > 1e-12) shared = false;
    }
    check(shared, "the tied nodes share the average of the two forces");

    // Two cells far apart are not paired
    auto far = square(t, vec2(50.0e-6, 0.0), 4.0e-6, 8);
    std::vector<std::shared_ptr<body>> apart = {a, far};
    contact_coupling none(5.0e-7, false);
    none.run(apart);
    check(none.pairs == 0, "cells that are far apart are not paired");

    // Edges whose normals point the same way are never paired
    auto stacked = square(t, vec2(0.0, 0.0), 4.0e-6, 8);
    auto shifted = square(t, vec2(1.0e-7, 0.0), 4.0e-6, 8);
    std::vector<std::shared_ptr<body>> overlap = {stacked, shifted};
    contact_coupling c2(5.0e-7, false);
    c2.run(overlap);
    bool same_way = false;
    for (size_t i = 0; i < stacked->n(); ++i)
        if (stacked->coupled[i] && stacked->edge_normal(i).dot(vec2(1.0, 0.0)) > 0.9 &&
            shifted->coupled[i] && shifted->edge_normal(i).dot(vec2(1.0, 0.0)) > 0.9 &&
            std::fabs(stacked->nodes[i].pos.y - shifted->nodes[i].pos.y) < 1e-12 &&
            stacked->edge_normal(i).dot(shifted->edge_normal(i)) > 0.0)
            same_way = true;
    check(!same_way, "two edges whose normals point the same way are never paired");

    std::printf("%s\n", failures == 0 ? "all coupling checks passed" : "coupling checks failed");
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
