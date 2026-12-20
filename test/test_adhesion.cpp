#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>

#include "contact/contact_adhesion.hpp"

using namespace sc2d;

static int failures = 0;
static void check(const bool ok, const char *what)
{
    std::printf("%-62s %s\n", what, ok ? "pass" : "FAIL");
    if (!ok) ++failures;
}

static std::shared_ptr<body> blob(const cell_type_parameters &t, const vec2 &c, const double r, const size_t m, const double phase)
{
    auto b = std::make_shared<body>();
    b->ctype = &t; b->kind = t.kind;
    b->nodes.resize(m);
    for (size_t i = 0; i < m; ++i)
    {
        const double a = phase + 2.0 * M_PI * static_cast<double>(i) / static_cast<double>(m);
        const double rr = r * (1.0 + 0.05 * std::sin(3.0 * a));
        b->nodes[i].pos = vec2(c.x + rr * std::cos(a), c.y + rr * std::sin(a));
    }
    b->edge_type.assign(m, 0);
    b->orient();
    return b;
}

static double total(contact_adhesion &c, std::vector<std::shared_ptr<body>> &bodies)
{
    for (auto &b : bodies) b->reset_forces();
    c.run(bodies);
    return c.energy;
}

int main()
{
    cell_type_parameters t;
    t.name = "epithelial"; t.kind = EPITHELIAL;
    edge_type_parameters side;
    side.adhesion_energy = 6.0e-4; side.repulsion_strength = 1.0e10;
    t.edge_types = {side};

    const double delta = 4.0e-7;

    // Two outlines, one just short of the other, so some samples pull and none has crossed
    {
        auto a = blob(t, vec2(-5.1e-6, 0.0), 5.0e-6, 60, 0.03);
        auto b = blob(t, vec2(5.1e-6, 0.0), 5.0e-6, 60, 0.11);
        std::vector<std::shared_ptr<body>> bodies = {a, b};
        contact_adhesion c(delta, true);
        const double e0 = total(c, bodies);
        check(e0 < 0.0, "two membranes inside the well lower the energy");

        vec2 net;
        for (auto &bd : bodies) for (const node &nd : bd->nodes) net += nd.force;
        double fmax = 0.0;
        for (auto &bd : bodies) for (const node &nd : bd->nodes) fmax = std::max(fmax, nd.force.norm());
        check(net.norm() < 1e-9 * fmax, "the contact forces add up to nothing");

        std::vector<vec2> have;
        for (const node &nd : a->nodes) have.push_back(nd.force);
        const double step = 1.0e-12;
        double worst = 0.0, scale = 0.0;
        for (size_t i = 0; i < a->n(); ++i)
            for (int d = 0; d < 2; ++d)
            {
                double &coord = d == 0 ? a->nodes[i].pos.x : a->nodes[i].pos.y;
                const double keep = coord;
                coord = keep + step; const double ep = total(c, bodies);
                coord = keep - step; const double em = total(c, bodies);
                coord = keep;
                const double grad = -(ep - em) / (2.0 * step);
                worst = std::max(worst, std::fabs((d == 0 ? have[i].x : have[i].y) - grad));
                scale = std::max(scale, std::fabs(grad));
            }
        check(scale > 0.0 && worst < 1e-4 * scale, "the pull is minus the gradient of the contact energy");
    }

    // The same with one outline pushed into the other, so the penalty is active as well
    {
        auto a = blob(t, vec2(-4.9e-6, 0.0), 5.0e-6, 60, 0.03);
        auto b = blob(t, vec2(4.9e-6, 0.0), 5.0e-6, 60, 0.11);
        std::vector<std::shared_ptr<body>> bodies = {a, b};
        contact_adhesion c(delta, true);
        total(c, bodies);
        check(c.max_overlap > 0.0, "a crossing is seen and measured");
        std::vector<vec2> have;
        for (const node &nd : b->nodes) have.push_back(nd.force);
        const double step = 1.0e-12;
        double worst = 0.0, scale = 0.0;
        for (size_t i = 0; i < b->n(); ++i)
            for (int d = 0; d < 2; ++d)
            {
                double &coord = d == 0 ? b->nodes[i].pos.x : b->nodes[i].pos.y;
                const double keep = coord;
                coord = keep + step; const double ep = total(c, bodies);
                coord = keep - step; const double em = total(c, bodies);
                coord = keep;
                const double grad = -(ep - em) / (2.0 * step);
                worst = std::max(worst, std::fabs((d == 0 ? have[i].x : have[i].y) - grad));
                scale = std::max(scale, std::fabs(grad));
            }
        check(scale > 0.0 && worst < 1e-4 * scale, "with a crossing the force is still the gradient");
    }

    // Two straight membranes lying on each other release w per unit length
    {
        auto mk = [&](const double y0, const double y1) {
            auto b = std::make_shared<body>();
            b->ctype = &t; b->kind = t.kind;
            const size_t m = 40; const double L = 2.0e-5;
            for (size_t i = 0; i < m; ++i) { node nd; nd.pos = vec2(L * i / m, y0); b->nodes.push_back(nd); }
            for (size_t i = 0; i < m; ++i) { node nd; nd.pos = vec2(L - L * i / m, y1); b->nodes.push_back(nd); }
            b->edge_type.assign(b->n(), 0); b->orient(); return b; };
        auto lower = mk(-3.0e-6, -1.0e-12);
        auto upper = mk(1.0e-12, 3.0e-6);
        std::vector<std::shared_ptr<body>> bodies = {lower, upper};
        contact_adhesion c(delta, true);
        const double e = total(c, bodies);
        // the two facing sides overlap over 38 of their 40 edges
        const double expected = -side.adhesion_energy * 2.0e-5 * 38.0 / 40.0;
        check(std::fabs(e - expected) < 0.03 * std::fabs(expected), "a flat contact releases w per unit length");
    }

    std::printf("%s\n", failures == 0 ? "all adhesion checks passed" : "adhesion checks failed");
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
