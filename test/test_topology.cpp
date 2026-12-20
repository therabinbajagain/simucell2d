#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>

#include "topology.hpp"

using namespace sc2d;

static int failures = 0;

static void check(const bool ok, const char *what)
{
    std::printf("%-55s %s\n", what, ok ? "pass" : "FAIL");
    if (!ok) ++failures;
}

static std::shared_ptr<body> ellipse(const cell_type_parameters &t, const double a, const double b,
                                     const size_t m, const vec2 &c)
{
    auto body_ptr = std::make_shared<body>();
    body_ptr->ctype = &t;
    body_ptr->kind = t.kind;
    body_ptr->nodes.resize(m);
    for (size_t i = 0; i < m; ++i)
    {
        const double ang = 2.0 * M_PI * static_cast<double>(i) / static_cast<double>(m);
        body_ptr->nodes[i].pos = vec2(c.x + a * std::cos(ang), c.y + b * std::sin(ang));
    }
    body_ptr->edge_type.assign(m, 0);
    body_ptr->orient();
    body_ptr->target_area = body_ptr->area;
    return body_ptr;
}

int main()
{
    cell_type_parameters t;
    t.name = "epithelial";
    t.kind = EPITHELIAL;
    edge_type_parameters apical, lateral;
    lateral.global_id = 1;
    t.edge_types = {apical, lateral};

    // The long axis of a stretched outline is the one it is stretched along
    {
        auto c = ellipse(t, 8.0e-6, 2.0e-6, 120, vec2(0.0, 0.0));
        const vec2 u = topology::long_axis(*c);
        check(std::fabs(u.x) > 0.99, "the long axis follows the stretch of the outline");
    }

    // Division splits the area in two and keeps both halves turning the same way
    {
        auto parent = ellipse(t, 8.0e-6, 2.0e-6, 120, vec2(0.0, 0.0));
        const double area_before = parent->area, target_before = parent->target_area;
        std::shared_ptr<body> daughter;
        check(topology::divide(parent, daughter, 7), "a stretched cell divides");
        if (daughter)
        {
            parent->update_geometry();
            daughter->update_geometry();
            check(parent->area > 0.0 && daughter->area > 0.0, "both halves are counter clockwise");
            check(std::fabs(parent->area + daughter->area - area_before) < 1e-3 * area_before,
                  "the two halves hold the area of the cell that divided");
            check(std::fabs(parent->target_area + daughter->target_area - target_before) < 1e-6 * target_before,
                  "the target area is shared in the same proportion");
            check(std::fabs(parent->area - daughter->area) < 0.2 * area_before,
                  "the cut through the centroid gives two halves of similar size");
            check(daughter->id == 7, "the daughter takes the new body number");
        }
    }

    // A round cell still divides, and only once per call
    {
        auto parent = ellipse(t, 5.0e-6, 5.0e-6, 100, vec2(0.0, 0.0));
        std::shared_ptr<body> daughter;
        check(topology::divide(parent, daughter, 3), "a round cell divides as well");
    }

    // Two outlines that touch fuse into one
    {
        auto a = ellipse(t, 3.0e-6, 3.0e-6, 120, vec2(-3.0e-6, 0.0));
        auto b = ellipse(t, 3.0e-6, 3.0e-6, 120, vec2(3.0e-6, 0.0));
        const double want = a->area + b->area;
        check(topology::fuse(a, b, 4.0e-7), "two outlines that touch fuse");
        a->update_geometry();
        check(a->area > 0.0, "the fused outline is counter clockwise");
        check(std::fabs(a->area - want) < 0.25 * want, "the fused outline holds about both areas");
        check(std::fabs(a->target_area - want) < 1e-9 * want, "the target areas add up");
    }

    // Two outlines far apart do not fuse
    {
        auto a = ellipse(t, 3.0e-6, 3.0e-6, 120, vec2(-10.0e-6, 0.0));
        auto b = ellipse(t, 3.0e-6, 3.0e-6, 120, vec2(10.0e-6, 0.0));
        check(!topology::fuse(a, b, 4.0e-7), "outlines that are far apart are left alone");
    }

    std::printf("%s\n", failures == 0 ? "all topology checks passed" : "topology checks failed");
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
