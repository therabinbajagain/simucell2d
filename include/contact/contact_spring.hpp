#ifndef SIMUCELL2D_CONTACT_SPRING_HPP
#define SIMUCELL2D_CONTACT_SPRING_HPP

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "../mesh/body.hpp"

/*
    Contact between a node of one body and an edge of another, through springs. This is
    the plane form of the node against face spring model of the 3D code: the node is
    pushed back along the line to the closest point when it has crossed the edge, and is
    pulled towards it while it is still outside and within the adhesion cutoff.

    The search uses a uniform grid whose cell size is the interaction cutoff, so only the
    edges in the nine neighbouring grid cells of a node are tested.

    The same pass labels the sides of the epithelial cells: an edge met by the lumen
    becomes apical, by another cell lateral, by the ECM or a wall basal.
*/

namespace sc2d
{
    class contact_spring
    {
    public:
        contact_spring(const double cutoff_adhesion, const double cutoff_repulsion,
                       const bool fixed_edge_types, const bool free_faces_basal,
                       const bool adhesion_enabled = true)
            : cut_a_(cutoff_adhesion), cut_r_(cutoff_repulsion),
              cut_(std::max(cutoff_adhesion, cutoff_repulsion)),
              hardening_(0.5 * std::max(cutoff_adhesion, cutoff_repulsion)),
              fixed_types_(fixed_edge_types), free_basal_(free_faces_basal),
              adhesion_(adhesion_enabled) {}

        double max_force = 0.0;     // largest contact force of the last pass [N per metre of depth]
        double max_overlap = 0.0;   // deepest crossing of the last pass [m]
        double contact_length = 0.0; // total length of the edges found in contact [m]

        void run(std::vector<std::shared_ptr<body>> &bodies)
        {
            max_force = 0.0; max_overlap = 0.0; contact_length = 0.0;
            build_grid(bodies);

            for (size_t bi = 0; bi < bodies.size(); ++bi)
            {
                body &a = *bodies[bi];
                for (size_t ni = 0; ni < a.n(); ++ni)
                {
                    const vec2 &p = a.nodes[ni].pos;
                    const long gx = cell_of(p.x - origin_.x), gy = cell_of(p.y - origin_.y);
                    for (long dx = -1; dx <= 1; ++dx)
                        for (long dy = -1; dy <= 1; ++dy)
                        {
                            const auto it = grid_.find(key(gx + dx, gy + dy));
                            if (it == grid_.end()) continue;
                            for (const auto &ref : it->second)
                            {
                                if (ref.first == bi) continue; // same body, self contact is not treated
                                apply(a, ni, *bodies[ref.first], ref.second);
                            }
                        }
                }
            }
        }

    private:
        static constexpr long max_cells_ = 20000; // widest domain the grid may cover, in cutoffs
        double cut_a_, cut_r_, cut_, hardening_;
        bool fixed_types_, free_basal_, adhesion_;
        vec2 origin_;
        std::unordered_map<long long, std::vector<std::pair<size_t, size_t>>> grid_;

        long cell_of(const double x) const noexcept { return static_cast<long>(std::floor(x / cut_)); }
        static long long key(const long x, const long y) noexcept { return (static_cast<long long>(x) << 32) ^ (y & 0xffffffffLL); }

        void build_grid(const std::vector<std::shared_ptr<body>> &bodies)
        {
            grid_.clear();
            vec2 lo = bodies[0]->nodes[0].pos, hi = lo;
            for (const auto &b : bodies) for (const node &nd : b->nodes)
            {
                if (!nd.pos.is_finite()) throw std::runtime_error("a node left the domain, the simulation is unstable");
                lo.x = std::min(lo.x, nd.pos.x); lo.y = std::min(lo.y, nd.pos.y);
                hi.x = std::max(hi.x, nd.pos.x); hi.y = std::max(hi.y, nd.pos.y);
            }
            // A grid over a domain this wide would be a sign that something has already flown
            // apart, and filling it would use all the memory before any force is computed
            const double span = std::max(hi.x - lo.x, hi.y - lo.y);
            if (span > max_cells_ * cut_)
                throw std::runtime_error("the bodies span " + std::to_string(span) +
                                         " m, far more than the contact cutoff, the simulation is unstable");
            origin_ = lo - vec2(cut_, cut_);

            for (size_t bi = 0; bi < bodies.size(); ++bi)
            {
                const body &b = *bodies[bi];
                for (size_t ei = 0; ei < b.n(); ++ei)
                {
                    const vec2 &p = b.nodes[ei].pos, &q = b.nodes[b.next(ei)].pos;
                    const long x0 = cell_of(std::min(p.x, q.x) - origin_.x - cut_);
                    const long x1 = cell_of(std::max(p.x, q.x) - origin_.x + cut_);
                    const long y0 = cell_of(std::min(p.y, q.y) - origin_.y - cut_);
                    const long y1 = cell_of(std::max(p.y, q.y) - origin_.y + cut_);
                    for (long x = x0; x <= x1; ++x)
                        for (long y = y0; y <= y1; ++y)
                            grid_[key(x, y)].emplace_back(bi, ei);
                }
            }
        }

        // Closest point of a segment to a point, as the weight of its two ends
        static double closest_weight(const vec2 &p, const vec2 &a, const vec2 &b) noexcept
        {
            const vec2 ab = b - a;
            const double len2 = ab.squared_norm();
            if (len2 == 0.0) return 0.0;
            return std::max(0.0, std::min(1.0, (p - a).dot(ab) / len2));
        }

        // Outward direction at the closest point. At a corner the two edges that meet there
        // are averaged, otherwise a node sitting beyond the end of an edge is read as having
        // crossed it.
        static vec2 normal_at(const body &b, const size_t ei, const double t) noexcept
        {
            const double eps = 1e-9;
            if (t <= eps) return (b.edge_normal(b.prev(ei)) + b.edge_normal(ei)).normalized();
            if (t >= 1.0 - eps) return (b.edge_normal(ei) + b.edge_normal(b.next(ei))).normalized();
            return b.edge_normal(ei);
        }

        // Which side a cell shows to the body that touches it
        static int type_from_neighbour(const int neighbour_kind) noexcept
        {
            if (neighbour_kind == LUMEN) return 0;        // apical
            if (neighbour_kind == EPITHELIAL) return 1;   // lateral
            return 2;                                     // basal, the ECM or a wall
        }

        void apply(body &a, const size_t ni, body &b, const size_t ei) noexcept
        {
            node &nd = a.nodes[ni];
            node &e1 = b.nodes[ei];
            node &e2 = b.nodes[b.next(ei)];

            const double t = closest_weight(nd.pos, e1.pos, e2.pos);
            const vec2 cpa = e1.pos * (1.0 - t) + e2.pos * t;
            const vec2 cpa_to_node = nd.pos - cpa;
            const double d2 = cpa_to_node.squared_norm();
            if (d2 >= cut_ * cut_ || d2 == 0.0) return;

            const double d = std::sqrt(d2);
            const double l_edge = b.edge_length(ei);
            const vec2 normal = normal_at(b, ei, t);

            bool adhesive = cpa_to_node.dot(normal) > 0.0;
            // The ECM and the walls enclose the cells, so their outward normal looks the other way
            if ((a.kind == EPITHELIAL || a.kind == LUMEN) && (b.kind == ECM_BODY || b.kind == STATIC_BODY))
                adhesive = !adhesive;

            // Label the side of the cell that was met
            if (!fixed_types_ && b.kind == EPITHELIAL && b.ctype != nullptr)
            {
                const int want = type_from_neighbour(a.kind);
                if (!(free_basal_ && want == 1 && b.edge_type[ei] == 0))
                    if (want < static_cast<int>(b.ctype->edge_types.size())) b.edge_type[ei] = want;
            }
            if (!fixed_types_ && a.kind == EPITHELIAL && a.ctype != nullptr)
            {
                const size_t ea = facing_edge_of_node(a, ni, -cpa_to_node);
                const int want = type_from_neighbour(b.kind);
                if (!(free_basal_ && want == 1 && a.edge_type[ea] == 0))
                    if (want < static_cast<int>(a.ctype->edge_types.size())) a.edge_type[ea] = want;
            }

            const double k_r = strength_repulsion(b, ei);
            const bool lumen_pair = (a.kind == LUMEN || b.kind == LUMEN);
            const double k_a = (lumen_pair || !adhesion_) ? 0.0 : strength_adhesion(b, ei);

            double f = 0.0;
            if (adhesive && d < cut_a_ && k_a > 0.0)
            {
                // The pull grows towards the cutoff and is capped inside the hardening distance
                f = (d >= hardening_) ? k_a * (cut_a_ / d - 1.0) * l_edge : k_a * l_edge;
                const vec2 force = cpa_to_node * f;
                e1.force += force * (1.0 - t);
                e2.force += force * t;
                nd.force -= force;
                max_force = std::max(max_force, force.norm());
                contact_length += l_edge;
            }
            else if (!adhesive && d < cut_r_ && k_r > 0.0)
            {
                const vec2 force = cpa_to_node * (k_r * l_edge);
                e1.force += force * (1.0 - t);
                e2.force += force * t;
                nd.force -= force;
                max_force = std::max(max_force, force.norm());
                max_overlap = std::max(max_overlap, d);
                contact_length += l_edge;
            }
        }

        // Of the two edges meeting at the node, the one that looks towards the contact.
        // Only the label is decided here, never a force.
        static size_t facing_edge_of_node(const body &a, const size_t ni, const vec2 &towards) noexcept
        {
            const size_t e1 = a.prev(ni), e2 = ni;
            return (a.edge_normal(e1).dot(towards) >= a.edge_normal(e2).dot(towards)) ? e1 : e2;
        }

        static double strength_repulsion(const body &b, const size_t ei) noexcept
        {
            if (b.material != nullptr) return b.material->repulsion_strength;
            return (b.ctype != nullptr) ? b.ctype->type_of(b.edge_type[ei]).repulsion_strength : 0.0;
        }

        static double strength_adhesion(const body &b, const size_t ei) noexcept
        {
            if (b.material != nullptr) return b.material->adherence_strength;
            return (b.ctype != nullptr) ? b.ctype->type_of(b.edge_type[ei]).adherence_strength : 0.0;
        }
    };
}

#endif
