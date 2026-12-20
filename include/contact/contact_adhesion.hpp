#ifndef SIMUCELL2D_CONTACT_ADHESION_HPP
#define SIMUCELL2D_CONTACT_ADHESION_HPP

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include "../mesh/body.hpp"

/*
    Contact model 3: adhesion as an energy per unit length of contact.

    Every edge carries two sample points. For each sample the closest point on every other
    body nearby gives a signed gap g, positive outside. The contact energy per unit length is
    a well of depth w centred on g = 0 and of half width delta, plus a penalty on crossing:

        g >= delta        nothing
        |g| < delta       the well, exactly -w at g = 0 and flat at both ends
        g < 0             the well plus the repulsion penalty

    Each pair of surfaces is sampled from both sides with half weight, so a stretch of two
    membranes in contact lowers the energy by w per unit length. The force is the exact
    gradient of that energy, including the change of the length each sample stands for, and
    this is what makes the junction between two cells obey the tension balance: the interface
    behaves as a line of tension 2 gamma - w without any label switching the tension.

    Units: w in N/m, the penalty stiffness in N/m^3, forces per metre of depth.
*/

namespace sc2d
{
    class contact_adhesion
    {
    public:
        contact_adhesion(const double delta, const bool fixed_edge_types)
            : delta_(delta), fixed_types_(fixed_edge_types) {}

        double energy = 0.0;          // contact energy of the last pass [J per metre of depth]
        double contact_length = 0.0;  // length of membrane sitting inside half the well [m]
        double max_overlap = 0.0;     // deepest crossing [m]

        void run(std::vector<std::shared_ptr<body>> &bodies)
        {
            energy = 0.0; contact_length = 0.0; max_overlap = 0.0;
            build_grid(bodies);

            static const double xi[2] = {0.5 - 0.5 / std::sqrt(3.0), 0.5 + 0.5 / std::sqrt(3.0)};

            for (size_t ai = 0; ai < bodies.size(); ++ai)
            {
                body &a = *bodies[ai];
                for (size_t e = 0; e < a.n(); ++e)
                {
                    node &a1 = a.nodes[e];
                    node &a2 = a.nodes[a.next(e)];
                    const vec2 along = a2.pos - a1.pos;
                    const double len = along.norm();
                    if (len == 0.0) continue;
                    const vec2 tangent = along / len;

                    for (int s = 0; s < 2; ++s)
                    {
                        const vec2 q = a1.pos + along * xi[s];
                        best_.clear();
                        collect(bodies, ai, q);
                        for (const hit &h : best_)
                            apply(a, e, a1, a2, tangent, len, xi[s], q, *bodies[h.body], h);
                    }
                }
            }
        }

    private:
        struct hit { size_t body, edge; double t, d2; };

        double delta_;
        bool fixed_types_;
        vec2 origin_;
        std::unordered_map<long long, std::vector<std::pair<size_t, size_t>>> grid_;
        std::vector<hit> best_;

        long cell_of(const double x) const noexcept { return static_cast<long>(std::floor(x / delta_)); }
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
            if (std::max(hi.x - lo.x, hi.y - lo.y) > 20000.0 * delta_)
                throw std::runtime_error("the bodies span far more than the adhesion range, the simulation is unstable");
            origin_ = lo - vec2(delta_, delta_);

            for (size_t bi = 0; bi < bodies.size(); ++bi)
            {
                const body &b = *bodies[bi];
                for (size_t e = 0; e < b.n(); ++e)
                {
                    const vec2 &p = b.nodes[e].pos, &q = b.nodes[b.next(e)].pos;
                    for (long x = cell_of(std::min(p.x, q.x) - origin_.x - delta_); x <= cell_of(std::max(p.x, q.x) - origin_.x + delta_); ++x)
                        for (long y = cell_of(std::min(p.y, q.y) - origin_.y - delta_); y <= cell_of(std::max(p.y, q.y) - origin_.y + delta_); ++y)
                            grid_[key(x, y)].emplace_back(bi, e);
                }
            }
        }

        // For one sample point, the closest point on each other body within reach
        void collect(const std::vector<std::shared_ptr<body>> &bodies, const size_t self, const vec2 &q)
        {
            const auto it = grid_.find(key(cell_of(q.x - origin_.x), cell_of(q.y - origin_.y)));
            if (it == grid_.end()) return;
            for (const auto &ref : it->second)
            {
                if (ref.first == self) continue;
                const body &b = *bodies[ref.first];
                const vec2 &p1 = b.nodes[ref.second].pos, &p2 = b.nodes[b.next(ref.second)].pos;
                const vec2 d = p2 - p1;
                const double l2 = d.squared_norm();
                const double t = (l2 > 0.0) ? std::max(0.0, std::min(1.0, (q - p1).dot(d) / l2)) : 0.0;
                const double d2 = (q - (p1 + d * t)).squared_norm();
                if (d2 >= delta_ * delta_) continue;
                bool known = false;
                for (hit &h : best_)
                    if (h.body == ref.first)
                    {
                        known = true;
                        if (d2 < h.d2) h = {ref.first, ref.second, t, d2};
                    }
                if (!known) best_.push_back({ref.first, ref.second, t, d2});
            }
        }

        // Outward direction at the closest point, averaged over the two edges at a corner
        static vec2 normal_at(const body &b, const size_t e, const double t) noexcept
        {
            const double eps = 1e-9;
            if (t <= eps) return (b.edge_normal(b.prev(e)) + b.edge_normal(e)).normalized();
            if (t >= 1.0 - eps) return (b.edge_normal(e) + b.edge_normal(b.next(e))).normalized();
            return b.edge_normal(e);
        }

        static double adhesion_of(const body &b, const size_t e) noexcept
        {
            if (b.material != nullptr) return b.material->adhesion_energy;
            return (b.ctype != nullptr) ? b.ctype->type_of(b.edge_type[e]).adhesion_energy : 0.0;
        }

        static double repulsion_of(const body &b, const size_t e) noexcept
        {
            if (b.material != nullptr) return b.material->repulsion_strength;
            return (b.ctype != nullptr) ? b.ctype->type_of(b.edge_type[e]).repulsion_strength : 0.0;
        }

        void label(body &b, const size_t e, const int neighbour_kind) const noexcept
        {
            if (fixed_types_ || b.kind != EPITHELIAL || b.ctype == nullptr) return;
            // Only the lumen and the matrix mark a side; contact between two cells acts
            // through the adhesion energy and leaves the tension of the side alone
            int want = -1;
            if (neighbour_kind == LUMEN) want = 0;
            else if (neighbour_kind == ECM_BODY || neighbour_kind == STATIC_BODY) want = 2;
            if (want >= 0 && want < static_cast<int>(b.ctype->edge_types.size())) b.edge_type[e] = want;
        }

        void apply(body &a, const size_t e, node &a1, node &a2, const vec2 &tangent, const double len,
                   const double xi, const vec2 &q, body &b, const hit &h) noexcept
        {
            node &b1 = b.nodes[h.edge];
            node &b2 = b.nodes[b.next(h.edge)];
            const double dist = std::sqrt(h.d2);
            if (dist == 0.0) return;
            const vec2 cp = b1.pos + (b2.pos - b1.pos) * h.t;
            const vec2 unit = (q - cp) / dist;

            double sign = (unit.dot(normal_at(b, h.edge, h.t)) >= 0.0) ? 1.0 : -1.0;
            // The matrix and the walls enclose the cells, so their outside is the other way
            if ((a.kind == EPITHELIAL || a.kind == LUMEN) && (b.kind == ECM_BODY || b.kind == STATIC_BODY)) sign = -sign;
            if ((b.kind == EPITHELIAL || b.kind == LUMEN) && (a.kind == ECM_BODY || a.kind == STATIC_BODY)) sign = -sign;
            const double g = sign * dist;

            label(a, e, b.kind);
            label(b, h.edge, a.kind);

            const bool lumen_pair = (a.kind == LUMEN || b.kind == LUMEN);
            const double w = lumen_pair ? 0.0 : 0.5 * (adhesion_of(a, e) + adhesion_of(b, h.edge));
            const double k_r = repulsion_of(b, h.edge);

            // Energy per unit length and its slope in the gap
            const double r = g / delta_;
            double phi = -w * (1.0 - r * r) * (1.0 - r * r);
            double dphi = 4.0 * w * r * (1.0 - r * r) / delta_;
            if (g < 0.0) { phi += 0.5 * k_r * g * g; dphi += k_r * g; max_overlap = std::max(max_overlap, -g); }

            const double weight = 0.25 * len; // half an edge per sample, half again for the two sides
            energy += weight * phi;
            if (std::fabs(g) < 0.5 * delta_) contact_length += 0.5 * len;

            // Pull or push along the line between the sample and its closest point
            const vec2 f = unit * (-weight * dphi * sign);
            a1.force += f * (1.0 - xi);
            a2.force += f * xi;
            b1.force -= f * (1.0 - h.t);
            b2.force -= f * h.t;

            // The length the sample stands for changes with the edge, and carries energy too
            const vec2 fl = tangent * (0.25 * phi);
            a1.force += fl;
            a2.force -= fl;
        }
    };
}

#endif
