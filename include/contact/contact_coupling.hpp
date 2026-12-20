#ifndef SIMUCELL2D_CONTACT_COUPLING_HPP
#define SIMUCELL2D_CONTACT_COUPLING_HPP

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include "../mesh/body.hpp"

/*
    Contact model 2 in the plane. Two edges of different bodies that face each other, that
    is whose normals point in opposite directions, and that lie closer than the coupling
    cutoff, are paired. A paired edge carries its line tension lowered by the adhesion
    energy of its type, and the nodes of the two edges are tied: after every force has been
    added they share the same force, momentum and mass, so the interface moves as one.

    The filter on the normals is what sets the angle a junction closes at, not the tension,
    exactly as in the three dimensional code.
*/

namespace sc2d
{
    class contact_coupling
    {
    public:
        explicit contact_coupling(const double cutoff, const bool fixed_edge_types)
            : cut_(cutoff), fixed_types_(fixed_edge_types) {}

        size_t pairs = 0;          // edges paired in the last pass
        double coupled_length = 0.0; // total length of the paired edges [m]

        // Pair the edges and label the sides. Run before the internal forces.
        void run(std::vector<std::shared_ptr<body>> &bodies)
        {
            pairs = 0;
            coupled_length = 0.0;
            node_pairs_.clear();
            offset_.assign(bodies.size() + 1, 0);
            for (size_t i = 0; i < bodies.size(); ++i)
            {
                bodies[i]->coupled.assign(bodies[i]->n(), 0);
                offset_[i + 1] = offset_[i] + bodies[i]->n();
            }

            // The edge midpoints go in a grid whose cell is the cutoff, so each edge only
            // tests the edges in the nine neighbouring cells
            std::unordered_map<long long, std::vector<std::pair<size_t, size_t>>> grid;
            vec2 lo = bodies[0]->nodes[0].pos, hi = lo;
            for (const auto &b : bodies) for (const node &nd : b->nodes)
            {
                if (!nd.pos.is_finite()) throw std::runtime_error("a node left the domain, the simulation is unstable");
                lo.x = std::min(lo.x, nd.pos.x); lo.y = std::min(lo.y, nd.pos.y);
                hi.x = std::max(hi.x, nd.pos.x); hi.y = std::max(hi.y, nd.pos.y);
            }
            if (std::max(hi.x - lo.x, hi.y - lo.y) > 20000.0 * cut_)
                throw std::runtime_error("the bodies span far more than the coupling cutoff, the simulation is unstable");
            lo -= vec2(cut_, cut_);
            auto cell = [&](const double v) { return static_cast<long>(std::floor(v / cut_)); };
            auto key = [](const long x, const long y) { return (static_cast<long long>(x) << 32) ^ (y & 0xffffffffLL); };
            for (size_t bi = 0; bi < bodies.size(); ++bi)
                for (size_t e = 0; e < bodies[bi]->n(); ++e)
                {
                    const vec2 mid = (bodies[bi]->nodes[e].pos + bodies[bi]->nodes[bodies[bi]->next(e)].pos) * 0.5;
                    grid[key(cell(mid.x - lo.x), cell(mid.y - lo.y))].emplace_back(bi, e);
                }

            for (size_t ai = 0; ai < bodies.size(); ++ai)
            {
                body &a = *bodies[ai];
                for (size_t ea = 0; ea < a.n(); ++ea)
                {
                    const vec2 mid_a = (a.nodes[ea].pos + a.nodes[a.next(ea)].pos) * 0.5;
                    const vec2 na = a.edge_normal(ea);

                    size_t best_b = 0, best_e = 0;
                    double best_d = cut_;
                    bool found = false;

                    const long gx = cell(mid_a.x - lo.x), gy = cell(mid_a.y - lo.y);
                    for (long dx = -1; dx <= 1; ++dx)
                        for (long dy = -1; dy <= 1; ++dy)
                        {
                            const auto it = grid.find(key(gx + dx, gy + dy));
                            if (it == grid.end()) continue;
                            for (const auto &cand : it->second)
                            {
                                const size_t bi = cand.first, eb = cand.second;
                                if (bi == ai) continue;
                                body &b = *bodies[bi];
                                if (na.dot(b.edge_normal(eb)) >= 0.0) continue; // the two sides must look at each other
                                const vec2 mid_b = (b.nodes[eb].pos + b.nodes[b.next(eb)].pos) * 0.5;
                                const double d = (mid_b - mid_a).norm();
                                if (d < best_d) { best_d = d; best_b = bi; best_e = eb; found = true; }
                            }
                        }
                    if (!found) continue;

                    body &b = *bodies[best_b];
                    a.coupled[ea] = 1;
                    b.coupled[best_e] = 1;
                    ++pairs;
                    coupled_length += a.edge_length(ea);

                    label(a, ea, b.kind);
                    label(b, best_e, a.kind);

                    tie(ai, a, ea, best_b, b, best_e);
                }
            }
        }

        // Give every tied node the same force, momentum and mass. Run after every force.
        void transfer(std::vector<std::shared_ptr<body>> &bodies, const bool overdamped) noexcept
        {
            if (node_pairs_.empty()) return;
            parent_.resize(offset_.back());
            for (size_t i = 0; i < parent_.size(); ++i) parent_[i] = i;
            for (const auto &pr : node_pairs_) join(pr.first, pr.second);

            std::vector<vec2> force(parent_.size()), momentum(parent_.size());
            std::vector<double> mass(parent_.size(), 0.0);
            std::vector<int> count(parent_.size(), 0);

            for (size_t bi = 0; bi < bodies.size(); ++bi)
                for (size_t ni = 0; ni < bodies[bi]->n(); ++ni)
                {
                    const size_t r = root(offset_[bi] + ni);
                    const node &nd = bodies[bi]->nodes[ni];
                    force[r] += nd.force;
                    momentum[r] += nd.momentum;
                    mass[r] += nd.mass;
                    ++count[r];
                }

            for (size_t bi = 0; bi < bodies.size(); ++bi)
                for (size_t ni = 0; ni < bodies[bi]->n(); ++ni)
                {
                    const size_t r = root(offset_[bi] + ni);
                    if (count[r] < 2) continue;
                    node &nd = bodies[bi]->nodes[ni];
                    nd.force = force[r] / count[r];
                    nd.mass = mass[r] / count[r];
                    if (!overdamped) nd.momentum = momentum[r] / count[r];
                }
        }

    private:
        double cut_;
        bool fixed_types_;
        std::vector<std::pair<size_t, size_t>> node_pairs_;
        std::vector<size_t> offset_;
        std::vector<size_t> parent_;

        size_t root(size_t i) noexcept
        {
            while (parent_[i] != i) { parent_[i] = parent_[parent_[i]]; i = parent_[i]; }
            return i;
        }

        void join(const size_t i, const size_t j) noexcept
        {
            const size_t a = root(i), b = root(j);
            if (a != b) parent_[b] = a;
        }

        void label(body &b, const size_t edge, const int neighbour_kind) const noexcept
        {
            if (fixed_types_ || b.kind != EPITHELIAL || b.ctype == nullptr) return;
            const int want = (neighbour_kind == LUMEN) ? 0 : (neighbour_kind == EPITHELIAL ? 1 : 2);
            if (want < static_cast<int>(b.ctype->edge_types.size())) b.edge_type[edge] = want;
        }

        // Each end of one edge is tied to the end of the other that it faces
        void tie(const size_t ai, const body &a, const size_t ea,
                 const size_t bi, const body &b, const size_t eb) noexcept
        {
            const size_t a1 = ea, a2 = a.next(ea), b1 = eb, b2 = b.next(eb);
            const double straight = (a.nodes[a1].pos - b.nodes[b1].pos).norm() + (a.nodes[a2].pos - b.nodes[b2].pos).norm();
            const double crossed = (a.nodes[a1].pos - b.nodes[b2].pos).norm() + (a.nodes[a2].pos - b.nodes[b1].pos).norm();
            if (straight <= crossed)
            {
                node_pairs_.emplace_back(offset_[ai] + a1, offset_[bi] + b1);
                node_pairs_.emplace_back(offset_[ai] + a2, offset_[bi] + b2);
            }
            else
            {
                node_pairs_.emplace_back(offset_[ai] + a1, offset_[bi] + b2);
                node_pairs_.emplace_back(offset_[ai] + a2, offset_[bi] + b1);
            }
        }
    };
}

#endif
