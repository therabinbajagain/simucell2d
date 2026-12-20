#ifndef SIMUCELL2D_TOPOLOGY_HPP
#define SIMUCELL2D_TOPOLOGY_HPP

#include <algorithm>
#include <cmath>
#include <memory>
#include <random>
#include <vector>

#include "mesh/body.hpp"
#include "parameters.hpp"

/*
    Changes of topology: a cell splits in two once it passes its division area, and two
    cells of the same type merge into one where their outlines touch.

    Division cuts along the line through the centroid perpendicular to the long axis of the
    outline, which is the plane the three dimensional code uses. Fusion removes the stretch
    of each outline that faces the other and joins the two remainders into one ring.
*/

namespace sc2d
{
    namespace topology
    {
        // Long axis of the outline, from the second moment of its nodes about the centroid
        inline vec2 long_axis(const body &b)
        {
            const vec2 c = b.centroid();
            double xx = 0.0, xy = 0.0, yy = 0.0;
            for (const node &nd : b.nodes)
            {
                const vec2 d = nd.pos - c;
                xx += d.x * d.x; xy += d.x * d.y; yy += d.y * d.y;
            }
            const double tr = xx + yy, det = xx * yy - xy * xy;
            const double root = std::sqrt(std::max(0.0, 0.25 * tr * tr - det));
            const double lambda = 0.5 * tr + root; // the larger eigenvalue
            vec2 u = (std::fabs(xy) > 1e-300) ? vec2(lambda - yy, xy) : (xx >= yy ? vec2(1.0, 0.0) : vec2(0.0, 1.0));
            return u.normalized();
        }

        // Area each body is allowed to reach before it divides, drawn once per body
        inline double draw_division_area(const cell_type_parameters &t, std::mt19937 &rng)
        {
            if (!std::isfinite(t.avg_division_volume)) return t.avg_division_volume;
            if (t.std_division_volume <= 0.0) return t.avg_division_volume;
            std::normal_distribution<double> d(t.avg_division_volume, t.std_division_volume);
            return std::max(t.min_vol, d(rng));
        }

        // Cut one outline along the line through its centroid perpendicular to its long axis
        inline bool divide(const std::shared_ptr<body> &parent, std::shared_ptr<body> &daughter, const int new_id)
        {
            const size_t m = parent->n();
            if (m < 8) return false;

            const vec2 c = parent->centroid();
            const vec2 u = long_axis(*parent);

            // Signed distance of every node to the cutting line
            std::vector<double> f(m);
            for (size_t i = 0; i < m; ++i) f[i] = (parent->nodes[i].pos - c).dot(u);

            // Edges the line crosses, with the point where it does
            std::vector<std::pair<size_t, vec2>> crossing;
            for (size_t i = 0; i < m; ++i)
            {
                const size_t j = parent->next(i);
                if ((f[i] > 0.0) == (f[j] > 0.0)) continue;
                const double w = f[i] / (f[i] - f[j]);
                crossing.emplace_back(i, parent->nodes[i].pos + (parent->nodes[j].pos - parent->nodes[i].pos) * w);
            }
            if (crossing.size() != 2) return false; // a shape the straight cut does not split in two

            const size_t e0 = crossing[0].first, e1 = crossing[1].first;
            const vec2 p0 = crossing[0].second, p1 = crossing[1].second;

            auto side = [&](const size_t start, const size_t stop, const vec2 &first, const vec2 &last)
            {
                std::vector<node> out;
                std::vector<int> types;
                out.push_back(node{});
                out.back().pos = first;
                types.push_back(parent->edge_type[start % m]);
                for (size_t i = (start + 1) % m;; i = (i + 1) % m)
                {
                    out.push_back(parent->nodes[i]);
                    types.push_back(parent->edge_type[i]);
                    if (i == stop) break;
                }
                out.push_back(node{});
                out.back().pos = last;
                types.push_back(parent->edge_type[stop]);
                return std::make_pair(out, types);
            };

            auto first_half = side(e0, e1, p0, p1);
            auto second_half = side(e1, e0, p1, p0);
            if (first_half.first.size() < 4 || second_half.first.size() < 4) return false;

            // The new edge that closes each half is an interface with the sister cell
            const int cut_type = (parent->ctype != nullptr && parent->ctype->edge_types.size() > 1) ? 1 : 0;

            const double area_before = parent->area;
            const double target_before = parent->target_area;

            daughter = std::make_shared<body>();
            daughter->id = new_id;
            daughter->kind = parent->kind;
            daughter->ctype = parent->ctype;
            daughter->nodes = second_half.first;
            daughter->edge_type = second_half.second;
            daughter->edge_type.back() = cut_type;
            daughter->orient();

            parent->nodes = first_half.first;
            parent->edge_type = first_half.second;
            parent->edge_type.back() = cut_type;
            parent->orient();

            // The target area follows the share of the area each half took
            if (area_before > 0.0)
            {
                parent->target_area = target_before * parent->area / area_before;
                daughter->target_area = target_before * daughter->area / area_before;
            }
            parent->target_perimeter = parent->perimeter;
            daughter->target_perimeter = daughter->perimeter;
            parent->update_masses();
            daughter->update_masses();
            return true;
        }

        // Nodes of a that lie within the distance of the outline of b
        inline std::vector<bool> facing(const body &a, const body &b, const double distance)
        {
            std::vector<bool> mark(a.n(), false);
            for (size_t i = 0; i < a.n(); ++i)
            {
                for (size_t e = 0; e < b.n(); ++e)
                {
                    const vec2 &p = b.nodes[e].pos, &q = b.nodes[b.next(e)].pos;
                    const vec2 pq = q - p;
                    const double len2 = pq.squared_norm();
                    const double t = (len2 > 0.0) ? std::max(0.0, std::min(1.0, (a.nodes[i].pos - p).dot(pq) / len2)) : 0.0;
                    if ((a.nodes[i].pos - (p + pq * t)).norm() < distance) { mark[i] = true; break; }
                }
            }
            return mark;
        }

        // The single run of marked nodes, as the first and last index around the ring
        inline bool single_arc(const std::vector<bool> &mark, size_t &first, size_t &last)
        {
            const size_t m = mark.size();
            size_t marked = 0, starts = 0;
            for (size_t i = 0; i < m; ++i)
            {
                if (!mark[i]) continue;
                ++marked;
                if (!mark[(i + m - 1) % m]) { ++starts; first = i; }
            }
            if (marked == 0 || marked >= m - 2 || starts != 1) return false;
            last = first;
            while (mark[(last + 1) % m]) last = (last + 1) % m;
            return true;
        }

        // Join two outlines into one, dropping the stretch of each that faces the other
        inline bool fuse(const std::shared_ptr<body> &a, const std::shared_ptr<body> &b, const double distance)
        {
            if (a->ctype == nullptr || a->ctype != b->ctype) return false;
            const auto mark_a = facing(*a, *b, distance);
            const auto mark_b = facing(*b, *a, distance);
            size_t a1 = 0, a2 = 0, b1 = 0, b2 = 0;
            if (!single_arc(mark_a, a1, a2) || !single_arc(mark_b, b1, b2)) return false;

            auto keep = [](const body &body_ref, const size_t arc_last, const size_t arc_first)
            {
                std::vector<node> out;
                std::vector<int> types;
                for (size_t i = (arc_last + 1) % body_ref.n();; i = (i + 1) % body_ref.n())
                {
                    out.push_back(body_ref.nodes[i]);
                    types.push_back(body_ref.edge_type[i]);
                    if (i == (arc_first + body_ref.n() - 1) % body_ref.n()) break;
                }
                return std::make_pair(out, types);
            };

            auto part_a = keep(*a, a2, a1);
            auto part_b = keep(*b, b2, b1);
            if (part_a.first.size() < 3 || part_b.first.size() < 3) return false;

            const double want = a->area + b->area;
            std::vector<node> best_nodes;
            std::vector<int> best_types;
            double best_err = -1.0;

            for (int reversed = 0; reversed < 2; ++reversed)
            {
                std::vector<node> nodes = part_a.first;
                std::vector<int> types = part_a.second;
                std::vector<node> add = part_b.first;
                std::vector<int> add_types = part_b.second;
                if (reversed) { std::reverse(add.begin(), add.end()); std::reverse(add_types.begin(), add_types.end()); }
                nodes.insert(nodes.end(), add.begin(), add.end());
                types.insert(types.end(), add_types.begin(), add_types.end());

                body probe;
                probe.ctype = a->ctype;
                probe.nodes = nodes;
                probe.edge_type = types;
                probe.update_geometry();
                const double err = std::fabs(std::fabs(probe.area) - want);
                if (best_err < 0.0 || err < best_err) { best_err = err; best_nodes = nodes; best_types = types; }
            }
            if (best_err > 0.5 * want) return false; // the join did not give a sensible outline

            const double target = a->target_area + b->target_area;
            a->nodes = best_nodes;
            a->edge_type = best_types;
            a->orient();
            a->target_area = target;
            a->target_perimeter = a->perimeter;
            a->update_masses();
            return true;
        }

        // One pass over the bodies: divide the ones that are big enough, then fuse the ones that touch
        inline void run(std::vector<std::shared_ptr<body>> &bodies, const global_simulation_parameters &p,
                        std::vector<double> &division_area, std::mt19937 &rng, int &next_id,
                        const double l_min, const double l_max)
        {
            if (p.enable_division)
            {
                const size_t count = bodies.size();
                for (size_t i = 0; i < count; ++i)
                {
                    body &b = *bodies[i];
                    if (b.kind != EPITHELIAL || b.ctype == nullptr) continue;
                    if (division_area.size() <= static_cast<size_t>(b.id)) division_area.resize(b.id + 1, INF);
                    if (!std::isfinite(division_area[b.id])) division_area[b.id] = draw_division_area(*b.ctype, rng);
                    if (b.area < division_area[b.id]) continue;

                    std::shared_ptr<body> daughter;
                    if (!divide(bodies[i], daughter, next_id)) continue;
                    division_area[b.id] = draw_division_area(*b.ctype, rng);
                    division_area.resize(next_id + 1, INF);
                    division_area[next_id] = draw_division_area(*b.ctype, rng);
                    ++next_id;
                    bodies[i]->remesh(l_min, l_max);
                    daughter->remesh(l_min, l_max);
                    bodies.push_back(daughter);
                }
            }

            if (p.enable_fusion && p.fusion_distance > 0.0)
            {
                for (size_t i = 0; i < bodies.size(); ++i)
                    for (size_t j = i + 1; j < bodies.size();)
                    {
                        if (fuse(bodies[i], bodies[j], p.fusion_distance))
                        {
                            bodies[i]->remesh(l_min, l_max);
                            bodies.erase(bodies.begin() + static_cast<long>(j));
                        }
                        else ++j;
                    }
            }
        }
    }
}

#endif
