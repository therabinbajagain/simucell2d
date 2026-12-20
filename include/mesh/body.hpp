#ifndef SIMUCELL2D_BODY_HPP
#define SIMUCELL2D_BODY_HPP

#include <algorithm>
#include <cassert>
#include <string>
#include <unordered_map>
#include <vector>

#include "../parameters.hpp"
#include "../vec2.hpp"
#include "../ecm/edge_laws.hpp"

/*
    A body is one closed outline: an epithelial cell, the lumen, an ECM line or a static
    wall. Node i and node i + 1 are the ends of edge i, and the last edge closes the ring.
    The outline is kept counter clockwise, so the normal of an edge points out of the body.
*/

namespace sc2d
{
    struct node
    {
        vec2 pos;
        vec2 momentum;   // mass times velocity, per metre of depth
        vec2 force;
        vec2 vel;        // velocity of the last step, used by the viscous laws
        double mass = 0.0;
    };

    class body
    {
    public:
        int id = 0;
        int kind = EPITHELIAL;
        const cell_type_parameters *ctype = nullptr; // cells, lumen and walls
        const ecm_material *material = nullptr;      // ECM lines only

        std::vector<node> nodes;
        std::vector<int> edge_type;      // index into the type list of the cell type
        std::vector<char> coupled;       // contact model 2: the edge is paired with one of another body
        std::vector<double> rest_length; // ECM: rest length of the edge [m]
        std::vector<double> rest_inner;  // ECM Maxwell: internal rest length [m]
        std::vector<double> rest_turn;   // rest turn angle at each node [rad], empty = flat rest

        double area = 0.0;
        double perimeter = 0.0;
        double target_area = 0.0;
        double target_perimeter = 0.0;
        double pressure = 0.0;

        double tension_energy = 0.0;
        double bending_energy = 0.0;
        double pressure_energy = 0.0;
        double spring_energy = 0.0;
        double self_contact_energy = 0.0;
        double self_contact_max_penetration = 0.0;
        double perimeter_energy = 0.0;
        double dissipated = 0.0;

        size_t n() const noexcept { return nodes.size(); }
        size_t next(const size_t i) const noexcept { return (i + 1) % nodes.size(); }
        size_t prev(const size_t i) const noexcept { return (i + nodes.size() - 1) % nodes.size(); }

        bool is_static() const noexcept { return kind == STATIC_BODY; }

        // Tangent, normal and length of one edge
        vec2 edge_vector(const size_t i) const noexcept { return nodes[next(i)].pos - nodes[i].pos; }
        double edge_length(const size_t i) const noexcept { return edge_vector(i).norm(); }
        vec2 edge_normal(const size_t i) const noexcept { return edge_vector(i).normalized().perp(); }

        //--------------------------------------------------------------------------------
        // Signed area and perimeter of the outline
        void update_geometry() noexcept
        {
            double a2 = 0.0, per = 0.0;
            for (size_t i = 0; i < n(); ++i)
            {
                const vec2 &p = nodes[i].pos, &q = nodes[next(i)].pos;
                a2 += p.cross(q);
                per += (q - p).norm();
            }
            area = 0.5 * a2;
            perimeter = per;
        }

        // Put the outline counter clockwise so the edge normals point outwards
        void orient() noexcept
        {
            update_geometry();
            if (area >= 0.0) return;
            std::reverse(nodes.begin(), nodes.end());
            std::reverse(edge_type.begin(), edge_type.end());
            std::rotate(edge_type.begin(), edge_type.begin() + 1, edge_type.end());
            update_geometry();
        }

        // Node mass from the mass density and the area, shared equally
        void update_masses() noexcept
        {
            const double total = (material != nullptr)
                                     ? material->areal_density * perimeter
                                     : (ctype != nullptr ? ctype->mass_density * area : 0.0);
            const double m = (n() > 0) ? total / static_cast<double>(n()) : 0.0;
            for (node &nd : nodes) nd.mass = m;
        }

        void reset_forces() noexcept { for (node &nd : nodes) nd.force.reset(); }

        //--------------------------------------------------------------------------------
        // Target area follows the growth rate, and never falls below the smallest allowed area
        void update_target_area(const double dt) noexcept
        {
            if (ctype == nullptr) return;
            target_area += ctype->avg_growth_rate * dt;
            if (target_area < ctype->min_vol) target_area = ctype->min_vol;
        }

        // Inner pressure of a cell or of the lumen
        void update_pressure() noexcept
        {
            if (ctype == nullptr || ctype->bulk_modulus <= 0.0 || target_area <= 0.0) { pressure = 0.0; return; }
            pressure = -ctype->bulk_modulus * std::log(area / target_area);
            if (pressure > ctype->max_inner_pressure) pressure = ctype->max_inner_pressure;
            pressure_energy = ctype->bulk_modulus * (area * std::log(area / target_area) - area);
        }

        // Pressure pushes every edge along its outward normal, shared by its two nodes
        void apply_pressure() noexcept
        {
            if (pressure == 0.0) return;
            for (size_t i = 0; i < n(); ++i)
            {
                const vec2 push = edge_vector(i).perp() * (0.5 * pressure);
                nodes[i].force += push;
                nodes[next(i)].force += push;
            }
        }

        //--------------------------------------------------------------------------------
        // Line tension of every edge, plus the spring that holds the whole perimeter
        void apply_tension_and_perimeter_elasticity() noexcept
        {
            if (ctype == nullptr) return;

            if (ctype->target_isoperimetric_ratio > 0.0)
                target_perimeter = std::sqrt(ctype->target_isoperimetric_ratio * std::max(area, 1e-300));

            double extra = 0.0;
            perimeter_energy = 0.0;
            if (ctype->area_elasticity_modulus > 0.0 && target_perimeter > 0.0)
            {
                const double x = perimeter / target_perimeter - 1.0;
                extra = (ctype->area_elasticity_modulus / target_perimeter) * x;
                perimeter_energy = 0.5 * ctype->area_elasticity_modulus * x * x;
            }

            tension_energy = 0.0;
            for (size_t i = 0; i < n(); ++i)
            {
                const auto &et = ctype->type_of(edge_type[i]);
                const double adhesion = (i < coupled.size() && coupled[i]) ? et.coupled_adhesion_energy : 0.0;
                const double gamma = et.surface_tension - adhesion + extra;
                if (gamma == 0.0) continue;
                const vec2 t = edge_vector(i).normalized();
                nodes[i].force += t * gamma;
                nodes[next(i)].force -= t * gamma;
                tension_energy += gamma * edge_length(i);
            }
        }

        //--------------------------------------------------------------------------------
        // Bending resists the turn between two edges that meet at a node
        void apply_bending() noexcept
        {
            if (ctype == nullptr && material == nullptr) return;

            const double max_angle = (ctype != nullptr ? ctype->bending_max_angle : 180.0) * M_PI / 180.0;
            bending_energy = 0.0;

            for (size_t i = 0; i < n(); ++i)
            {
                const size_t h = prev(i), j = next(i);
                const double kappa = bending_modulus_at(h, i);
                if (kappa == 0.0) continue;

                const vec2 u = nodes[i].pos - nodes[h].pos;
                const vec2 v = nodes[j].pos - nodes[i].pos;
                const double l1 = u.norm(), l2 = v.norm();
                if (l1 == 0.0 || l2 == 0.0) continue;

                // Cosine and sine of the angle the outline turns through at this node
                const double s = std::max(-1.0, std::min(1.0, u.dot(v) / (l1 * l2)));
                const double x = u.cross(v) / (l1 * l2);
                if (std::acos(s) > max_angle) continue;

                // The rest state is a flat line unless the body kept the turn it was built with
                const double t0 = (i < rest_turn.size()) ? rest_turn[i] : 0.0;
                const double c0 = std::cos(t0), s0 = std::sin(t0);
                const double m = s * c0 + x * s0;   // cosine of the turn measured from the rest turn

                const double c = 2.0 * kappa / (l1 + l2);
                bending_energy += c * (1.0 - m);

                // Gradients of the two turn terms at fixed edge lengths
                const vec2 ds_du = v / (l1 * l2) - u * (s / (l1 * l1));
                const vec2 ds_dv = u / (l1 * l2) - v * (s / (l2 * l2));
                const vec2 dx_du = v.perp() * (1.0 / (l1 * l2)) - u * (x / (l1 * l1));
                const vec2 dx_dv = u.perp() * (-1.0 / (l1 * l2)) - v * (x / (l2 * l2));
                const vec2 dm_du = ds_du * c0 + dx_du * s0;
                const vec2 dm_dv = ds_dv * c0 + dx_dv * s0;
                // Gradient of the prefactor, which depends on the two edge lengths
                const double dc = -2.0 * kappa / ((l1 + l2) * (l1 + l2));
                const vec2 dc_du = u.normalized() * dc, dc_dv = v.normalized() * dc;

                const vec2 g_u = dc_du * (1.0 - m) - dm_du * c;
                const vec2 g_v = dc_dv * (1.0 - m) - dm_dv * c;

                nodes[h].force += g_u;
                nodes[i].force += g_v - g_u;
                nodes[j].force -= g_v;
            }
        }

        //--------------------------------------------------------------------------------
        // Edge springs of an ECM line, with the law given in the deck
        void apply_edge_laws(const double dt) noexcept
        {
            if (material == nullptr) return;
            const ecm_material &m = *material;
            spring_energy = 0.0;

            for (size_t i = 0; i < n(); ++i)
            {
                const double l0 = rest_length[i];
                if (l0 <= 0.0) continue;
                const double l = edge_length(i);
                if (l == 0.0) continue;
                const vec2 t = edge_vector(i) / l;

                const double K = ecm::edge_stiffness(m.E, m.h, l0);
                double f = 0.0;

                if (m.kind == law::Hookean)
                {
                    const double x = l - l0;
                    f = ecm::spring_force(K, x);
                    spring_energy += ecm::spring_energy(K, x);
                }
                else if (m.kind == law::Kvm)
                {
                    const double x = l - l0;
                    const double eta_e = ecm::edge_viscosity(m.eta, m.h, l0);
                    const double v_rel = (nodes[next(i)].vel - nodes[i].vel).dot(t);
                    f = ecm::spring_force(K, x) + ecm::kvm_dashpot_force(eta_e, v_rel);
                    spring_energy += ecm::spring_energy(K, x);
                    dissipated += ecm::kvm_dashpot_heat(eta_e, v_rel, dt);
                }
                else if (m.kind == law::Maxwell)
                {
                    const double eta_e = ecm::edge_viscosity(m.eta, m.h, l0);
                    const double tau = ecm::relaxation_time(eta_e, K);
                    const auto step = ecm::maxwell_relax(rest_inner[i], l0, 0.0, l, ecm::maxwell_decay(dt, tau), K);
                    rest_inner[i] = step.rest;
                    f = ecm::spring_force(K, step.extension);
                    spring_energy += ecm::spring_energy(K, step.extension);
                    dissipated += step.heat;
                }
                else // Ogden
                {
                    const double mu0 = ecm::ogden_mu0_from(m.E, m.nu, m.mu_O);
                    f = ecm::ogden_edge_force(mu0, m.alpha, m.h, l / l0);
                    spring_energy += ecm::ogden_edge_energy(mu0, m.alpha, m.h, l0, l / l0);
                }

                if (m.gamma > 0.0) f += m.gamma;

                nodes[i].force += t * f;
                nodes[next(i)].force -= t * f;

                update_rest_state(i, l, l0, f, dt);
            }
        }

        //--------------------------------------------------------------------------------
        // The rest state of one matrix edge can follow the current length, which is
        // remodelling, and can lengthen with the stress it carries, which is growth.
        void update_rest_state(const size_t i, const double l, const double l0,
                               const double f, const double dt) noexcept
        {
            const ecm_material &m = *material;
            double rest = l0;

            // Remodelling: the rest length relaxes towards the current length
            if (m.remodelling_time > 0.0) rest = l + (rest - l) * std::exp(-dt / m.remodelling_time);

            // Growth: the stress above the homeostatic one lengthens the rest state
            if (m.growth_viscosity > 0.0 && m.h > 0.0)
            {
                double rate = (f / m.h - m.growth_homeostatic) / m.growth_viscosity;
                if (m.growth_only && rate < 0.0) rate = 0.0;
                rest *= 1.0 + rate * dt;
            }

            if (rest != l0 && l0 > 0.0)
            {
                rest_inner[i] *= rest / l0; // the maxwell state follows the rest state
                rest_length[i] = rest;
            }
        }

        //--------------------------------------------------------------------------------
        // Repulsion between a node and the parts of its own outline that are not its
        // neighbours, so a body cannot pass through itself. A node is pushed away as soon
        // as it comes closer than the cutoff, and the two edges meeting at the node, and
        // their neighbours, are left out.
        void apply_self_contact() noexcept
        {
            self_contact_energy = 0.0;
            self_contact_max_penetration = 0.0;
            if (ctype == nullptr) return;
            const double k_s = ctype->self_repulsion_strength;
            const double delta = ctype->self_contact_cutoff;
            if (!(k_s > 0.0) || !(delta > 0.0) || n() < 8) return;

            // Distance measured along the outline, so that neighbours on the same smooth
            // stretch are left out and only a fold that comes back on itself is pushed apart
            std::vector<double> arc(n() + 1, 0.0);
            for (size_t i = 0; i < n(); ++i) arc[i + 1] = arc[i] + edge_length(i);
            const double ring = arc[n()];

            // The edges are put in a grid whose cell is the cutoff, so only the nine
            // neighbouring cells of a node have to be tested
            std::unordered_map<long long, std::vector<size_t>> grid;
            vec2 lo = nodes[0].pos;
            for (const node &nd : nodes) { lo.x = std::min(lo.x, nd.pos.x); lo.y = std::min(lo.y, nd.pos.y); }
            lo -= vec2(delta, delta);
            auto cell = [&](const double v) { return static_cast<long>(std::floor(v / delta)); };
            auto key = [](const long x, const long y) { return (static_cast<long long>(x) << 32) ^ (y & 0xffffffffLL); };

            for (size_t e = 0; e < n(); ++e)
            {
                const vec2 &p = nodes[e].pos, &q = nodes[next(e)].pos;
                for (long x = cell(std::min(p.x, q.x) - lo.x - delta); x <= cell(std::max(p.x, q.x) - lo.x + delta); ++x)
                    for (long y = cell(std::min(p.y, q.y) - lo.y - delta); y <= cell(std::max(p.y, q.y) - lo.y + delta); ++y)
                        grid[key(x, y)].push_back(e);
            }

            for (size_t i = 0; i < n(); ++i)
            {
                const vec2 &p = nodes[i].pos;
                const double node_length = 0.5 * (edge_length(prev(i)) + edge_length(i));
                double best = delta * delta;
                size_t best_e = 0; double best_t = 0.0; bool found = false;

                const long gx = cell(p.x - lo.x), gy = cell(p.y - lo.y);
                for (long dx = -1; dx <= 1; ++dx)
                    for (long dy = -1; dy <= 1; ++dy)
                    {
                        const auto it = grid.find(key(gx + dx, gy + dy));
                        if (it == grid.end()) continue;
                        for (const size_t e : it->second)
                        {
                            if (!is_far_enough(i, e, arc, ring, delta)) continue;
                            const vec2 &a = nodes[e].pos, &b = nodes[next(e)].pos;
                            const vec2 ab = b - a;
                            const double len2 = ab.squared_norm();
                            const double t = (len2 > 0.0) ? std::max(0.0, std::min(1.0, (p - a).dot(ab) / len2)) : 0.0;
                            const double d2 = (p - (a + ab * t)).squared_norm();
                            if (d2 < best && d2 > 0.0) { best = d2; best_e = e; best_t = t; found = true; }
                        }
                    }
                if (!found) continue;

                node &a = nodes[best_e];
                node &b = nodes[next(best_e)];
                const vec2 y = a.pos + (b.pos - a.pos) * best_t;
                const double d = std::sqrt(best);
                const double pen = delta - d;
                const vec2 force = (p - y) * (k_s * node_length * pen / d);
                nodes[i].force += force;
                a.force -= force * (1.0 - best_t);
                b.force -= force * best_t;

                // The length carried by the node is itself a function of where its two
                // neighbours are, and that part of the energy is taken into account too
                const double w = -0.5 * k_s * pen * pen;
                const vec2 t1 = (nodes[i].pos - nodes[prev(i)].pos).normalized();
                const vec2 t2 = (nodes[next(i)].pos - nodes[i].pos).normalized();
                nodes[prev(i)].force -= t1 * (0.5 * w);
                nodes[i].force += (t1 - t2) * (0.5 * w);
                nodes[next(i)].force += t2 * (0.5 * w);
                self_contact_energy += 0.5 * k_s * node_length * pen * pen;
                self_contact_max_penetration = std::max(self_contact_max_penetration, pen);
            }
        }

        //--------------------------------------------------------------------------------
        // Split the edges that grew too long and collapse the ones that became too short
        void remesh(const double l_min, const double l_max) noexcept
        {
            size_t i = 0;
            while (i < n() && n() < 20000)
            {
                if (edge_length(i) <= l_max) { ++i; continue; }
                const size_t j = next(i);
                node mid;
                mid.pos = (nodes[i].pos + nodes[j].pos) * 0.5;
                mid.momentum = (nodes[i].momentum + nodes[j].momentum) * 0.5;
                mid.vel = (nodes[i].vel + nodes[j].vel) * 0.5;
                mid.mass = nodes[i].mass;
                nodes.insert(nodes.begin() + static_cast<long>(i) + 1, mid);
                edge_type.insert(edge_type.begin() + static_cast<long>(i) + 1, edge_type[i]);
                if (!rest_turn.empty()) rest_turn.insert(rest_turn.begin() + static_cast<long>(i) + 1, 0.0);
                if (material != nullptr)
                {
                    rest_length.insert(rest_length.begin() + static_cast<long>(i) + 1, rest_length[i] * 0.5);
                    rest_length[i] *= 0.5;
                    rest_inner.insert(rest_inner.begin() + static_cast<long>(i) + 1, rest_inner[i] * 0.5);
                    rest_inner[i] *= 0.5;
                }
                // the index is kept so the first half of the edge is checked again
            }

            for (size_t k = 0; k < n() && n() > 8;)
            {
                const size_t i = k;
                if (edge_length(i) >= l_min) { ++k; continue; }
                const size_t j = next(i);
                nodes[i].pos = (nodes[i].pos + nodes[j].pos) * 0.5;
                nodes[i].momentum = (nodes[i].momentum + nodes[j].momentum) * 0.5;
                nodes.erase(nodes.begin() + static_cast<long>(j));
                if (!rest_turn.empty())
                {
                    rest_turn[i] += rest_turn[j % rest_turn.size()];
                    rest_turn.erase(rest_turn.begin() + static_cast<long>(j));
                }
                if (material != nullptr)
                {
                    // The merged node sits at the middle of the edge that goes, so each of
                    // the two edges beside it takes over half of that edge's rest length
                    const size_t h = (i + rest_length.size() - 1) % rest_length.size();
                    const double half = 0.5 * rest_length[i], half_inner = 0.5 * rest_inner[i];
                    rest_length[h] += half;
                    rest_inner[h] += half_inner;
                    rest_length[i] = half + rest_length[j % rest_length.size()];
                    rest_inner[i] = half_inner + rest_inner[j % rest_inner.size()];
                    rest_length.erase(rest_length.begin() + static_cast<long>(j));
                    rest_inner.erase(rest_inner.begin() + static_cast<long>(j));
                }
                edge_type.erase(edge_type.begin() + static_cast<long>(j));
                if (j == 0) break; // the ring wrapped around
            }
        }

        // Keep the turn at every node as the rest state, so the outline as built carries no
        // bending stress. Called once, after the nodes are in place.
        void capture_rest_turn() noexcept
        {
            rest_turn.assign(n(), 0.0);
            for (size_t i = 0; i < n(); ++i)
            {
                const vec2 u = nodes[i].pos - nodes[prev(i)].pos;
                const vec2 v = nodes[next(i)].pos - nodes[i].pos;
                const double l1 = u.norm(), l2 = v.norm();
                if (l1 == 0.0 || l2 == 0.0) continue;
                rest_turn[i] = std::atan2(u.cross(v) / (l1 * l2), u.dot(v) / (l1 * l2));
            }
        }

        // Smallest box that holds the outline
        void aabb(vec2 &lo, vec2 &hi) const noexcept
        {
            lo = hi = nodes[0].pos;
            for (const node &nd : nodes)
            {
                lo.x = std::min(lo.x, nd.pos.x); lo.y = std::min(lo.y, nd.pos.y);
                hi.x = std::max(hi.x, nd.pos.x); hi.y = std::max(hi.y, nd.pos.y);
            }
        }

        vec2 centroid() const noexcept
        {
            vec2 c;
            for (const node &nd : nodes) c += nd.pos;
            return c / static_cast<double>(n());
        }

    private:
        // True when the edge is far enough around the outline from the node to be a real
        // contact. Both ends of the edge must be further than the cutoff in arc length, and
        // the two edges that meet at the node are always left out.
        bool is_far_enough(const size_t node_id, const size_t edge_id,
                           const std::vector<double> &arc, const double ring,
                           const double delta) const noexcept
        {
            const size_t m = n();
            if (edge_id == node_id || edge_id == prev(node_id)) return false;
            for (const size_t end : {edge_id, (edge_id + 1) % m})
            {
                const double gap = std::fabs(arc[end] - arc[node_id]);
                if (std::min(gap, ring - gap) < delta) return false;
            }
            return true;
        }

        // Bending stiffness seen by the node between two edges
        double bending_modulus_at(const size_t e1, const size_t e2) const noexcept
        {
            if (material != nullptr) return material->B;
            const double a = ctype->type_of(edge_type[e1]).bending_modulus;
            const double b = ctype->type_of(edge_type[e2]).bending_modulus;
            return 0.5 * (a + b);
        }
    };
}

#endif
