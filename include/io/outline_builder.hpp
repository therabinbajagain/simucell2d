#ifndef SIMUCELL2D_OUTLINE_BUILDER_HPP
#define SIMUCELL2D_OUTLINE_BUILDER_HPP

#include <cmath>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../mesh/body.hpp"
#include "../parameters.hpp"

/*
    Starting outlines. Either read from a text file or built here.

    File format, one block per body:
        body <cell type name> <number of nodes>
        x y
        ...
    Coordinates are in metres and the order around the outline is kept.

    Built in geometries, chosen with initial_geometry in the deck:
        single   one round cell
        lumen    one round lumen on its own
        pair     two round cells side by side
        cyst     a ring of cells around a round lumen
        slit     two facing sheets of cells around a slit lumen, the plane form of a disc

    The cyst and the slit are built the same way: a lumen outline is drawn first, the cells
    are laid on it as blocks offset outwards, and the ECM line follows outside them. Only the
    lumen outline differs, a circle or a stadium.
*/

namespace sc2d
{
    namespace outline
    {
        inline void fill_rest_lengths(body &b, const double prestretch)
        {
            b.rest_length.assign(b.n(), 0.0);
            b.rest_inner.assign(b.n(), 0.0);
            for (size_t i = 0; i < b.n(); ++i)
            {
                b.rest_length[i] = b.edge_length(i) / (prestretch > 0.0 ? prestretch : 1.0);
                b.rest_inner[i] = b.rest_length[i];
            }
        }

        inline std::shared_ptr<body> make_body(const cell_type_parameters *t, const int id,
                                               const std::vector<vec2> &pts)
        {
            auto b = std::make_shared<body>();
            b->id = id;
            b->ctype = t;
            b->kind = (t != nullptr) ? t->kind : EPITHELIAL;
            b->nodes.resize(pts.size());
            for (size_t i = 0; i < pts.size(); ++i) b->nodes[i].pos = pts[i];
            b->edge_type.assign(pts.size(), 0);
            b->orient();
            b->target_area = b->area;
            b->target_perimeter = b->perimeter;
            b->update_masses();
            return b;
        }

        // Points along a circular arc at a given radius
        inline void arc(std::vector<vec2> &pts, const vec2 &c, const double r,
                        const double a0, const double a1, const double target_edge)
        {
            const double span = std::fabs(a1 - a0) * r;
            const int m = std::max(1, static_cast<int>(std::ceil(span / target_edge)));
            for (int k = 0; k < m; ++k)
            {
                const double a = a0 + (a1 - a0) * (static_cast<double>(k) / m);
                pts.emplace_back(c.x + r * std::cos(a), c.y + r * std::sin(a));
            }
        }

        // Straight run between two points, the end point excluded
        inline void line(std::vector<vec2> &pts, const vec2 &p, const vec2 &q, const double target_edge)
        {
            const double len = (q - p).norm();
            const int m = std::max(1, static_cast<int>(std::ceil(len / target_edge)));
            for (int k = 0; k < m; ++k) pts.push_back(p + (q - p) * (static_cast<double>(k) / m));
        }

        inline std::vector<vec2> circle(const vec2 &c, const double r, const double target_edge)
        {
            std::vector<vec2> pts;
            arc(pts, c, r, 0.0, 2.0 * M_PI, target_edge);
            return pts;
        }


        //--------------------------------------------------------------------------------
        // A stadium: two straight sides of half length a joined by half circles of radius r
        inline std::vector<vec2> stadium(const double a, const double r, const double target_edge)
        {
            std::vector<vec2> pts;
            line(pts, vec2(-a, -r), vec2(a, -r), target_edge);
            arc(pts, vec2(a, 0.0), r, -M_PI / 2.0, M_PI / 2.0, target_edge);
            line(pts, vec2(a, r), vec2(-a, r), target_edge);
            arc(pts, vec2(-a, 0.0), r, M_PI / 2.0, 3.0 * M_PI / 2.0, target_edge);
            return pts;
        }

        // Arc length around a closed outline, with the total as the last entry
        inline std::vector<double> arc_lengths(const std::vector<vec2> &pts)
        {
            std::vector<double> s(pts.size() + 1, 0.0);
            for (size_t i = 0; i < pts.size(); ++i)
                s[i + 1] = s[i] + (pts[(i + 1) % pts.size()] - pts[i]).norm();
            return s;
        }

        // The point at a given arc length, and the outward normal there
        inline void at_arc(const std::vector<vec2> &pts, const std::vector<double> &s,
                           double target, vec2 &pos, vec2 &normal)
        {
            const double total = s.back();
            target = std::fmod(std::fmod(target, total) + total, total);
            size_t i = 0;
            while (i + 1 < s.size() && s[i + 1] < target) ++i;
            const size_t j = (i + 1) % pts.size();
            const double span = std::max(s[i + 1] - s[i], 1e-300);
            const double w = (target - s[i]) / span;
            pos = pts[i] + (pts[j] - pts[i]) * w;
            normal = (pts[j] - pts[i]).normalized().perp();
        }

        // Points along the outline between two arc positions, spaced by the target edge
        inline std::vector<vec2> walk(const std::vector<vec2> &pts, const std::vector<double> &s,
                                      const double from, const double to, const double offset,
                                      const double target_edge)
        {
            const int m = std::max(1, static_cast<int>(std::ceil(std::fabs(to - from) / target_edge)));
            std::vector<vec2> out;
            for (int k = 0; k <= m; ++k)
            {
                vec2 pos, normal;
                at_arc(pts, s, from + (to - from) * (static_cast<double>(k) / m), pos, normal);
                out.push_back(pos + normal * offset);
            }
            return out;
        }

        // One cell as a block laid on a stretch of the lumen outline and offset outwards
        inline std::vector<vec2> cell_block(const std::vector<vec2> &lumen, const std::vector<double> &s,
                                            const double from, const double to, const double height,
                                            const double target_edge)
        {
            std::vector<vec2> inner = walk(lumen, s, from, to, 0.0, target_edge);
            std::vector<vec2> outer = walk(lumen, s, from, to, height, target_edge);
            std::reverse(outer.begin(), outer.end());
            inner.insert(inner.end(), outer.begin(), outer.end());
            return inner;
        }

        //--------------------------------------------------------------------------------
        inline std::vector<std::shared_ptr<body>> build(const global_simulation_parameters &p)
        {
            std::vector<std::shared_ptr<body>> out;
            const double target_edge = 1.5 * p.min_edge_length;
            int id = 0;

            const cell_type_parameters *epi = p.type_named("epithelial");
            const cell_type_parameters *lum = p.type_named("lumen");
            const cell_type_parameters *wall = p.type_named("static_cell");

            if (!p.input_outline_file_path.empty())
            {
                std::ifstream f(p.input_outline_file_path);
                if (!f.is_open()) throw std::runtime_error("cannot open the outline file " + p.input_outline_file_path);
                std::string word, type_name;
                while (f >> word)
                {
                    if (word != "body") { std::getline(f, word); continue; }
                    size_t count = 0;
                    f >> type_name >> count;
                    std::vector<vec2> pts(count);
                    for (size_t i = 0; i < count; ++i) f >> pts[i].x >> pts[i].y;
                    const cell_type_parameters *t = p.type_named(type_name);
                    if (t == nullptr) throw std::runtime_error("the outline file asks for the unknown cell type " + type_name);
                    out.push_back(make_body(t, id++, pts));
                }
                return out;
            }

            if (p.initial_geometry == "lumen")
            {
                if (lum == nullptr) throw std::runtime_error("the deck declares no lumen cell type");
                std::vector<vec2> ring = circle(vec2(0.0, 0.0), p.geometry_lumen_radius, target_edge);
                // An optional ripple r (1 + a cos(n phi)), the seed a buckling needs to start from
                if (p.geometry_seed_amplitude != 0.0)
                    for (vec2 &q : ring)
                    {
                        const double phi = std::atan2(q.y, q.x);
                        q = q * (1.0 + p.geometry_seed_amplitude * std::cos(p.geometry_seed_mode * phi));
                    }
                out.push_back(make_body(lum, id++, ring));

                // A matrix ring around the lumen with no cells between, which loads the
                // matrix by the lumen pressure alone and so tests its law directly
                if (p.geometry_with_ecm && !p.ecm_bodies.empty())
                {
                    auto b = make_body(lum, id++, circle(vec2(0.0, 0.0), p.geometry_lumen_radius + p.geometry_ecm_gap, target_edge));
                    b->ctype = nullptr;
                    b->material = &p.ecm_bodies.front();
                    b->kind = ECM_BODY;
                    b->edge_type.assign(b->n(), 0);
                    fill_rest_lengths(*b, p.ecm_bodies.front().prestretch);
                    if (!p.ecm_bodies.front().bending_rest_flat) b->capture_rest_turn();
                    b->update_masses();
                    out.push_back(b);
                }
            }
            else if (p.initial_geometry == "single")
            {
                if (epi == nullptr) throw std::runtime_error("the deck declares no epithelial cell type");
                out.push_back(make_body(epi, id++, circle(vec2(0.0, 0.0), p.geometry_cell_height, target_edge)));
            }
            else if (p.initial_geometry == "pair")
            {
                if (epi == nullptr) throw std::runtime_error("the deck declares no epithelial cell type");
                const double r = p.geometry_cell_height;
                out.push_back(make_body(epi, id++, circle(vec2(-r * 0.99, 0.0), r, target_edge)));
                out.push_back(make_body(epi, id++, circle(vec2(r * 0.99, 0.0), r, target_edge)));
            }
            else if (p.initial_geometry == "cyst" || p.initial_geometry == "slit")
            {
                if (epi == nullptr) throw std::runtime_error("the deck declares no epithelial cell type");
                const int nc = std::max(1, p.geometry_n_cells);
                const double height = p.geometry_cell_height;

                // The lumen outline the cells are laid on
                std::vector<vec2> lumen_pts =
                    (p.initial_geometry == "slit")
                        ? stadium(p.geometry_slit_half_length, p.geometry_lumen_radius, target_edge)
                        : circle(vec2(0.0, 0.0), p.geometry_lumen_radius, target_edge);
                const std::vector<double> s_lumen = arc_lengths(lumen_pts);
                const double total = s_lumen.back();
                const double gap = 0.25 * p.min_edge_length; // a thin wedge between two neighbours

                for (int c = 0; c < nc; ++c)
                {
                    const double from = total * c / nc + 0.5 * gap;
                    const double to = total * (c + 1) / nc - 0.5 * gap;
                    out.push_back(make_body(epi, id++, cell_block(lumen_pts, s_lumen, from, to, height, target_edge)));
                }

                if (p.geometry_with_lumen && lum != nullptr)
                {
                    // The lumen sits just inside the apical faces, within the contact cutoff
                    std::vector<vec2> inner;
                    for (size_t i = 0; i < lumen_pts.size(); ++i)
                    {
                        vec2 pos, normal;
                        at_arc(lumen_pts, s_lumen, s_lumen[i], pos, normal);
                        inner.push_back(pos - normal * (0.2 * p.min_edge_length));
                    }
                    out.push_back(make_body(lum, id++, inner));
                }

                if (p.geometry_with_ecm && !p.ecm_bodies.empty())
                {
                    std::vector<vec2> shell = walk(lumen_pts, s_lumen, 0.0, total,
                                                   height + p.geometry_ecm_gap, target_edge);
                    shell.pop_back(); // the walk closes the ring, so drop the repeated point
                    auto b = make_body(wall != nullptr ? wall : epi, id++, shell);
                    b->ctype = nullptr;
                    b->material = &p.ecm_bodies.front();
                    b->kind = ECM_BODY;
                    b->edge_type.assign(b->n(), 0);
                    fill_rest_lengths(*b, p.ecm_bodies.front().prestretch);
                    // Unless the deck asks for a flat rest state, the matrix is stress free in
                    // the shape it was built in, as it would be after remodelling
                    if (!p.ecm_bodies.front().bending_rest_flat) b->capture_rest_turn();
                    b->update_masses();
                    out.push_back(b);
                }
            }
            else
            {
                throw std::runtime_error("no input outline file and no known initial_geometry (single, lumen, pair, cyst, slit)");
            }

            return out;
        }
    }
}

#endif
