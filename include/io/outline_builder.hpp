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
        pair     two round cells side by side
        cyst     a ring of cells around a lumen, with an ECM line outside when asked for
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

            if (p.initial_geometry == "single")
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
            else if (p.initial_geometry == "cyst")
            {
                if (epi == nullptr) throw std::runtime_error("the deck declares no epithelial cell type");
                const int nc = std::max(1, p.geometry_n_cells);
                const double r_in = p.geometry_lumen_radius;
                const double r_out = r_in + p.geometry_cell_height;
                const double gap = 0.25 * p.min_edge_length; // a thin wedge between two neighbours

                for (int c = 0; c < nc; ++c)
                {
                    const double a0 = 2.0 * M_PI * c / nc + gap / r_out;
                    const double a1 = 2.0 * M_PI * (c + 1) / nc - gap / r_out;
                    std::vector<vec2> pts;
                    arc(pts, vec2(0.0, 0.0), r_out, a0, a1, target_edge);
                    line(pts, vec2(r_out * std::cos(a1), r_out * std::sin(a1)),
                         vec2(r_in * std::cos(a1), r_in * std::sin(a1)), target_edge);
                    arc(pts, vec2(0.0, 0.0), r_in, a1, a0, target_edge);
                    line(pts, vec2(r_in * std::cos(a0), r_in * std::sin(a0)),
                         vec2(r_out * std::cos(a0), r_out * std::sin(a0)), target_edge);
                    out.push_back(make_body(epi, id++, pts));
                }

                if (p.geometry_with_lumen && lum != nullptr)
                    out.push_back(make_body(lum, id++, circle(vec2(0.0, 0.0), r_in * 0.98, target_edge)));

                if (p.geometry_with_ecm && !p.ecm_bodies.empty())
                {
                    auto b = make_body(wall != nullptr ? wall : epi, id++,
                                       circle(vec2(0.0, 0.0), r_out + p.geometry_ecm_gap, target_edge));
                    b->ctype = nullptr;
                    b->material = &p.ecm_bodies.front();
                    b->kind = ECM_BODY;
                    b->edge_type.assign(b->n(), 0);
                    fill_rest_lengths(*b, p.ecm_bodies.front().prestretch);
                    b->update_masses();
                    out.push_back(b);
                }
            }
            else
            {
                throw std::runtime_error("no input outline file and no known initial_geometry (single, pair, cyst)");
            }

            return out;
        }
    }
}

#endif
