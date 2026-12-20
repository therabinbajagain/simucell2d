#ifndef SIMUCELL2D_DECK_READER_HPP
#define SIMUCELL2D_DECK_READER_HPP

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "parameters.hpp"
#include "ecm/edge_laws.hpp"

/*
    Reader for the parameter file. The file uses the same tags as the 3D deck but is not
    required to be well formed XML, so the reader scans for tag pairs instead of building
    a tree. Unknown tags are ignored and missing tags keep their default value.
*/

namespace sc2d
{
    namespace deck
    {
        inline std::string trim(const std::string &s)
        {
            const auto a = s.find_first_not_of(" \t\r\n");
            if (a == std::string::npos) return "";
            const auto b = s.find_last_not_of(" \t\r\n");
            return s.substr(a, b - a + 1);
        }

        // Text between <tag> and </tag>, searched from pos. end is set past the closing tag.
        inline bool block(const std::string &txt, const std::string &tag, const size_t pos,
                          std::string &inner, size_t &end)
        {
            const std::string open = "<" + tag + ">", close = "</" + tag + ">";
            const auto a = txt.find(open, pos);
            if (a == std::string::npos) return false;
            const auto b = txt.find(close, a + open.size());
            if (b == std::string::npos) return false;
            inner = txt.substr(a + open.size(), b - a - open.size());
            end = b + close.size();
            return true;
        }

        inline bool has(const std::string &txt, const std::string &tag)
        {
            std::string in; size_t e = 0;
            return block(txt, tag, 0, in, e);
        }

        inline std::string str(const std::string &txt, const std::string &tag, const std::string &fallback)
        {
            std::string in; size_t e = 0;
            return block(txt, tag, 0, in, e) ? trim(in) : fallback;
        }

        inline double num(const std::string &txt, const std::string &tag, const double fallback)
        {
            std::string in; size_t e = 0;
            if (!block(txt, tag, 0, in, e)) return fallback;
            const std::string v = trim(in);
            if (v == "inf" || v == "INF" || v == "Inf") return INF;
            if (v == "-inf" || v == "-INF") return -INF;
            try { return std::stod(v); } catch (...) { return fallback; }
        }

        inline int integer(const std::string &txt, const std::string &tag, const int fallback)
        {
            const double v = num(txt, tag, static_cast<double>(fallback));
            return static_cast<int>(v);
        }

        inline bool flag(const std::string &txt, const std::string &tag, const bool fallback)
        {
            return integer(txt, tag, fallback ? 1 : 0) != 0;
        }

        // Remove the comment blocks so a commented out tag is not read as a value
        inline std::string strip_comments(std::string t)
        {
            for (;;)
            {
                const auto a = t.find("<!--");
                if (a == std::string::npos) break;
                const auto b = t.find("-->", a);
                if (b == std::string::npos) { t.erase(a); break; }
                t.erase(a, b + 3 - a);
            }
            for (;;)
            {
                const auto a = t.find("<! -->");
                if (a == std::string::npos) break;
                t.erase(a, 6);
            }
            return t;
        }

        inline int edge_type_id_from_name(const std::string &n)
        {
            if (n == "apical") return 0;
            if (n == "lateral") return 1;
            if (n == "basal") return 2;
            if (n == "ecm_face" || n == "ecm_edge") return 3;
            if (n == "lumen_face" || n == "lumen_edge") return 4;
            return 6;
        }

        inline int body_kind_from_name(const std::string &n)
        {
            if (n == "ecm") return ECM_BODY;
            if (n == "lumen") return LUMEN;
            if (n == "static_cell" || n == "static") return STATIC_BODY;
            return EPITHELIAL;
        }

        inline global_simulation_parameters read(const std::string &path)
        {
            std::ifstream f(path);
            if (!f.is_open()) throw std::runtime_error("cannot open the parameter file " + path);
            std::stringstream ss; ss << f.rdbuf();
            const std::string txt = strip_comments(ss.str());

            global_simulation_parameters p;

            std::string in; size_t e = 0;
            if (block(txt, "global_simulation_parameters", 0, in, e))
            {
                p.input_outline_file_path = str(in, "input_outline_file_path", str(in, "input_mesh_file_path", ""));
                p.output_folder_path = str(in, "output_mesh_folder_path", p.output_folder_path);
                p.initial_geometry = str(in, "initial_geometry", "");
                p.geometry_n_cells = integer(in, "geometry_n_cells", p.geometry_n_cells);
                p.geometry_lumen_radius = num(in, "geometry_lumen_radius", p.geometry_lumen_radius);
                p.geometry_slit_half_length = num(in, "geometry_slit_half_length", p.geometry_slit_half_length);
                p.geometry_seed_amplitude = num(in, "geometry_seed_amplitude", p.geometry_seed_amplitude);
                p.geometry_seed_mode = integer(in, "geometry_seed_mode", p.geometry_seed_mode);
                p.geometry_cell_height = num(in, "geometry_cell_height", p.geometry_cell_height);
                p.geometry_ecm_gap = num(in, "geometry_ecm_gap", p.geometry_ecm_gap);
                p.geometry_with_lumen = flag(in, "geometry_with_lumen", p.geometry_with_lumen);
                p.geometry_with_ecm = flag(in, "geometry_with_ecm", p.geometry_with_ecm);
                p.fixed_edge_types = flag(in, "fixed_face_types", p.fixed_edge_types);
                p.free_faces_basal = flag(in, "free_faces_basal", p.free_faces_basal);
                p.enable_remeshing = flag(in, "enable_remeshing", p.enable_remeshing);
                p.contact_model_index = integer(in, "contact_model_index", p.contact_model_index);
                p.dynamic_model_index = integer(in, "dynamic_model_index", p.dynamic_model_index);
                p.coupling_cutoff = num(in, "coupling_cutoff", p.coupling_cutoff);
                p.adhesion_range = num(in, "adhesion_range", p.adhesion_range);
                p.enable_division = flag(in, "enable_division", p.enable_division);
                p.enable_fusion = flag(in, "enable_fusion", p.enable_fusion);
                p.fusion_distance = num(in, "fusion_distance", p.fusion_distance);
                p.topology_period = integer(in, "topology_period", p.topology_period);
            }

            if (block(txt, "numerical_parameters", 0, in, e))
            {
                p.damping_coefficient = num(in, "damping_coefficient", p.damping_coefficient);
                p.simulation_duration = num(in, "simulation_duration", p.simulation_duration);
                p.sampling_period = num(in, "sampling_period", p.sampling_period);
                p.time_step = num(in, "time_step", p.time_step);
                p.min_edge_length = num(in, "min_edge_length", p.min_edge_length);
                p.contact_cutoff_adhesion = num(in, "contact_cutoff_adhesion", p.contact_cutoff_adhesion);
                p.contact_cutoff_repulsion = num(in, "contact_cutoff_repulsion", p.contact_cutoff_repulsion);
                p.statistics_period = integer(in, "statistics_period", p.statistics_period);
            }

            // Cell types, each with its own list of sides
            std::string types_block;
            if (block(txt, "cell_types", 0, types_block, e))
            {
                size_t pos = 0, end = 0; std::string one;
                while (block(types_block, "cell_type", pos, one, end))
                {
                    pos = end;
                    cell_type_parameters t;
                    t.name = str(one, "cell_type_name", t.name);
                    t.kind = body_kind_from_name(t.name);
                    t.mass_density = num(one, "cell_mass_density", t.mass_density);
                    t.bulk_modulus = num(one, "cell_bulk_modulus", t.bulk_modulus);
                    t.max_inner_pressure = num(one, "max_inner_pressure", t.max_inner_pressure);
                    t.initial_pressure = num(one, "initial_pressure", t.initial_pressure);
                    t.avg_growth_rate = num(one, "avg_growth_rate", t.avg_growth_rate);
                    t.target_isoperimetric_ratio = num(one, "target_isoperimetric_ratio", t.target_isoperimetric_ratio);
                    t.area_elasticity_modulus = num(one, "area_elasticity_modulus", t.area_elasticity_modulus);
                    t.min_vol = num(one, "min_vol", t.min_vol);
                    t.bending_max_angle = num(one, "bending_max_angle", t.bending_max_angle);
                    t.self_repulsion_strength = num(one, "self_repulsion_strength", t.self_repulsion_strength);
                    t.self_contact_cutoff = num(one, "self_contact_cutoff", t.self_contact_cutoff);
                    t.avg_division_volume = num(one, "avg_division_volume", t.avg_division_volume);
                    t.std_division_volume = num(one, "std_division_volume", t.std_division_volume);

                    std::string sides;
                    size_t spos = 0, send = 0; std::string side;
                    if (block(one, "face_types", 0, sides, send) || block(one, "edge_types", 0, sides, send))
                    {
                        while (block(sides, "face_type", spos, side, send) || block(sides, "edge_type", spos, side, send))
                        {
                            spos = send;
                            edge_type_parameters s;
                            s.name = str(side, "face_type_name", str(side, "edge_type_name", "apical"));
                            s.global_id = integer(side, "global_face_id", edge_type_id_from_name(s.name));
                            s.surface_tension = num(side, "surface_tension", 0.0);
                            s.coupled_adhesion_energy = num(side, "coupled_adhesion_energy", 0.0);
                            s.adhesion_energy = num(side, "adhesion_energy", 0.0);
                            s.bending_modulus = num(side, "bending_modulus", 0.0);
                            s.adherence_strength = num(side, "adherence_strength", 0.0);
                            s.repulsion_strength = num(side, "repulsion_strength", 0.0);
                            t.edge_types.push_back(s);
                        }
                    }
                    if (t.edge_types.empty()) t.edge_types.push_back(edge_type_parameters{});
                    p.cell_types.push_back(t);
                }
            }

            // ECM lines
            size_t epos = 0, eend = 0; std::string one_ecm;
            while (block(txt, "ecm", epos, one_ecm, eend))
            {
                epos = eend;
                ecm_material m;
                const std::string law_name = str(one_ecm, "law", "hookean");
                if (law_name == "kvm") m.kind = law::Kvm;
                else if (law_name == "maxwell") m.kind = law::Maxwell;
                else if (law_name == "ogden") m.kind = law::Ogden;
                else m.kind = law::Hookean;
                m.E = num(one_ecm, "young_modulus", m.E);
                m.h = num(one_ecm, "membrane_thickness", m.h);
                m.nu = num(one_ecm, "poisson_ratio", m.nu);
                m.eta = num(one_ecm, "membrane_viscosity", m.eta);
                m.mu_O = num(one_ecm, "ogden_shear_modulus", m.mu_O);
                m.alpha = num(one_ecm, "ogden_alpha", m.alpha);
                m.prestretch = num(one_ecm, "prestretch", m.prestretch);
                m.areal_density = num(one_ecm, "areal_density", m.areal_density);
                m.B = num(one_ecm, "bending_modulus", m.B);
                m.B_mult = num(one_ecm, "bending_multiplier", m.B_mult);
                m.gamma = num(one_ecm, "surface_tension", m.gamma);
                m.adherence_strength = num(one_ecm, "adherence_strength", m.adherence_strength);
                m.adhesion_energy = num(one_ecm, "adhesion_energy", m.adhesion_energy);
                m.repulsion_strength = num(one_ecm, "repulsion_strength", m.repulsion_strength);
                m.bending_rest_flat = flag(one_ecm, "bending_rest_flat", m.bending_rest_flat);
                m.remodelling_time = num(one_ecm, "remodelling_time", m.remodelling_time);
                m.growth_viscosity = num(one_ecm, "growth_viscosity", m.growth_viscosity);
                m.growth_homeostatic = num(one_ecm, "growth_homeostatic", m.growth_homeostatic);
                m.growth_only = flag(one_ecm, "growth_only", m.growth_only);
                m.inflation_rate = num(one_ecm, "inflation_rate", m.inflation_rate);

                // The bending modulus is the thin plate value times the multiplier, unless the
                // multiplier is minus one, which means the deck gives the modulus itself
                if (m.B_mult >= 0.0) m.B = m.B_mult * ecm::plate_bending_modulus(m.E, m.h, m.nu);

                if (!(m.E > 0.0)) throw std::runtime_error("an ecm body needs young_modulus > 0");
                if (!(m.h > 0.0)) throw std::runtime_error("an ecm body needs membrane_thickness > 0");
                if (!(m.nu > -1.0 && m.nu < 0.5)) throw std::runtime_error("an ecm body needs poisson_ratio in (-1, 0.5)");
                if (m.remodelling_time < 0.0) throw std::runtime_error("remodelling_time must be >= 0");
                if (m.growth_viscosity < 0.0) throw std::runtime_error("growth_viscosity must be >= 0");
                if (m.kind != law::Hookean && m.kind != law::Ogden && !(m.eta > 0.0))
                    throw std::runtime_error("the kelvin-voigt and maxwell laws need membrane_viscosity > 0");

                p.ecm_bodies.push_back(m);
            }

            if (p.cell_types.empty()) throw std::runtime_error("the parameter file declares no cell type");
            return p;
        }
    }
}

#endif
