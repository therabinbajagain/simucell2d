#ifndef SIMUCELL2D_WRITERS_HPP
#define SIMUCELL2D_WRITERS_HPP

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include "../mesh/body.hpp"

/*
    Output. Every sample writes one legacy VTK file holding all the outlines as line
    segments, with the side label and the body number on each segment, and a series file
    that ParaView opens as one animation. Two CSV files follow the run: one line per
    sample for the whole system, and one line per body per sample.
*/

namespace sc2d
{
    namespace io
    {
        inline void write_vtk(const std::string &path, const std::vector<std::shared_ptr<body>> &bodies)
        {
            std::ofstream f(path);
            f << std::setprecision(9);
            size_t nn = 0, ne = 0;
            for (const auto &b : bodies) { nn += b->n(); ne += b->n(); }

            f << "# vtk DataFile Version 3.0\nsimucell2d outlines\nASCII\nDATASET POLYDATA\n";
            f << "POINTS " << nn << " double\n";
            for (const auto &b : bodies) for (const node &nd : b->nodes) f << nd.pos.x << " " << nd.pos.y << " 0\n";

            f << "LINES " << ne << " " << 3 * ne << "\n";
            size_t base = 0;
            for (const auto &b : bodies)
            {
                for (size_t i = 0; i < b->n(); ++i) f << "2 " << base + i << " " << base + b->next(i) << "\n";
                base += b->n();
            }

            f << "CELL_DATA " << ne << "\n";
            f << "SCALARS edge_type int 1\nLOOKUP_TABLE default\n";
            for (const auto &b : bodies)
                for (size_t i = 0; i < b->n(); ++i)
                    f << (b->ctype != nullptr ? b->ctype->type_of(b->edge_type[i]).global_id : 3) << "\n";
            f << "SCALARS body_id int 1\nLOOKUP_TABLE default\n";
            for (const auto &b : bodies) for (size_t i = 0; i < b->n(); ++i) f << b->id << "\n";
            f << "SCALARS body_kind int 1\nLOOKUP_TABLE default\n";
            for (const auto &b : bodies) for (size_t i = 0; i < b->n(); ++i) f << b->kind << "\n";
            f << "SCALARS stretch double 1\nLOOKUP_TABLE default\n";
            for (const auto &b : bodies)
                for (size_t i = 0; i < b->n(); ++i)
                    f << ((b->material != nullptr && b->rest_length[i] > 0.0) ? b->edge_length(i) / b->rest_length[i] : 1.0) << "\n";

            f << "POINT_DATA " << nn << "\n";
            f << "VECTORS force double\n";
            for (const auto &b : bodies) for (const node &nd : b->nodes) f << nd.force.x << " " << nd.force.y << " 0\n";
        }

        // ParaView reads this file as the ordered list of the samples
        inline void write_series(const std::string &folder, const std::vector<std::pair<int, double>> &samples)
        {
            std::ofstream f(folder + "/outlines.vtk.series");
            f << std::setprecision(9);
            f << "{\n  \"file-series-version\" : \"1.0\",\n  \"files\" : [\n";
            for (size_t i = 0; i < samples.size(); ++i)
                f << "    { \"name\" : \"result_" << samples[i].first << ".vtk\", \"time\" : " << samples[i].second << " }"
                  << (i + 1 < samples.size() ? ",\n" : "\n");
            f << "  ]\n}\n";
        }

        class statistics_writer
        {
        public:
            explicit statistics_writer(const std::string &folder)
                : system_(folder + "/simulation_statistics.csv"), per_body_(folder + "/body_statistics.csv")
            {
                system_ << "iteration,time,n_bodies,n_nodes,cell_area,lumen_area,lumen_perimeter,"
                           "lumen_shape_ratio,lumen_pressure,tension_energy,bending_energy,spring_energy,"
                           "pressure_energy,perimeter_energy,dissipated,max_contact_force,max_overlap,contact_length,"
                           "self_contact_energy,self_contact_penetration\n";
                per_body_ << "iteration,time,body_id,kind,n_nodes,area,target_area,perimeter,pressure,"
                             "tension_energy,bending_energy,spring_energy\n";
                system_ << std::setprecision(9);
                per_body_ << std::setprecision(9);
            }

            void write(const int iteration, const double time, const std::vector<std::shared_ptr<body>> &bodies,
                       const double max_force, const double max_overlap, const double contact_length)
            {
                double cell_area = 0.0, lumen_area = 0.0, lumen_per = 0.0, lumen_p = 0.0;
                double te = 0.0, be = 0.0, se = 0.0, pe = 0.0, le = 0.0, diss = 0.0, sce = 0.0, scp = 0.0;
                size_t nn = 0;
                for (const auto &b : bodies)
                {
                    nn += b->n();
                    te += b->tension_energy; be += b->bending_energy; se += b->spring_energy;
                    pe += b->pressure_energy; le += b->perimeter_energy; diss += b->dissipated;
                    sce += b->self_contact_energy;
                    scp = std::max(scp, b->self_contact_max_penetration);
                    if (b->kind == EPITHELIAL) cell_area += b->area;
                    if (b->kind == LUMEN) { lumen_area = b->area; lumen_per = b->perimeter; lumen_p = b->pressure; }
                    per_body_ << iteration << "," << time << "," << b->id << "," << b->kind << "," << b->n() << ","
                              << b->area << "," << b->target_area << "," << b->perimeter << "," << b->pressure << ","
                              << b->tension_energy << "," << b->bending_energy << "," << b->spring_energy << "\n";
                }
                const double shape = (lumen_area > 0.0) ? lumen_per * lumen_per / (4.0 * M_PI * lumen_area) : 0.0;
                system_ << iteration << "," << time << "," << bodies.size() << "," << nn << "," << cell_area << ","
                        << lumen_area << "," << lumen_per << "," << shape << "," << lumen_p << "," << te << "," << be
                        << "," << se << "," << pe << "," << le << "," << diss << "," << max_force << "," << max_overlap
                        << "," << contact_length << "," << sce << "," << scp << "\n";
                system_.flush();
                per_body_.flush();
            }

        private:
            std::ofstream system_, per_body_;
        };
    }
}

#endif
