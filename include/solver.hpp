#ifndef SIMUCELL2D_SOLVER_HPP
#define SIMUCELL2D_SOLVER_HPP

#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "contact/contact_spring.hpp"
#include "io/outline_builder.hpp"
#include "io/writers.hpp"
#include "mesh/body.hpp"
#include "parameters.hpp"

namespace sc2d
{
    class solver
    {
    public:
        explicit solver(const global_simulation_parameters &p)
            : p_(p),
              contact_(p.contact_cutoff_adhesion, p.contact_cutoff_repulsion, p.fixed_edge_types, p.free_faces_basal)
        {
            bodies_ = outline::build(p_);
            std::filesystem::create_directories(p_.output_folder_path);
            stats_ = std::make_unique<io::statistics_writer>(p_.output_folder_path);
            l_min_ = p_.min_edge_length;
            l_max_ = 3.0 * p_.min_edge_length;

            for (auto &b : bodies_)
                if (b->ctype != nullptr && b->ctype->initial_pressure != 0.0 && b->ctype->bulk_modulus > 0.0)
                    b->target_area = b->area * std::exp(b->ctype->initial_pressure / b->ctype->bulk_modulus);
        }

        void run()
        {
            print_setup();
            write_sample();
            while (time_ < p_.simulation_duration)
            {
                step();
                if (time_ >= next_sample_) { write_sample(); next_sample_ += p_.sampling_period; }
                if (iteration_ % p_.statistics_period == 0) write_statistics();
                if (iteration_ % 2000 == 0) print_progress();
                ++iteration_;
            }
            write_sample();
            write_statistics();
            io::write_series(p_.output_folder_path, samples_);
            std::cout << "Progression 100%, iteration: " << iteration_ << ", file number " << file_number_
                      << ", nb cells " << bodies_.size() << ", time step size " << p_.time_step << std::endl;
        }

    private:
        global_simulation_parameters p_;
        std::vector<std::shared_ptr<body>> bodies_;
        contact_spring contact_;
        std::unique_ptr<io::statistics_writer> stats_;
        std::vector<std::pair<int, double>> samples_;
        double time_ = 0.0, next_sample_ = 0.0, l_min_ = 0.0, l_max_ = 0.0;
        int iteration_ = 0, file_number_ = 0;

        void step()
        {
            if (p_.enable_remeshing)
                for (auto &b : bodies_) if (!b->is_static()) b->remesh(l_min_, l_max_);

            // Every side goes back to its default label, the contacts then set the rest
            if (!p_.fixed_edge_types)
            {
                const int free_type = p_.free_faces_basal ? 2 : 0;
                for (auto &b : bodies_)
                    if (b->kind == EPITHELIAL && b->ctype != nullptr && free_type < static_cast<int>(b->ctype->edge_types.size()))
                        b->edge_type.assign(b->n(), free_type);
            }

            for (auto &b : bodies_) b->reset_forces();

            contact_.run(bodies_);

            for (auto &b : bodies_)
            {
                b->update_geometry();
                b->update_target_area(p_.time_step);
                b->update_pressure();
                b->apply_pressure();
                b->apply_tension_and_perimeter_elasticity();
                b->apply_bending();
                b->apply_edge_laws(p_.time_step);
            }

            integrate();
            time_ += p_.time_step;
        }

        void integrate()
        {
            const double dt = p_.time_step, zeta = p_.damping_coefficient;
            for (auto &b : bodies_)
            {
                if (b->is_static()) continue;
                for (node &nd : b->nodes)
                {
                    if (!nd.force.is_finite()) throw std::runtime_error("the force on a node is not finite, the simulation is unstable");
                    if (p_.dynamic_model_index == 1)
                    {
                        nd.vel = nd.force / zeta;
                        nd.pos += nd.vel * dt;
                    }
                    else
                    {
                        if (nd.mass <= 0.0) continue;
                        nd.momentum += (nd.force - nd.momentum * (zeta / nd.mass)) * dt;
                        nd.vel = nd.momentum / nd.mass;
                        nd.pos += nd.vel * dt;
                    }
                    if (!nd.pos.is_finite()) throw std::runtime_error("a node left the domain, the simulation is unstable");
                }
                b->update_masses();
            }
        }

        void write_sample()
        {
            const std::string path = p_.output_folder_path + "/result_" + std::to_string(file_number_) + ".vtk";
            io::write_vtk(path, bodies_);
            samples_.emplace_back(file_number_, time_);
            io::write_series(p_.output_folder_path, samples_);
            ++file_number_;
        }

        void write_statistics()
        {
            stats_->write(iteration_, time_, bodies_, contact_.max_force, contact_.max_overlap, contact_.contact_length);
        }

        void print_setup() const
        {
            std::cout << "This solver runs a simulation of a tissue section in the plane." << std::endl;
            size_t nn = 0;
            for (const auto &b : bodies_) nn += b->n();
            std::cout << "bodies " << bodies_.size() << ", nodes " << nn
                      << ", edge length between " << l_min_ << " and " << l_max_ << " m" << std::endl;
        }

        void print_progress() const
        {
            const int pct = static_cast<int>(100.0 * time_ / p_.simulation_duration);
            std::cout << "Progression " << pct << "%, iteration: " << iteration_ << ", file number " << file_number_
                      << ", nb cells " << bodies_.size() << ", time step size " << p_.time_step << std::endl;
        }
    };
}

#endif
