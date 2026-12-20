#ifndef SIMUCELL2D_PARAMETERS_HPP
#define SIMUCELL2D_PARAMETERS_HPP

#include <limits>
#include <string>
#include <vector>

/*
    Deck parameters. The tag names are the ones used by the 3D deck, so a ratio chosen
    there can be read here without renaming anything.

    Units. The model is a plane section of unit depth, so every energy is per metre of
    depth and every force is a force per metre of depth.
        bulk_modulus           K        Pa
        surface_tension        gamma    N/m      (line tension of one edge)
        bending_modulus        kappa    J        (a bending stiffness per unit depth)
        area_elasticity_modulus K_L     J        (spring on the cell perimeter)
        repulsion_strength     k_r      N/m^3
        adherence_strength     k_a      N/m^3
        damping_coefficient    zeta     N s/m^2
        mass_density           rho      kg/m^3
*/

namespace sc2d
{
    constexpr double INF = std::numeric_limits<double>::infinity();

    // Global identifiers of the body kinds, as in the 3D code
    enum body_kind { EPITHELIAL = 0, ECM_BODY = 1, LUMEN = 2, STATIC_BODY = 3 };

    // One side of a cell. The deck calls these face types, in the plane they are edges.
    struct edge_type_parameters
    {
        std::string name = "apical";
        int global_id = 0;            // 0 apical, 1 lateral, 2 basal, 3 ecm, 4 lumen, 6 static
        double surface_tension = 0.0; // line tension [N/m]
        double coupled_adhesion_energy = 0.0; // tension taken off a coupled side [N/m]
        double adhesion_energy = 0.0;         // contact model 3: energy released per unit length of contact [N/m]
        double bending_modulus = 0.0; // [J]
        double adherence_strength = 0.0;
        double repulsion_strength = 0.0;
    };

    struct cell_type_parameters
    {
        std::string name = "epithelial";
        int kind = EPITHELIAL;
        double mass_density = 1.0e3;
        double bulk_modulus = 2.5e3;
        double max_inner_pressure = INF;
        double initial_pressure = 0.0;
        double avg_growth_rate = 0.0;           // rate of change of the target area [m^2/s]
        double target_isoperimetric_ratio = 0.0; // L^2 / A; a circle is 4 pi. 0 keeps the perimeter of the input outline
        double area_elasticity_modulus = 0.0;    // spring on the perimeter [J]
        double min_vol = 1.0e-18;                // smallest allowed target area [m^2]
        double self_repulsion_strength = 0.0;    // self contact of the outline [N/m^3], 0 = off
        double self_contact_cutoff = 0.0;        // distance at which self contact starts to push [m]
        double avg_division_volume = INF;        // area at which a cell divides [m^2], inf = never
        double std_division_volume = 0.0;        // spread of that area [m^2]
        double bending_max_angle = 180.0;        // turn angles above this get no bending force [deg]
        std::vector<edge_type_parameters> edge_types;

        const edge_type_parameters &type_of(const int local_id) const
        {
            return edge_types[local_id < static_cast<int>(edge_types.size()) ? local_id : 0];
        }
    };

    // What an ECM line is made of. Same names as the 3D ecm::material.
    enum class law { Hookean, Kvm, Maxwell, Ogden };

    struct ecm_material
    {
        law kind = law::Hookean;
        double E = 0.0;              // Young's modulus [Pa]
        double h = 0.0;              // thickness of the sheet [m]
        double nu = 1.0 / 3.0;       // Poisson ratio [-]
        double eta = 0.0;            // viscosity [Pa s]
        double mu_O = 0.0;           // Ogden shear modulus [Pa], 0 takes it from E and nu
        double alpha = 2.0;          // Ogden exponent [-]
        double prestretch = 1.0;     // outline length over rest length [-]
        double areal_density = 2.0e-4; // mass per unit area of matrix [kg/m^2]
        double B = 0.0;              // bending modulus used [J], resolved from B_mult when that is set
        double B_mult = 1.0;         // multiplier on the thin plate value
        double gamma = 0.0;          // line tension [N/m]
        double adhesion_energy = 0.0; // contact model 3: energy per unit length of contact with a cell [N/m]
        double remodelling_time = 0.0;   // turnover time of the rest length [s], 0 = no remodelling
        double growth_viscosity = 0.0;   // growth viscosity [Pa s], 0 = no growth
        double growth_homeostatic = 0.0; // stress the matrix grows towards [Pa]
        bool growth_only = true;         // true = the matrix grows but never shrinks
        double inflation_rate = 0.0;     // test load: pressure inside a matrix ring, rising at this rate [Pa/s]
        double adherence_strength = 0.0;
        double repulsion_strength = 0.0;
        bool bending_rest_flat = false;
    };

    struct global_simulation_parameters
    {
        std::string input_outline_file_path;
        std::string output_folder_path = "../simulation_results/run";
        std::string initial_geometry;   // built in generator, used when no outline file is given
        int geometry_n_cells = 12;
        double geometry_lumen_radius = 5.0e-6;
        double geometry_slit_half_length = 1.0e-5; // half length of the straight part of a slit lumen [m]
        double geometry_seed_amplitude = 0.0; // lumen geometry: relative size of a starting ripple, 0 = a circle
        int geometry_seed_mode = 2;           // number of lobes of that ripple
        double geometry_cell_height = 5.0e-6;
        double geometry_ecm_gap = 1.0e-6;
        bool geometry_with_lumen = true;
        bool geometry_with_ecm = false;

        double time_step = 1.0e-8;
        double simulation_duration = 1.0e-3;
        double sampling_period = 1.0e-5;
        double damping_coefficient = 2.0e-9;
        double min_edge_length = 2.0e-7;
        double contact_cutoff_adhesion = 5.0e-7;
        double contact_cutoff_repulsion = 5.0e-7;

        int dynamic_model_index = 0;   // 0 inertia with damping, 1 overdamped
        int contact_model_index = 0;   // 0 node against edge through springs, 2 edge to edge coupling, 3 adhesion energy
        double adhesion_range = 0.0;   // contact model 3: half width of the adhesion well [m], 0 = the adhesion cutoff
        double coupling_cutoff = 0.0;  // distance at which two edges couple [m], 0 = the repulsion cutoff
        bool enable_division = false;  // cells divide once they pass their division area
        bool enable_fusion = false;    // two cells of the same type fuse where they touch
        double fusion_distance = 0.0;  // distance below which two outlines fuse [m], 0 = off
        int topology_period = 100;     // iterations between two checks for division and fusion
        bool fixed_edge_types = false; // true keeps the types read from the input file
        bool free_faces_basal = false; // sides touching nothing are basal instead of apical
        bool enable_remeshing = true;
        int statistics_period = 50;    // iterations between two lines of the statistics file

        std::vector<cell_type_parameters> cell_types;
        std::vector<ecm_material> ecm_bodies;

        const cell_type_parameters *type_named(const std::string &n) const
        {
            for (const auto &t : cell_types) if (t.name == n) return &t;
            return nullptr;
        }
    };
}

#endif
