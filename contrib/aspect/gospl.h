// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2025-2026 by the ASPECT authors.
// SPDX-FileCopyrightText: Copyright (C) 2026 by the goSPL authors.
//
// goSPL mesh-deformation plugin for ASPECT, derived from ASPECT's `landlab`
// plugin (source/mesh_deformation/landlab.cc at ASPECT 4f97e0375d): the same
// ParallelUnstructuredInterface coupling and Python module API, run by goSPL
// on any number of ASPECT's ranks. Compiled as a shared library against an
// ASPECT built with ASPECT_WITH_PYTHON=ON (see README.md), loaded with
// `set Additional shared libraries = <path>/libgospl.so`.
//
// ------------------------------------------------------


#ifndef _gospl_aspect_plugin_h
#define _gospl_aspect_plugin_h

#include <aspect/mesh_deformation/interface.h>
#include <aspect/mesh_deformation/parallel_unstructured_interface.h>
#include <aspect/simulator_access.h>

#include <aspect/python_helper.h>

namespace aspect
{
  namespace MeshDeformation
  {
    /**
     * A plugin based on the ParallelUnstructuredInterface that loads the
     * Python module of the goSPL coupling (`from gospl.coupling.aspect
     * import *` in a two-line script, see goSPL's documentation) and runs
     * goSPL on the first `MPI ranks for goSPL` ranks of the run. The module
     * implements the same functions as for ASPECT's `landlab` plugin
     * (initialize, set_mesh_information, get_grid_x/y/z,
     * get_initial_topography, update_until, checkpoint_model_grid,
     * load_model_grid, finalize), and start_after_restart, called instead
     * of load_model_grid when a checkpoint holds no goSPL state.
     *
     * @ingroup MeshDeformation
     */
    template <int dim>
    class GoSPL : public ParallelUnstructuredInterface<dim>
    {
      public:
        /**
         * Destructor: call the Python module's finalize() function, if it
         * has one, while MPI is still running (the module may hold objects
         * that are collective on its communicator, e.g. PETSc objects), then
         * release the module and free the communicator.
         */
        ~GoSPL() override;

        /**
         * Initialize function, this creates the Python interpreter and
         * and loads the goSPL Python module.
         */
        void initialize() override;

        /**
         * Update function. This sets the evaluation points and creates the
         * communication data structures.
         */
        void update() override;

        /**
         * goSPL moves the surface with ASPECT's velocity over a whole time
         * step (an explicit free surface): ask ASPECT to apply its free-surface
         * stabilization on this boundary (Kaus et al. 2010, `Free surface
         * stabilization theta`), as the FastScape plugin does. Without it a
         * time step longer than the relaxation time of the topography makes
         * the surface oscillate (the "drunken sailor" instability).
         */
        bool needs_surface_stabilization () const override;

        /**
         * Provide values for compositional fields at the boundary.
         */
        virtual
        double boundary_composition (const types::boundary_id boundary_indicator,
                                     const Point<dim> &position,
                                     const unsigned int compositional_field) const override;

        /**
         * Call into the goSPL Python module to compute the updated velocities
         * at the evaluation points.
         */
        virtual
        std::vector<Tensor<1,dim>>
        compute_updated_velocities_at_points (const std::vector<std::vector<double>> &current_solution_at_points) const override;

        /**
         * Evaluate additional derived quantities to send to goSPL.
         */
        void
        evaluate_derived_quantities_at_points (std::vector<std::vector<double>> &variable_data,
                                               std::vector<std::string> &variable_names) const;

        /**
         * Compute the initial deformation by querying the goSPL Python module for the
         * initial topography at the evaluation points, interpolating to support points, and
         * creating corresponding constraints.
         */
        void
        compute_initial_deformation_as_constraints(const Mapping<dim> &mapping,
                                                   const DoFHandler<dim> &mesh_deformation_dof_handler,
                                                   const types::boundary_id boundary_indicator,
                                                   AffineConstraints<double> &constraints) const override;

        /**
         * Save the goSPL state so it can later be restored during restart.
         */
        void
        save (std::map<std::string, std::string> &status_strings) const override;

        /**
         * Restore the goSPL state from a previous checkpoint, or, if the
         * checkpoint was written by a run without goSPL, start goSPL from its
         * input at the restart time (start_after_restart).
         */
        void
        load (const std::map<std::string, std::string> &status_strings) override;

        /**
         * Declare parameters.
         */
        static
        void declare_parameters (ParameterHandler &prm);

        /**
         * Parse parameters.
         */
        void parse_parameters (ParameterHandler &prm) override;

#ifdef ASPECT_WITH_PYTHON
      private:
        /**
         * The number of MPI ranks participating in the goSPL simulation:
         * the first ranks of the run (at most all of them).
         */
        unsigned int n_gospl_ranks = 1;

        /**
         * The MPI communicator for the goSPL simulation.
         */
        MPI_Comm gospl_communicator = MPI_COMM_NULL;

        /**
         * Whether this rank is one of the ranks that runs the goSPL simulation.
         */
        bool this_rank_runs_gospl = false;

        /**
         * The path to the goSPL Python module.
         */
        std::string script_path;

        /**
         * The name of the goSPL Python module without the .py extension.
         */
        std::string script_module_name;

        /**
         * Whether the ASPECT geometry is spherical.
         */
        bool is_spherical;

        /**
         * This variable is read from the parameter file through a parameter called 'List of additional ASPECT quantities'.
         */
        std::vector<std::string> additional_named_quantities;

        /**
         * The Python module object.
         */
        PyObject *pModule = nullptr;
#endif
    };
  }
}

#endif
