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


// numpy's C API is initialised per shared object: this plugin has its own
// API table (not ASPECT's ASPECT_ARRAY_API) and imports it in initialize().
#define PY_ARRAY_UNIQUE_SYMBOL GOSPL_ARRAY_API
#define ASPECT_NUMPY_DEFINE_API

#include "gospl.h"
#include <deal.II/base/exceptions.h>
#include <deal.II/base/patterns.h>
#if DEAL_II_VERSION_GTE(9,8,0)
#include <deal.II/numerics/data_out_points.h>
#endif

#include <aspect/gravity_model/interface.h>
#include <aspect/geometry_model/interface.h>
#include <deal.II/base/array_view.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/base/mpi.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/fe/fe_values.h>

#include <fstream>
#include <numeric>

#include <cfenv>

#include <aspect/python_helper.h>

using namespace dealii;
namespace aspect
{
  namespace MeshDeformation
  {
    namespace
    {
      // goSPL, numpy and PETSc compute divisions by zero and invalid
      // operations on purpose and mask them, so a floating-point trap kills
      // the run. A debug ASPECT turns the traps on (main.cc, DEBUG and
      // ASPECT_USE_FP_EXCEPTIONS); an optimized one leaves them off. The code
      // taken from the landlab plugin turned them off for the import and then
      // ON unconditionally, which enabled them in an optimized ASPECT too:
      // SIGFPE in goSPL's first call on Gadi (December 2026). Every call into
      // Python now runs with the traps off, and the state ASPECT had is
      // restored afterwards, with the flags Python raised cleared.
#ifdef ASPECT_USE_FP_EXCEPTIONS
      class FloatingPointTrapsOff
      {
        public:
          FloatingPointTrapsOff ()
            : enabled (fegetexcept())
          {
            fedisableexcept(FE_ALL_EXCEPT);
          }

          ~FloatingPointTrapsOff ()
          {
            std::feclearexcept(FE_ALL_EXCEPT);
            feenableexcept(enabled);
          }

        private:
          const int enabled;
      };
#else
      class FloatingPointTrapsOff
      {
        public:
          FloatingPointTrapsOff () {}
      };
#endif

#ifdef ASPECT_WITH_PYTHON
      // PythonHelper::call_python_function with the traps off
      PyObject *call_gospl (PyObject *module, const char *name, PyObject *args)
      {
        FloatingPointTrapsOff traps_off;
        return PythonHelper::call_python_function(module, name, args);
      }
#endif
    }

    template <int dim>
    GoSPL<dim>::~GoSPL ()
    {
#ifdef ASPECT_WITH_PYTHON
      // Called when the Simulator is destroyed, before MPI is finalized and
      // before the Python interpreter is (main.cc finalizes Python after MPI),
      // so the module can still release objects collective on its
      // communicator. A destructor must not throw: report Python errors only.
      if (this_rank_runs_gospl && pModule != nullptr)
        {
          if (PyObject_HasAttrString(pModule, "finalize"))
            {
              FloatingPointTrapsOff traps_off;
              PyObject *pValue = PyObject_CallMethod(pModule, "finalize", nullptr);
              if (pValue == nullptr)
                PyErr_Print();
              else
                Py_DECREF(pValue);
            }
          Py_DECREF(pModule);
          pModule = nullptr;

          // Finalize PETSc now, on goSPL's ranks, while MPI still runs:
          // ASPECT finalizes MPI before Python, and petsc4py's exit handler
          // would otherwise finalize PETSc after it ("Attempting to use an
          // MPI routine ... after finalizing MPICH", exit status 1 on Gadi).
          // Only when this plugin initialised PETSc (on goSPL's communicator,
          // see initialize()): when deal.II did, on MPI_COMM_WORLD, deal.II
          // finalizes it before MPI, on every rank.
          {
            FloatingPointTrapsOff traps_off;
            if (PyRun_SimpleString("try:\n"
                                   "    from mpi4py import MPI as _M\n"
                                   "    from petsc4py import PETSc as _P\n"
                                   "    if (_P.Sys.isInitialized() and not _P.Sys.isFinalized()\n"
                                   "            and _M.Comm.Compare(_P.COMM_WORLD.tompi4py(), _M.COMM_WORLD) != _M.IDENT):\n"
                                   "        _P._finalize()\n"
                                   "except Exception as _e:\n"
                                   "    print('goSPL plugin: PETSc finalize failed:', _e)\n") != 0)
              PyErr_Print();
          }
        }
      if (gospl_communicator != MPI_COMM_NULL)
        MPI_Comm_free(&gospl_communicator);
#endif
    }



    template <int dim>
    void
    GoSPL<dim>::initialize ()
    {
#ifdef ASPECT_WITH_PYTHON
      // Determine whether we are in a spherical geometry or not, which affects how we interpret the coordinates of the evaluation points.
      if (this->get_geometry_model().natural_coordinate_system() == Utilities::Coordinates::CoordinateSystem::spherical)
        is_spherical = true;
      else if (this->get_geometry_model().natural_coordinate_system() == Utilities::Coordinates::CoordinateSystem::cartesian)
        is_spherical = false;
      else
        AssertThrow(false, ExcMessage("The goSPL mesh deformation plugin only supports Cartesian and spherical geometries."));

      // ASPECT's matrix-free GMG Stokes solver applies the free-surface
      // stabilization only to the boundaries of its `free surface` plugin
      // (MeshDeformationHandler::get_free_surface_boundary_indicators), not to
      // those asking for it through needs_surface_stabilization(), which the
      // matrix-based solver uses. Without it, steps longer than the relaxation
      // time of the topography make the surface oscillate (shell_3d on Gadi,
      // December 2026: tens of km from step to step).
      if (this->get_parameters().stokes_solver_type == Parameters<dim>::StokesSolverType::block_gmg
          || this->get_parameters().stokes_solver_type == Parameters<dim>::StokesSolverType::default_solver)
        this->get_pcout() << "\n   goSPL plugin: WARNING: with the geometric multigrid Stokes solver (the "
                          << "default when supported), ASPECT does not stabilize the surface goSPL moves. "
                          << "Use 'set Stokes solver type = block AMG' (subsection Solver parameters / "
                          << "Stokes solver parameters), or keep 'Maximum time step' below the relaxation "
                          << "time of the topography.\n" << std::endl;

      const unsigned int rank = Utilities::MPI::this_mpi_process(this->get_mpi_communicator());
      const unsigned int n_ranks = Utilities::MPI::n_mpi_processes(this->get_mpi_communicator());
      AssertThrow(n_gospl_ranks <= n_ranks,
                  ExcMessage("'MPI ranks for goSPL' (" + std::to_string(n_gospl_ranks)
                             + ") is larger than the number of MPI ranks of this run ("
                             + std::to_string(n_ranks) + ")."));

      this_rank_runs_gospl = (rank < n_gospl_ranks);
      const int color = this_rank_runs_gospl?1:0;
      const int ierr = MPI_Comm_split(this->get_mpi_communicator(), color, rank, &gospl_communicator);
      AssertThrow(ierr == MPI_SUCCESS, ExcMessage("Failed to split MPI communicator for goSPL simulation"));

      if (this_rank_runs_gospl)
        {
          // numpy's C API for this shared object (see the top of this file)
          if (_import_array() < 0)
            {
              PyErr_Print();
              AssertThrow(false, ExcMessage("The goSPL plugin could not import numpy's C API."));
            }

          // Append the script's folder (env packages, venv site-packages and
          // PYTHONPATH come first, so `import gospl` finds the installed goSPL):
          PyRun_SimpleString("import sys");
          PyRun_SimpleString("sys.path.append(\".\")");
          PyRun_SimpleString(("sys.path.append(\"" + script_path + "\")").c_str());

          // Initialise PETSc on goSPL's ranks only, BEFORE the script imports
          // goSPL. Importing `gospl` calls petsc4py.init(), which otherwise
          // initialises PETSc on MPI_COMM_WORLD: a collective call that only
          // the goSPL ranks make, so the run hangs at the import whenever
          // ASPECT has more ranks than goSPL (deal.II built without PETSc).
          // With PETSc initialised here on the sub-communicator, goSPL's call
          // is a no-op and the sub-communicator is its world. When deal.II
          // already initialised PETSc on all ranks, this does nothing and
          // `initialize()` below sets goSPL's communicator (gospl.set_comm).
          {
            const std::string petsc_init =
              "import sys\n"
              "if not getattr(sys, 'argv', None):\n"
              "    sys.argv = ['aspect']\n"
              "from mpi4py import MPI\n"
              "import petsc4py\n"
              "petsc4py.init(sys.argv[:1], comm=MPI.Comm.f2py("
              + std::to_string(MPI_Comm_c2f(gospl_communicator)) + "))\n";
            int petsc_ok;
            {
              FloatingPointTrapsOff traps_off;
              petsc_ok = PyRun_SimpleString(petsc_init.c_str());
            }
            AssertThrow(petsc_ok == 0,
                        ExcMessage("The goSPL plugin could not initialise petsc4py on goSPL's ranks "
                                   "(are mpi4py and petsc4py installed in the Python environment?)."));
          }

          // once, not once per goSPL rank
          if (rank == 0)
            std::cout << "importing '" << script_module_name << "' ..." << std::endl;
          {
            FloatingPointTrapsOff traps_off;   // as for every call into Python
            pModule = PyImport_ImportModule(script_module_name.c_str());
            if (PyErr_Occurred())
              PyErr_Print();
          }
          AssertThrow(pModule, ExcMessage("Failed to load Python module"));

          // Copy the script to the output directory for reproducibility. Only do this on a single rank
          // to avoid having multiple ranks trying to write the same file.
          if (rank == 0)
            {
              const std::string module_filename = (script_path.empty() ? "" : script_path + "/") + script_module_name + ".py";
              std::ifstream python_source(module_filename, std::ios::binary);

              const std::string copied_module_filename = this->get_output_directory() + "original_" + script_module_name + ".py";
              std::ofstream python_copy(copied_module_filename, std::ios::binary);
              AssertThrow(python_copy,
                          ExcMessage("Failed to open destination file for writing: " + copied_module_filename));

              python_copy << python_source.rdbuf();
            }

          // Call Python initialize() function with communicator handle
          PyObject *pArgs;
          if (n_gospl_ranks == 1)
            pArgs = PyTuple_Pack(1, Py_None);
          else
            pArgs = PyTuple_Pack(1, PyLong_FromLong(MPI_Comm_c2f(gospl_communicator)));
          PyObject *pValue = call_gospl(pModule, "initialize", pArgs);

          Py_DECREF(pArgs);
          Py_DECREF(pValue);
        }
#else
      AssertThrow(false, ExcMessage("To use the 'gospl' mesh deformation plugin, ASPECT needs to be configured using ASPECT_WITH_PYTHON=ON."));
#endif
    }



    template <int dim>
    double
    GoSPL<dim>::
    boundary_composition (const types::boundary_id boundary_indicator,
                          const Point<dim> &/*position*/,
                          const unsigned int compositional_field) const
    {
#ifdef ASPECT_WITH_PYTHON
      if (boundary_indicator != this->get_geometry_model().translate_symbolic_boundary_name_to_id ("top"))
        return 0.0;

      if ( this->introspection().compositional_name_exists("sediment_age") &&
           compositional_field == this->introspection().compositional_index_for_name("sediment_age"))
        {
          return this->get_parameters().convert_to_years ? this->get_time()/year_in_seconds : this->get_time();
        }
      return 0.0;
#else
      (void) boundary_indicator;
      (void) compositional_field;
      return 0.0;
#endif
    }



    template <int dim>
    void
    GoSPL<dim>::update ()
    {
#ifdef ASPECT_WITH_PYTHON
      if (!this->remote_point_evaluator)
        {
          // ASPECT's surface nodes: the undeformed support points of the mesh
          // deformation on the deforming boundary, one per node (first
          // component), from every rank, in rank and DoF order. The gather
          // is collective over ASPECT's communicator, so every rank does it
          // before the branch on goSPL's ranks. goSPL evaluates ASPECT at
          // them with configure(exchange="aspect"), so that the nearest
          // evaluation point of each surface DoF (set_evaluation_points) is
          // its own node and not a neighbour of another lattice.
          std::vector<double> surface_nodes;
          // degree of the mesh deformation elements: their support points
          // are 1/degree of a cell apart (goSPL's smoothing="aspect" and
          // profile_spacing="aspect" recover ASPECT's vertex spacing)
          unsigned int surface_degree = 1;
          {
            const DoFHandler<dim> &mesh_dof_handler
              = this->get_mesh_deformation_handler().get_mesh_deformation_dof_handler();
            surface_degree = mesh_dof_handler.get_fe().degree;
            ComponentMask first_component(dim, false);
            first_component.set(0, true);
            const IndexSet boundary_dofs
              = DoFTools::extract_boundary_dofs(mesh_dof_handler, first_component,
                                                this->get_mesh_deformation_boundary_indicators());
            // the mapping of set_evaluation_points(): high order on curved meshes
            const MappingQ<dim> mapping(this->get_geometry_model().has_curved_elements() ? 4 : 1);
            const std::map<types::global_dof_index, Point<dim>> support_points
              = DoFTools::map_dofs_to_support_points(mapping, mesh_dof_handler, first_component);
            const IndexSet &owned = mesh_dof_handler.locally_owned_dofs();
            std::vector<double> mine;
            for (const auto &entry : support_points)
              if (owned.is_element(entry.first) && boundary_dofs.is_element(entry.first))
                for (unsigned int d=0; d<dim; ++d)
                  mine.push_back(entry.second[d]);
            const std::vector<std::vector<double>> all
              = Utilities::MPI::all_gather(this->get_mpi_communicator(), mine);
            for (const auto &part : all)
              surface_nodes.insert(surface_nodes.end(), part.begin(), part.end());
          }

          if (!this_rank_runs_gospl)
            {
              // This rank does not participate, so we don't own any evaluation points.
              // Enter/leave the same timer sections in the same order as the
              // participating-rank branch below.
              this->get_computing_timer().enter_subsection("goSPL: Create Grid");
              this->get_computing_timer().leave_subsection("goSPL: Create Grid");

              std::vector<Point<dim>> surface_points;
              this->set_evaluation_points(surface_points);
              return;
            }

          this->get_computing_timer().enter_subsection("goSPL: Create Grid");
          {
            // set_mesh_information: ASPECT's surface nodes (flat, `dimension`
            // values per node)
            PyObject *pInfo = PyDict_New();
            auto pNodes = PythonHelper::vector_to_numpy_object(surface_nodes);
            PyDict_SetItemString(pInfo, "surface points", pNodes.get());
            PyObject *pDim = PyLong_FromLong(dim);
            PyDict_SetItemString(pInfo, "dimension", pDim);
            Py_DECREF(pDim);
            PyObject *pDeg = PyLong_FromLong(surface_degree);
            PyDict_SetItemString(pInfo, "degree", pDeg);
            Py_DECREF(pDeg);
            PyObject *pArgs = PyTuple_Pack(1, pInfo);
            PyObject *pValue = call_gospl(pModule, "set_mesh_information", pArgs);
            Py_DECREF(pArgs);
            Py_DECREF(pInfo);
            Py_DECREF(pValue);
          }

          {
            // get grid:
            PyObject *pArgs = PyTuple_Pack(1, PyLong_FromLong(dim));
            PyObject *pgrid_x = call_gospl(pModule, "get_grid_x", pArgs);

            // Depending on the ASPECT model geometry and the dimension, we need to
            // include the y coordinates (3D Cartesian), and the z coordinates
            // (3D spherical) of the goSPL grid.
            PyObject *pgrid_y = nullptr;
            PyObject *pgrid_z = nullptr;
            if (dim == 3)
              pgrid_y = call_gospl(pModule, "get_grid_y", pArgs);
            if (dim == 3 && is_spherical)
              pgrid_z = call_gospl(pModule, "get_grid_z", pArgs);
            Py_DECREF(pArgs);
            this->get_computing_timer().leave_subsection("goSPL: Create Grid");

            // Create a C++ view of the numpy arrays
            const ArrayView<double> data_x = PythonHelper::numpy_to_array_view(pgrid_x);
            const ArrayView<double> data_y = (dim == 3)
                                             ? PythonHelper::numpy_to_array_view(pgrid_y)
                                             : ArrayView<double>(nullptr, 0);
            const ArrayView<double> data_z = (dim == 3 && is_spherical)
                                             ? PythonHelper::numpy_to_array_view(pgrid_z)
                                             : ArrayView<double>(nullptr, 0);

            if (dim == 3)
              AssertThrow(data_x.size() == data_y.size(), ExcMessage("get_grid_x and get_grid_y returned different sizes"));
            if (dim == 3 && is_spherical)
              AssertThrow(data_x.size() == data_z.size(), ExcMessage("get_grid_x and get_grid_z returned different sizes"));

            // Loop over the ArrayViews and store them in a vector of Points. These
            // are the 'evaluation points'.
            std::vector<Point<dim>> surface_points(data_x.size());
            for (size_t i = 0; i < data_x.size(); i++)
              {
                // If the geometry is spherical, goSPL's spherical mesh returns the x,y,z coordinates of the surface points
                // in the same Cartesian coordinate system as ASPECT.
                // TODO: Support 2D spherical annulus
                if (is_spherical)
                  {
                    if (dim == 3)
                      surface_points[i] = Point<dim>(data_x[i], data_y[i], data_z[i]);
                    if (dim == 2)
                      AssertThrow(false, ExcMessage("Spherical coordinates in 2D is not yet implemented"));

                  }
                else
                  {
                    const double surface_coordinate = this->get_geometry_model().representative_point(0.0)[dim-1];
                    if (dim == 3)
                      surface_points[i] = Point<dim>(data_x[i], data_y[i], surface_coordinate);
                    if (dim == 2)
                      surface_points[i] = Point<dim>(data_x[i], surface_coordinate);
                  }
              }

            // Clean up Python objects
            Py_DECREF(pgrid_x);
            if (pgrid_y)
              Py_DECREF(pgrid_y);
            if (pgrid_z)
              Py_DECREF(pgrid_z);

            this->set_evaluation_points(surface_points);
          }
        }
#endif
    }



    template <int dim>
    std::vector<Tensor<1,dim>>
    GoSPL<dim>::compute_updated_velocities_at_points (const std::vector<std::vector<double>> &current_solution_at_points) const
    {
#ifdef ASPECT_WITH_PYTHON
      Assert(current_solution_at_points.size() == this->evaluation_points.size(), ExcInternalError());

      // Initialize the vector that will compute the velocities in ASPECT from the information
      // sent from goSPL.
      std::vector<Tensor<1,dim>> velocities(current_solution_at_points.size(), Tensor<1,dim>());

      // Additional derived quantities (e.g. the strain rate) at the evaluation
      // points. The point evaluation is collective over ASPECT's communicator,
      // so every rank takes part, including the ranks that do not run goSPL
      // (they own no evaluation point).
      std::vector<std::vector<double>> derived_data;
      std::vector<std::string> derived_names;
      evaluate_derived_quantities_at_points(derived_data, derived_names);

      if (this_rank_runs_gospl)
        {
          // Build a dictionary with solution values for each variable to pass to Python.
          // This is the x and y velocity in 2D, and the z velocity in 3D, as well as the
          // pressure, temperature, and compositional fields.

          // Create dictionary to hold variable names and their corresponding data
          PyObject *pDict_solution  = PyDict_New();
          PyObject *pDict_auxiliary = PyDict_New();

          // Add velocities
          std::vector<std::string> variable_names = {"x velocity", "y velocity"};
          if (dim == 3)
            variable_names.push_back("z velocity");

          // Add pressure and temperature
          variable_names.push_back("pressure");
          variable_names.push_back("temperature");

          // Add compositional fields
          for (unsigned int c=0; c<this->n_compositional_fields(); ++c)
            variable_names.push_back(this->introspection().name_for_compositional_index(c));

          // Loop over all solution variables at each goSPL evaluation point and store the
          // ASPECT solution in a vector.
          std::vector<std::vector<double>> variable_data(variable_names.size(),  std::vector<double>(current_solution_at_points.size(), 0.0));
          for (unsigned int i=0; i<variable_names.size(); ++i)
            {
              for (unsigned int j=0; j<current_solution_at_points.size(); ++j)
                {
                  variable_data[i][j] = current_solution_at_points[j][i];
                }
            }

          // Add any additional derived outputs to the variable list before sending the data to goSPL.
          for (unsigned int i=0; i<derived_names.size(); ++i)
            {
              variable_data.push_back(derived_data[i]);
              variable_names.push_back(derived_names[i]);
            }

          // Store the solution vector for each variable in a python dictionary to send to goSPL.
          for (unsigned int i=0; i<variable_names.size(); ++i)
            {
              auto pValue = PythonHelper::vector_to_numpy_object(variable_data[i]);
              PyDict_SetItemString(pDict_solution, variable_names[i].c_str(), pValue.get());
            }

          // Create a second dictionary which holds other information that is useful for goSPL to know about the ASPECT model.
          // This is used for keeping goSPL and ASPECT in sync while running, and also for checkpointing/restarting and
          // postprocessing.
          PyDict_SetItemString(pDict_auxiliary, "ASPECT dimension", PyLong_FromLong(dim));
          PyDict_SetItemString(pDict_auxiliary, "ASPECT model time", PyFloat_FromDouble(this->get_time()));
          PyDict_SetItemString(pDict_auxiliary, "ASPECT timestep size", PyFloat_FromDouble(this->get_timestep()));
          PyDict_SetItemString(pDict_auxiliary, "ASPECT timestep number", PyFloat_FromDouble(this->get_timestep_number()));
          PyDict_SetItemString(pDict_auxiliary, "ASPECT output directory", PyUnicode_FromString(this->get_output_directory().c_str()));

          // Call update_until(), which is the main loop in goSPL that evolves the topography.
          // update_until() returns the change in the topography, which we convert to a mesh
          // velocity in ASPECT.
          PyObject *pArgs  = PyTuple_Pack(2, pDict_solution, pDict_auxiliary);

          this->get_computing_timer().enter_subsection("goSPL: update");
          PyObject *pValue = call_gospl(pModule, "update_until", pArgs);
          this->get_computing_timer().leave_subsection("goSPL: update");

          // Remove these python objects from memory.
          Py_DECREF(pDict_solution);
          Py_DECREF(pDict_auxiliary);
          Py_DECREF(pArgs);

          // Convert the returned numpy array to a C++ view and compute the mesh velocities in ASPECT.
          const ArrayView<const double> data = PythonHelper::numpy_to_array_view(pValue);
          const double one_over_dt = 1.0 / ((this->get_timestep() > 0.0) ? this->get_timestep() : 1.0);

          // The velocity is calculated as the change in topography divided by the time step, and is assumed
          // to move the mesh in the direction opposite to the gravity vector.
          for (size_t i=0; i<data.size(); ++i)
            {
              const Tensor<1,dim> gravity = this->get_gravity_model().gravity_vector(this->evaluation_points[i]);
              Tensor<1,dim> topography_direction;
              if (gravity.norm() > 0.0)
                topography_direction = -gravity / gravity.norm();
              else
                AssertThrow(false, ExcMessage("The gravity vector has a zero norm. To use the goSPL mesh deformation plugin, "
                                              "the gravity vector must have a non-zero norm."));

              velocities[i] = topography_direction * data[i] * one_over_dt;
            }
          // Remove the python object from memory.
          Py_DECREF(pValue);
        }
      else
        {
          this->get_computing_timer().enter_subsection("goSPL: update");
          this->get_computing_timer().leave_subsection("goSPL: update");
        }

      // Produce debug output as a vtu file
#if DEAL_II_VERSION_GTE(9,8,0)
#ifdef DEBUG
      {
        static unsigned int output_no = 0;

        DataOutPoints<dim, dim> out;
        std::vector<Point<dim>> real_evaluation_points(this->evaluation_points.size());
        std::vector<std::vector<double>> data(this->evaluation_points.size(), std::vector<double>(dim, 0.0));
        const double one_over_dt = 1.0 / ((this->get_timestep() > 0.0) ? this->get_timestep() : 1.0);

        for (unsigned int i=0; i<this->evaluation_points.size(); ++i)
          {
            // TODO: use mapping to compute real position
            real_evaluation_points[i] = this->evaluation_points[i];
            for (unsigned int c=0; c<dim; ++c)
              data[i][c] = velocities[i][c] * one_over_dt;
          }

        const std::vector<std::string> data_component_names(dim, "velocity");
        const std::vector<DataComponentInterpretation::DataComponentInterpretation> data_component_interpretations(dim, DataComponentInterpretation::component_is_part_of_vector);

        out.build_patches(real_evaluation_points, 0, data, data_component_names, data_component_interpretations);

        out.write_vtu_with_pvtu_record(this->get_output_directory(), "surf_points", output_no, this->get_mpi_communicator(), 4, 0);

        ++output_no;
      }
#endif
#endif

      return velocities;
#else
      (void) current_solution_at_points;
      return {};
#endif
    }



    template <int dim>
    void
    GoSPL<dim>::
    evaluate_derived_quantities_at_points (std::vector<std::vector<double>> &variable_data,
                                           std::vector<std::string> &variable_names) const
    {
#ifdef ASPECT_WITH_PYTHON
      // If the user is not requesting additional quantities, return immediately.
      const unsigned int n_derived_quantities = additional_named_quantities.size();
      if (n_derived_quantities == 0)
        return;

      // Each quantity is computed on the rank that OWNS the ASPECT cell of a
      // point (evaluate_and_process: the owner fills `values`, deal.II sends
      // them back to the rank that asked for the point, collective on every
      // rank). Until December 2026 this used process_and_evaluate, which sends
      // the requesting rank's point indices to the owner, and the owner wrote
      // into its OWN array at those indices: out of bounds on the ranks that
      // run no goSPL (no evaluation point), a segmentation fault on Gadi
      // (shell_3d, 96 ranks).
      const unsigned int n_eval_points = this->evaluation_points.size();
      const std::vector<unsigned int> &point_ptrs = this->remote_point_evaluator->get_point_ptrs();

      for (unsigned int derived_quantity_index = 0; derived_quantity_index < n_derived_quantities; ++derived_quantity_index)
        {
          AssertThrow(additional_named_quantities[derived_quantity_index] == "strain rate",
                      ExcMessage("The goSPL plugin can send only the 'strain rate' as an additional ASPECT quantity."));

          const auto eval_func = [&](const ArrayView<double> &values,
                                     const typename Utilities::MPI::RemotePointEvaluation<dim>::CellData &cell_data)
          {
            for (const auto cell_index : cell_data.cell_indices())
              {
                const auto cell = cell_data.get_active_cell_iterator(cell_index)->as_dof_handler_iterator(this->get_dof_handler());
                const ArrayView<const Point<dim>> unit_points = cell_data.get_unit_points(cell_index);

                // Evaluate the strain rate at the actual requested evaluation points.
                const Quadrature<dim> quadrature(std::vector<Point<dim>>(unit_points.begin(), unit_points.end()));
                FEValues<dim> fe_values(this->get_mapping(),
                                        this->get_fe(),
                                        quadrature,
                                        update_gradients);
                fe_values.reinit(cell);

                std::vector<SymmetricTensor<2,dim>> strain_rate(unit_points.size());
                fe_values[this->introspection().extractors.velocities].get_function_symmetric_gradients(this->get_solution(), strain_rate);

                const ArrayView<double> local_values = cell_data.get_data_view(cell_index, values);
                for (unsigned int i = 0; i < unit_points.size(); ++i)
                  local_values[i] =
                    std::sqrt(std::fabs(Utilities::Tensors::consistent_second_invariant_of_deviatoric_tensor(
                                          Utilities::Tensors::consistent_deviator(strain_rate[i]))));
              }
          };

          const std::vector<double> evaluated =
            this->remote_point_evaluator->template evaluate_and_process<double>(eval_func);

          // One value per evaluation point: a point on a cell boundary is
          // found in several cells (then point_ptrs has several entries for
          // it), take their mean, as VectorTools::point_values does.
          std::vector<double> at_points(n_eval_points, 0.0);
          for (unsigned int p = 0; p < n_eval_points; ++p)
            {
              const unsigned int n = point_ptrs[p + 1] - point_ptrs[p];
              double sum = 0.0;
              for (unsigned int k = point_ptrs[p]; k < point_ptrs[p + 1]; ++k)
                sum += evaluated[k];
              at_points[p] = (n > 0) ? sum / n : 0.0;
            }

          variable_data.push_back(at_points);
          variable_names.push_back(additional_named_quantities[derived_quantity_index]);
        }
#else
      (void) variable_data;
      (void) variable_names;
#endif
    }



    template <int dim>
    bool
    GoSPL<dim>::needs_surface_stabilization () const
    {
      // see the declaration: ASPECT's free-surface stabilization on goSPL's
      // boundary, as for FastScape (the landlab plugin did not ask for it)
      return true;
    }



    template <int dim>
    void GoSPL<dim>::
    compute_initial_deformation_as_constraints(const Mapping<dim> &/*mapping*/,
                                               const DoFHandler<dim> &mesh_deformation_dof_handler,
                                               const types::boundary_id boundary_indicator,
                                               AffineConstraints<double> &constraints) const
    {
#ifdef ASPECT_WITH_PYTHON
      // We need to initialize the evaluation points in order to extract the initial topography
      // from goSPL and apply it as constraints on the initial mesh in ASPECT. This means that
      // we need to call update(), which determines the evaluation points, which requires that
      // this function is not actually a const function. We get around this by casting away the
      // const.
      const_cast<GoSPL<dim>*>(this)->update();

      // Grab the initial topography from goSPL and convert it to a mesh deformation in ASPECT.
      // This is done in three steps:
      // 1. Receive from goSPL the initial topography at the evaluation points. The topography
      //    is assumed to be in the direction opposite to the gravity vector.
      std::vector<Tensor<1,dim>> initial_deformation(this->evaluation_points.size(), Tensor<1,dim>());
      if (this_rank_runs_gospl)
        {
          PyObject *pArgs  = PyTuple_Pack(1, PyLong_FromLong(dim));
          this->get_computing_timer().enter_subsection("goSPL: Run initial_topography");
          PyObject *pValue = call_gospl(pModule, "get_initial_topography", pArgs);
          this->get_computing_timer().leave_subsection("goSPL: Run initial_topography");
          Py_DECREF(pArgs);
          ArrayView<double> data = PythonHelper::numpy_to_array_view(pValue);

          for (size_t i=0; i<data.size(); ++i)
            {
              const Tensor<1,dim> gravity = this->get_gravity_model().gravity_vector(this->evaluation_points[i]);
              Tensor<1,dim> topography_direction;
              if (gravity.norm() > 0.0)
                topography_direction = -gravity / gravity.norm();
              else
                AssertThrow(false, ExcMessage("The gravity vector has a zero norm. To use the goSPL mesh deformation plugin, "
                                              "the gravity vector must have a non-zero norm."));

              initial_deformation[i] = data[i] * topography_direction;
            }
          Py_DECREF(pValue);
        }
      else
        {
          this->get_computing_timer().enter_subsection("goSPL: Run initial_topography");
          this->get_computing_timer().leave_subsection("goSPL: Run initial_topography");
        }

      // 2. Interpolate deformation into a DoF vector:
      LinearAlgebra::Vector initial_deformation_dof_vector = this->interpolate_external_vector_field_to_surface_support_points(initial_deformation);
      const DoFHandler<dim> &mesh_dof_handler = this->get_mesh_deformation_handler().get_mesh_deformation_dof_handler();
      const IndexSet mesh_locally_relevant = DoFTools::extract_locally_relevant_dofs (mesh_dof_handler);
      LinearAlgebra::Vector initial_deformation_ghosted(mesh_dof_handler.locally_owned_dofs(),
                                                        mesh_locally_relevant,
                                                        this->get_mpi_communicator());
      initial_deformation_ghosted = initial_deformation_dof_vector;

      const IndexSet constrained_dofs = DoFTools::extract_boundary_dofs(mesh_deformation_dof_handler,
                                                                        ComponentMask(dim, true),
      {boundary_indicator});

      // 3. Add constraints from DoF values:
      for (const types::global_dof_index index : constrained_dofs)
        {
          if (constraints.can_store_line(index))
            if (constraints.is_constrained(index)==false)
              {
                constraints.add_constraint(index,
                                           {},
                                           initial_deformation_ghosted(index));
              }
        }
#else
      (void) mesh_deformation_dof_handler;
      (void) boundary_indicator;
      (void) constraints;
#endif
    }



    template <int dim>
    void
    GoSPL<dim>::save (std::map<std::string, std::string> &status_strings) const
    {
#ifdef ASPECT_WITH_PYTHON
      if (this_rank_runs_gospl)
        {
          const unsigned int checkpoint_id = this->get_checkpoint_id();
          const std::string checkpoint_directory = this->get_output_directory() + "/gospl_checkpoints/";

          PyObject *pDict = PyDict_New();
          PyDict_SetItemString(pDict, "Current checkpoint ID", PyLong_FromLong(checkpoint_id));
          PyDict_SetItemString(pDict, "Output directory", PyUnicode_FromString(checkpoint_directory.c_str()));

          PyObject *pArgs = PyTuple_Pack(1,
                                         pDict
                                        );
          Py_DECREF(pDict);
          PyObject *pValue = call_gospl(pModule, "checkpoint_model_grid", pArgs);
          Py_DECREF(pArgs);
          Py_DECREF(pValue);
          status_strings["goSPL Checkpoint ID"] = std::to_string(checkpoint_id);
        }
#else
      (void)status_strings;
#endif
    }


    template <int dim>
    void
    GoSPL<dim>::load (const std::map<std::string, std::string> &status_strings)
    {
#ifdef ASPECT_WITH_PYTHON
      if (this_rank_runs_gospl)
        {
          // A checkpoint written by a run without goSPL (an ASPECT-alone
          // spin-up with a free surface) has no goSPL state: goSPL then starts
          // from its input, its clock from the restart time
          // (start_after_restart, relative coupling only). The checkpoint's
          // deformed mesh is ASPECT's surface.
          if (status_strings.find("goSPL Checkpoint ID") == status_strings.end())
            {
              if (Utilities::MPI::this_mpi_process(this->get_mpi_communicator()) == 0)
                std::cout << "\n   goSPL plugin: the checkpoint holds no goSPL state (written by a run "
                          << "without goSPL): goSPL starts from its input at the restart time.\n"
                          << std::endl;
              PyObject *pDict = PyDict_New();
              PyObject *pArgs = PyTuple_Pack(1, pDict);
              Py_DECREF(pDict);
              PyObject *pValue = call_gospl(pModule, "start_after_restart", pArgs);
              Py_DECREF(pArgs);
              Py_DECREF(pValue);
              return;
            }

          // Check to see whether ASPECT is restarting from a user defined checkpoint, or from the most recent checkpoint.
          const unsigned int resume_checkpoint_id = this->get_parameters().resume_checkpoint_id == 0 ?
                                                    std::stoi(status_strings.at("goSPL Checkpoint ID")) :
                                                    this->get_parameters().resume_checkpoint_id;
          const std::string checkpoint_directory = this->get_output_directory() + "/gospl_checkpoints/";

          PyObject *pDict = PyDict_New();
          PyDict_SetItemString(pDict, "Output directory", PyUnicode_FromString(checkpoint_directory.c_str()));
          PyDict_SetItemString(pDict, "Resume checkpoint ID", PyLong_FromLong(resume_checkpoint_id));

          PyObject *pArgs = PyTuple_Pack(1,
                                         pDict
                                        );
          Py_DECREF(pDict);
          PyObject *pValue = call_gospl(pModule, "load_model_grid", pArgs);
          Py_DECREF(pArgs);
          Py_DECREF(pValue);
        }
#else
      (void)status_strings;
#endif
    }



    template <int dim>
    void GoSPL<dim>::declare_parameters(ParameterHandler &prm)
    {
      prm.enter_subsection("Mesh deformation");
      {
        prm.enter_subsection("goSPL");
        {
          prm.declare_entry("MPI ranks for goSPL", "1",
                            Patterns::Integer(1),
                            "Number of ranks to use for the goSPL simulation: the first ranks of the run. "
                            "The Python module's initialize() receives None on one rank, otherwise the "
                            "Fortran handle of the communicator of these ranks (MPI_Comm_c2f). "
                            "At most the number of MPI ranks of the run.");
          prm.declare_entry("Script path", "./",
                            Patterns::Anything(),
                            "Folder of the Python script that loads goSPL's coupling module "
                            "(relative to where ASPECT runs, or absolute; ends with '/').");
          prm.declare_entry("Script name", "gospl_surface",
                            Patterns::Anything(),
                            "Name of the Python module to load (without .py extension).");

          const std::string pattern_of_names = "strain rate";

          prm.declare_entry("List of additional ASPECT quantities", "",
                            Patterns::List(Patterns::Selection(pattern_of_names)),
                            "Comma-separated list of additional ASPECT quantities to send to the goSPL model. Default is 'none', "
                            "and the allowed options are: " + pattern_of_names);
        }
        prm.leave_subsection();
      }
      prm.leave_subsection();
    }



    template <int dim>
    void GoSPL<dim>::parse_parameters(ParameterHandler &prm)
    {
#ifdef ASPECT_WITH_PYTHON
      prm.enter_subsection ("Mesh deformation");
      {
        prm.enter_subsection ("goSPL");
        {
          // At least 1 (Patterns::Integer(1)); at most the number of ranks of
          // the run, checked in initialize() where the communicator is known.
          n_gospl_ranks = prm.get_integer("MPI ranks for goSPL");

          script_path        = prm.get("Script path");
          script_module_name = prm.get("Script name");

          AssertThrow(Utilities::fexists(script_path + script_module_name + ".py"),
                      ExcMessage("The specified script path: " + script_path + script_module_name + ".py" + " for goSPL does not exist."));

          additional_named_quantities = Utilities::split_string_list(prm.get ("List of additional ASPECT quantities"));
          AssertThrow(Utilities::has_unique_entries(additional_named_quantities),
                      ExcMessage("The list of strings for the parameter "
                                 "'MeshDeformation/goSPL/List of additional ASPECT quantities' "
                                 "contains entries more than once. This is not allowed. "
                                 "Please check your parameter file."));
        }
        prm.leave_subsection ();
      }
      prm.leave_subsection ();
#else
      (void) prm;
#endif
    }
  }
}


// explicit instantiation of the functions we implement in this file
namespace aspect
{
  namespace MeshDeformation
  {
    ASPECT_REGISTER_MESH_DEFORMATION_MODEL(GoSPL,
                                           "gospl",
                                           "A mesh deformation plugin coupling ASPECT with the landscape evolution "
                                           "model goSPL (https://github.com/Geodels/gospl): goSPL runs on the first "
                                           "'MPI ranks for goSPL' ranks, receives the velocity (and the other solution "
                                           "fields) at its surface nodes, and returns the change of the topography, "
                                           "which moves the top boundary. The Python module is goSPL's "
                                           "gospl.coupling.aspect, loaded from a two-line script ('Script path', "
                                           "'Script name'). ASPECT must be configured with ASPECT_WITH_PYTHON=ON; this "
                                           "plugin is compiled against it as a shared library.")
  }
}
