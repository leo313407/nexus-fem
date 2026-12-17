#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "nexus/navier_stokes/navier_transient_system.hpp"
#include "nexus/compat/hypre_compat.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include "mfem.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

int main(int argc, char* argv[])
{
    try {
        Nexus::RuntimeContext runtime(argc, argv, "cuda");
        Nexus::MeshRegistry meshes;
        Nexus::MeshConfig mesh_config;
        mesh_config.name = "flow_mesh";
        mesh_config.nx = 3;
        mesh_config.ny = 3;
        mesh_config.parallel = true;
        meshes.create(mesh_config, runtime.communicator());

        Nexus::FieldRegistry fields;
        Nexus::FieldConfig velocity;
        velocity.name = "velocity";
        velocity.mesh = "flow_mesh";
        velocity.family = "H1";
        velocity.order = 2;
        velocity.components = 2;
        fields.create(velocity, meshes);
        Nexus::FieldConfig pressure;
        pressure.name = "pressure";
        pressure.mesh = "flow_mesh";
        pressure.family = "H1";
        pressure.order = 2;
        pressure.components = 1;
        fields.create(pressure, meshes);

        Nexus::CouplingGraph coupling;
        {
            Nexus::SystemConfig config;
            config.name = "flow";
            config.type = "navier";
            config.equation.fields = {"velocity", "pressure"};
            config.parameters["viscosity"] = 1.0;
            config.execution["partial_assembly"] = true;
            config.execution["bdf_order"] = 1.0;
            config.solver.relative_tolerance = 1.0e-8;
            config.solver.max_iterations = 300;
            Nexus::NavierTransientSystem navier(config, fields, runtime, coupling);
            Nexus::TimeState state;
            state.dt = 1.0e-4;
            navier.setupTime(state);
            if (!navier.beginStep(state) || !navier.advanceStep(state)) {
                throw std::runtime_error("Navier policy test step did not converge");
            }
            state.time += state.dt;
            state.step = 1;
            state.accepted_steps = 1;
            navier.acceptStep(state);
        }

        const auto policy = Nexus::HypreCompatibility::policy();
        if (!Nexus::HypreCompatibility::isDevicePolicy(policy)) {
            throw std::runtime_error("Navier changed the HYPRE device policy");
        }

        mfem::Mesh serial = mfem::Mesh::MakeCartesian2D(
            4, 4, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
        mfem::ParMesh mesh(runtime.communicator(), serial);
        mfem::H1_FECollection collection(1, 2);
        mfem::ParFiniteElementSpace space(&mesh, &collection);
        mfem::ParBilinearForm diffusion(&space);
        diffusion.AddDomainIntegrator(new mfem::DiffusionIntegrator);
        diffusion.Assemble();
        mfem::Array<int> boundary_marker(mesh.bdr_attributes.Max());
        boundary_marker = 1;
        mfem::Array<int> essential;
        space.GetEssentialTrueDofs(boundary_marker, essential);
        mfem::OperatorHandle matrix;
        diffusion.FormSystemMatrix(essential, matrix);
        auto* hypre_matrix = matrix.As<mfem::HypreParMatrix>();
        mfem::Vector x(hypre_matrix->Width());
        mfem::Vector y(hypre_matrix->Height());
        x = 1.0;
        hypre_matrix->Mult(x, y);
        const double norm = y.Norml2();
        if (!std::isfinite(norm) || !(norm > 0.0)) {
            throw std::runtime_error("Second CUDA HYPRE consumer produced an invalid result");
        }
        std::cout << "hypre_policy_unchanged=1 second_consumer_norm=" << norm << std::endl;
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "[Fatal] " << error.what() << std::endl;
        return 1;
    }
}
