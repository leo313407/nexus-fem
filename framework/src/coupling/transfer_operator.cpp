#include "nexus/coupling/transfer_operator.hpp"
#include "nexus/diagnostics/domain_integral.hpp"

#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

namespace Nexus {
namespace {

int absoluteDof(int dof) { return dof >= 0 ? dof : -1 - dof; }
double dofSign(int dof) { return dof >= 0 ? 1.0 : -1.0; }

void enforceGlobalIntegral(const mfem::GridFunction& source, mfem::GridFunction& target,
                           double target_volume)
{
    const double source_integral = domainIntegral(source);
    const double target_integral = domainIntegral(target);
    const double correction = (source_integral - target_integral) / target_volume;
    target += correction;
}

} // namespace

void SameTopologyTransfer::setup(const mfem::FiniteElementSpace& source,
                                 const mfem::FiniteElementSpace& target)
{
    requireCompatibleDistribution(source, target);
    if (source.GetVDim() != target.GetVDim()) {
        throw std::runtime_error("SameTopologyTransfer requires equal vector dimensions");
    }
    if (source.GetNE() != target.GetNE()) {
        throw std::runtime_error("SameTopologyTransfer requires equal element counts");
    }
    vector_dimension_ = source.GetVDim();
    source_scalar_dofs_ = source.GetNDofs();
    target_scalar_dofs_ = target.GetNDofs();
    interpolation_ = std::make_unique<mfem::SparseMatrix>(target_scalar_dofs_, source_scalar_dofs_);
    std::vector<unsigned char> row_built(static_cast<std::size_t>(target_scalar_dofs_), 0);
    mfem::Array<int> source_dofs;
    mfem::Array<int> target_dofs;
    mfem::Vector shape;
    for (int element = 0; element < target.GetNE(); ++element) {
        const mfem::FiniteElement* source_fe = source.GetFE(element);
        const mfem::FiniteElement* target_fe = target.GetFE(element);
        if (source_fe->GetMapType() != mfem::FiniteElement::VALUE ||
            target_fe->GetMapType() != mfem::FiniteElement::VALUE) {
            throw std::runtime_error("SameTopologyTransfer requires value-mapped H1/L2 fields");
        }
        source.GetElementDofs(element, source_dofs);
        target.GetElementDofs(element, target_dofs);
        shape.SetSize(source_dofs.Size());
        const mfem::IntegrationRule& nodes = target_fe->GetNodes();
        for (int local_target = 0; local_target < target_dofs.Size(); ++local_target) {
            const int row = absoluteDof(target_dofs[local_target]);
            if (row_built[static_cast<std::size_t>(row)]) { continue; }
            source_fe->CalcShape(nodes.IntPoint(local_target), shape);
            const double target_sign = dofSign(target_dofs[local_target]);
            for (int local_source = 0; local_source < source_dofs.Size(); ++local_source) {
                const double value = target_sign * dofSign(source_dofs[local_source]) * shape[local_source];
                if (std::abs(value) > 1.0e-15) {
                    interpolation_->Add(row, absoluteDof(source_dofs[local_source]), value);
                }
            }
            row_built[static_cast<std::size_t>(row)] = 1;
        }
    }
    interpolation_->Finalize();
    if (conservation_ == ConservationMode::GlobalIntegral && vector_dimension_ != 1) {
        throw std::runtime_error("Global integral conservation is defined only for scalar transfer");
    }
    if (conservation_ == ConservationMode::GlobalIntegral) {
        target_volume_ = domainVolume(target);
        if (!(target_volume_ > 0.0)) { throw std::runtime_error("Transfer target has zero domain volume"); }
    }
}

void SameTopologyTransfer::apply(const mfem::GridFunction& source,
                                 mfem::GridFunction& target) const
{
    if (!interpolation_) { throw std::runtime_error("SameTopologyTransfer was not set up"); }
    source.Read();target.Write();target.UseDevice(true);
    for (int component = 0; component < vector_dimension_; ++component) {
        mfem::Vector source_component;
        source_component.MakeRef(const_cast<mfem::GridFunction&>(source),
                                 component * source_scalar_dofs_, source_scalar_dofs_);
        mfem::Vector target_component;
        target_component.MakeRef(target, component * target_scalar_dofs_, target_scalar_dofs_);
        source_component.UseDevice(true);target_component.UseDevice(true);
        interpolation_->Mult(source_component, target_component);
        target_component.SyncAliasMemory(target);
    }
    if (conservation_ == ConservationMode::GlobalIntegral) {
        enforceGlobalIntegral(source, target, target_volume_);
    }
}

void FindPointsTransfer::setup(const mfem::FiniteElementSpace& source,
                               const mfem::FiniteElementSpace& target)
{
    requireCompatibleDistribution(source, target);
    if (source.GetVDim() != target.GetVDim()) {
        throw std::runtime_error("FindPointsTransfer requires equal vector dimensions");
    }
    vector_dimension_ = source.GetVDim();
    target_ = &target;
    if (const auto* parallel = dynamic_cast<const mfem::ParFiniteElementSpace*>(&source)) {
        finder_ = std::make_unique<mfem::FindPointsGSLIB>(parallel->GetComm());
    } else {
        finder_ = std::make_unique<mfem::FindPointsGSLIB>();
    }
    if (!source.GetMesh()->GetNodes()) { source.GetMesh()->SetCurvature(1); }
    finder_->Setup(*source.GetMesh());

    const int dimension = target.GetMesh()->SpaceDimension();
    int point_count = 0;
    target_dofs_.resize(static_cast<std::size_t>(target.GetNE()));
    point_offsets_.resize(static_cast<std::size_t>(target.GetNE()) + 1);
    for (int element = 0; element < target.GetNE(); ++element) {
        target.GetElementDofs(element, target_dofs_[static_cast<std::size_t>(element)]);
        point_offsets_[static_cast<std::size_t>(element)] = point_count;
        point_count += target_dofs_[static_cast<std::size_t>(element)].Size();
    }
    point_offsets_.back() = point_count;
    mfem::Vector positions(dimension * point_count);
    mfem::Vector physical(dimension);
    int point = 0;
    for (int element = 0; element < target.GetNE(); ++element) {
        const mfem::IntegrationRule& nodes = target.GetFE(element)->GetNodes();
        auto* transformation = target.GetMesh()->GetElementTransformation(element);
        for (int local = 0; local < nodes.GetNPoints(); ++local, ++point) {
            transformation->Transform(nodes.IntPoint(local), physical);
            for (int d = 0; d < dimension; ++d) { positions[d * point_count + point] = physical[d]; }
        }
    }
    finder_->FindPoints(positions, mfem::Ordering::byNODES);
    int local_found = 0;
    int local_boundary = 0;
    int local_outside = 0;
    for (int i = 0; i < finder_->GetCode().Size(); ++i) {
        const int code = finder_->GetCode()[i];
        if (code == 0) { ++local_found; }
        else if (code == 1) { ++local_boundary; }
        else if (code == 2) { ++local_outside; }
        else { throw std::runtime_error("Nonmatching transfer returned an unknown point-location code"); }
    }
    if (const auto* parallel = dynamic_cast<const mfem::ParFiniteElementSpace*>(&target)) {
        MPI_Allreduce(&local_found, &found_count_, 1, MPI_INT, MPI_SUM, parallel->GetComm());
        MPI_Allreduce(&local_boundary, &boundary_count_, 1, MPI_INT, MPI_SUM, parallel->GetComm());
        MPI_Allreduce(&local_outside, &outside_count_, 1, MPI_INT, MPI_SUM, parallel->GetComm());
    } else {
        found_count_ = local_found;
        boundary_count_ = local_boundary;
        outside_count_ = local_outside;
    }
    if (outside_count_ > 0 && outside_policy_ == OutsidePolicy::Error) {
        throw std::runtime_error("Nonmatching transfer target point is outside source mesh");
    }
    if (outside_count_ > 0 && conservation_ == ConservationMode::GlobalIntegral) {
        throw std::runtime_error(
            "global_integral is undefined for partial-overlap nodal transfer; use an overlap-domain conservative operator");
    }
    point_count_ = point_count;
    point_values_.SetSize(point_count * vector_dimension_);
    masked_point_values_.SetSize(point_count * vector_dimension_);
    outside_values_.SetSize(point_count);
    outside_values_ = 0.0;
    point_mask_ = std::make_unique<mfem::SparseMatrix>(point_count, point_count);
    for (int i = 0; i < point_count; ++i) {
        if (finder_->GetCode()[i] == 2) {
            if (outside_policy_ == OutsidePolicy::Constant) { outside_values_[i] = outside_value_; }
        } else {
            point_mask_->Add(i, i, 1.0);
        }
    }
    point_mask_->Finalize();

    target_scalar_dofs_count_ = target.GetNDofs();
    std::vector<std::vector<int>> points_by_dof(static_cast<std::size_t>(target_scalar_dofs_count_));
    for (int element = 0; element < target.GetNE(); ++element) {
        const auto& dofs = target_dofs_[static_cast<std::size_t>(element)];
        const int offset = point_offsets_[static_cast<std::size_t>(element)];
        for (int local = 0; local < dofs.Size(); ++local) {
            points_by_dof[static_cast<std::size_t>(absoluteDof(dofs[local]))].push_back(offset + local);
        }
    }
    scatter_ = std::make_unique<mfem::SparseMatrix>(target_scalar_dofs_count_, point_count);
    for (int dof = 0; dof < target_scalar_dofs_count_; ++dof) {
        const auto& ids = points_by_dof[static_cast<std::size_t>(dof)];
        if (ids.empty()) { throw std::runtime_error("Target DOF has no interpolation point"); }
        const double weight = 1.0 / static_cast<double>(ids.size());
        for (int id : ids) { scatter_->Add(dof, id, weight); }
    }
    scatter_->Finalize();
    if (conservation_ == ConservationMode::GlobalIntegral && vector_dimension_ != 1) {
        throw std::runtime_error("Global integral conservation is defined only for scalar transfer");
    }
    if (conservation_ == ConservationMode::GlobalIntegral) {
        target_volume_ = domainVolume(target);
        if (!(target_volume_ > 0.0)) { throw std::runtime_error("Transfer target has zero domain volume"); }
    }
}

void FindPointsTransfer::apply(const mfem::GridFunction& source,
                               mfem::GridFunction& target) const
{
    if (!finder_ || !target_) { throw std::runtime_error("FindPointsTransfer was not set up"); }
    finder_->Interpolate(source, point_values_);
    if (vector_dimension_ == 1) {
        point_mask_->Mult(point_values_, masked_point_values_);
        masked_point_values_ += outside_values_;
        scatter_->Mult(masked_point_values_, target);
    } else {
    for (int component = 0; component < vector_dimension_; ++component) {
        mfem::Vector point_component;
        point_component.MakeRef(point_values_, component * point_count_, point_count_);
        mfem::Vector masked_component;
        masked_component.MakeRef(masked_point_values_, component * point_count_, point_count_);
        point_mask_->Mult(point_component, masked_component);
        masked_component += outside_values_;
        mfem::Vector target_component;
        target_component.MakeRef(target, component * target_scalar_dofs_count_,
                                 target_scalar_dofs_count_);
        scatter_->Mult(masked_component, target_component);
    }
    }
    if (conservation_ == ConservationMode::GlobalIntegral) {
        enforceGlobalIntegral(source, target, target_volume_);
    }
}

std::map<std::string, double> FindPointsTransfer::diagnostics() const
{
    const double total = static_cast<double>(found_count_ + boundary_count_ + outside_count_);
    return {{"found_points", static_cast<double>(found_count_)},
            {"boundary_points", static_cast<double>(boundary_count_)},
            {"outside_points", static_cast<double>(outside_count_)},
            {"coverage_fraction", total > 0.0
                ? static_cast<double>(found_count_ + boundary_count_) / total : 0.0}};
}

void BoundaryTraceTransfer::setup(const mfem::FiniteElementSpace& source,
                                  const mfem::FiniteElementSpace& target)
{
    requireCompatibleDistribution(source, target);
    if (source.GetVDim() != target.GetVDim()) {
        throw std::runtime_error("BoundaryTraceTransfer requires equal vector dimensions");
    }
    if (source.GetMesh()->SpaceDimension() != target.GetMesh()->SpaceDimension()) {
        throw std::runtime_error("BoundaryTraceTransfer requires equal embedding dimensions");
    }
    if (target_boundary_attributes_.empty()) {
        throw std::runtime_error("BoundaryTraceTransfer requires target boundary attributes");
    }
    mfem::Array<int> marker(target.GetMesh()->bdr_attributes.Max());
    marker = 0;
    for (const int attribute : target_boundary_attributes_) {
        if (attribute < 1 || attribute > marker.Size()) {
            throw std::runtime_error("BoundaryTraceTransfer target boundary attribute is out of range");
        }
        marker[attribute - 1] = 1;
    }

    if (const auto* parallel = dynamic_cast<const mfem::ParFiniteElementSpace*>(&source)) {
        finder_ = std::make_unique<mfem::FindPointsGSLIB>(parallel->GetComm());
    } else {
        finder_ = std::make_unique<mfem::FindPointsGSLIB>();
    }
    if (!source.GetMesh()->GetNodes()) { source.GetMesh()->SetCurvature(1); }
    finder_->Setup(*source.GetMesh());

    std::vector<mfem::Array<int>> boundary_dofs;
    std::vector<int> boundary_elements;
    int local_points = 0;
    for (int element = 0; element < target.GetMesh()->GetNBE(); ++element) {
        const int attribute = target.GetMesh()->GetBdrAttribute(element);
        if (!marker[attribute - 1]) { continue; }
        boundary_elements.push_back(element);
        boundary_dofs.emplace_back();
        target.GetBdrElementDofs(element, boundary_dofs.back());
        local_points += boundary_dofs.back().Size();
    }
    if (local_points == 0) {
        throw std::runtime_error("BoundaryTraceTransfer selected no target boundary points");
    }

    const int dimension = target.GetMesh()->SpaceDimension();
    mfem::Vector positions(dimension * local_points);
    mfem::Vector physical(dimension);
    int point = 0;
    for (std::size_t selected = 0; selected < boundary_elements.size(); ++selected) {
        const int element = boundary_elements[selected];
        const auto* boundary_fe = target.GetBE(element);
        const auto& nodes = boundary_fe->GetNodes();
        if (nodes.GetNPoints() != boundary_dofs[selected].Size()) {
            throw std::runtime_error("BoundaryTraceTransfer requires nodal H1 boundary fields");
        }
        auto* transformation = target.GetBdrElementTransformation(element);
        for (int local = 0; local < nodes.GetNPoints(); ++local, ++point) {
            transformation->Transform(nodes.IntPoint(local), physical);
            for (int d = 0; d < dimension; ++d) {
                positions[d * local_points + point] = physical[d];
            }
        }
    }
    finder_->FindPoints(positions, mfem::Ordering::byNODES);
    int local_boundary_points = 0;
    int local_invalid_points = 0;
    for (int i = 0; i < finder_->GetCode().Size(); ++i) {
        if (finder_->GetCode()[i] == 1) { ++local_boundary_points; }
        else { ++local_invalid_points; }
    }
    if (const auto* parallel = dynamic_cast<const mfem::ParFiniteElementSpace*>(&target)) {
        MPI_Allreduce(&local_boundary_points, &boundary_point_count_, 1, MPI_INT, MPI_SUM,
                      parallel->GetComm());
        int invalid_points = 0;
        MPI_Allreduce(&local_invalid_points, &invalid_points, 1, MPI_INT, MPI_SUM,
                      parallel->GetComm());
        if (invalid_points > 0) {
            throw std::runtime_error("BoundaryTraceTransfer query is not on the source boundary");
        }
    } else {
        boundary_point_count_ = local_boundary_points;
        if (local_invalid_points > 0) {
            throw std::runtime_error("BoundaryTraceTransfer query is not on the source boundary");
        }
    }

    point_count_ = local_points;
    vector_dimension_ = source.GetVDim();
    target_scalar_dofs_ = target.GetNDofs();
    point_values_.SetSize(point_count_ * vector_dimension_);
    std::vector<std::vector<int>> points_by_dof(static_cast<std::size_t>(target_scalar_dofs_));
    point = 0;
    for (const auto& dofs : boundary_dofs) {
        for (int local = 0; local < dofs.Size(); ++local, ++point) {
            points_by_dof[static_cast<std::size_t>(absoluteDof(dofs[local]))].push_back(point);
        }
    }
    scatter_ = std::make_unique<mfem::SparseMatrix>(target_scalar_dofs_, point_count_);
    for (int dof = 0; dof < target_scalar_dofs_; ++dof) {
        const auto& ids = points_by_dof[static_cast<std::size_t>(dof)];
        if (ids.empty()) { continue; }
        const double weight = 1.0 / static_cast<double>(ids.size());
        for (const int id : ids) { scatter_->Add(dof, id, weight); }
    }
    scatter_->Finalize();
}

void BoundaryTraceTransfer::apply(const mfem::GridFunction& source,
                                  mfem::GridFunction& target) const
{
    if (!finder_ || !scatter_) { throw std::runtime_error("BoundaryTraceTransfer was not set up"); }
    finder_->Interpolate(source, point_values_);
    target = 0.0;
    for (int component = 0; component < vector_dimension_; ++component) {
        mfem::Vector point_component;
        point_component.MakeRef(point_values_, component * point_count_, point_count_);
        mfem::Vector target_component;
        target_component.MakeRef(target, component * target_scalar_dofs_, target_scalar_dofs_);
        scatter_->Mult(point_component, target_component);
    }
}

std::map<std::string, double> BoundaryTraceTransfer::diagnostics() const
{
    return {{"trace_boundary_points", static_cast<double>(boundary_point_count_)},
            {"trace_coverage_fraction", boundary_point_count_ > 0 ? 1.0 : 0.0}};
}

void InterfaceFluxTransfer::setup(const mfem::FiniteElementSpace& source,
                                  const mfem::FiniteElementSpace& target)
{
    requireCompatibleDistribution(source, target);
    if (source.GetVDim() != 1 || target.GetVDim() != 1) {
        throw std::runtime_error("InterfaceFluxTransfer requires scalar flux fields");
    }
    if (source.GetMesh()->SpaceDimension() != target.GetMesh()->SpaceDimension()) {
        throw std::runtime_error("InterfaceFluxTransfer requires equal embedding dimensions");
    }
    auto makeMarker = [](const mfem::Mesh& mesh, const std::vector<int>& attributes,
                         const char* side) {
        if (attributes.empty()) {
            throw std::runtime_error(std::string("InterfaceFluxTransfer requires ") +
                                     side + " boundary attributes");
        }
        mfem::Array<int> marker(mesh.bdr_attributes.Max());
        marker = 0;
        for (const int attribute : attributes) {
            if (attribute < 1 || attribute > marker.Size()) {
                throw std::runtime_error(std::string("InterfaceFluxTransfer ") + side +
                                         " boundary attribute is out of range");
            }
            marker[attribute - 1] = 1;
        }
        return marker;
    };
    const auto source_marker = makeMarker(*source.GetMesh(), source_boundary_attributes_, "source");
    const auto target_marker = makeMarker(*target.GetMesh(), target_boundary_attributes_, "target");
    source_ = &source;
    target_ = &target;
    finder_ = std::make_unique<mfem::FindPointsGSLIB>();
    if (!source.GetMesh()->GetNodes()) { source.GetMesh()->SetCurvature(1); }
    finder_->Setup(*source.GetMesh());

    const int dimension = target.GetMesh()->SpaceDimension();
    std::vector<mfem::Array<int>> dofs_by_element;
    std::vector<int> elements;
    for (int be = 0; be < target.GetMesh()->GetNBE(); ++be) {
        const int attribute = target.GetMesh()->GetBdrAttribute(be);
        if (!target_marker[attribute - 1]) { continue; }
        elements.push_back(be);
        dofs_by_element.emplace_back();
        target.GetBdrElementDofs(be, dofs_by_element.back());
        point_count_ += dofs_by_element.back().Size();
    }
    if (point_count_ == 0) {
        throw std::runtime_error("InterfaceFluxTransfer selected no target interface points");
    }
    mfem::Vector positions(dimension * point_count_);
    mfem::Vector physical(dimension);
    int point = 0;
    for (std::size_t selected = 0; selected < elements.size(); ++selected) {
        auto* transformation = target.GetMesh()->GetBdrElementTransformation(elements[selected]);
        const auto& nodes = target.GetBE(elements[selected])->GetNodes();
        for (int local = 0; local < nodes.GetNPoints(); ++local, ++point) {
            transformation->Transform(nodes.IntPoint(local), physical);
            for (int d = 0; d < dimension; ++d) {
                positions[d * point_count_ + point] = physical[d];
            }
        }
    }
    finder_->FindPoints(positions, mfem::Ordering::byNODES);
    for (int i = 0; i < finder_->GetCode().Size(); ++i) {
        if (finder_->GetCode()[i] != 1) {
            throw std::runtime_error(
                "InterfaceFluxTransfer target quadrature is not on the source boundary");
        }
    }
    point_values_.SetSize(point_count_);
    std::vector<std::vector<int>> points_by_dof(static_cast<std::size_t>(target.GetNDofs()));
    point = 0;
    for (const auto& dofs : dofs_by_element) {
        for (int local = 0; local < dofs.Size(); ++local, ++point) {
            const int dof = absoluteDof(dofs[local]);
            points_by_dof[static_cast<std::size_t>(dof)].push_back(point);
            target_boundary_dofs_.push_back(dof);
        }
    }
    std::sort(target_boundary_dofs_.begin(), target_boundary_dofs_.end());
    target_boundary_dofs_.erase(
        std::unique(target_boundary_dofs_.begin(), target_boundary_dofs_.end()),
        target_boundary_dofs_.end());
    scatter_ = std::make_unique<mfem::SparseMatrix>(target.GetNDofs(), point_count_);
    for (int dof : target_boundary_dofs_) {
        const auto& ids = points_by_dof[static_cast<std::size_t>(dof)];
        const double weight = 1.0 / static_cast<double>(ids.size());
        for (int id : ids) { scatter_->Add(dof, id, -weight); }
    }
    scatter_->Finalize();
}

double InterfaceFluxTransfer::boundaryIntegral(
    const mfem::GridFunction& field, const std::vector<int>& attributes) const
{
    auto& mesh = *field.FESpace()->GetMesh();
    double integral = 0.0;
    for (int be = 0; be < mesh.GetNBE(); ++be) {
        if (std::find(attributes.begin(), attributes.end(),
                      mesh.GetBdrAttribute(be)) == attributes.end()) { continue; }
        auto* transformation = mesh.GetBdrElementTransformation(be);
        const int order = 2 * field.FESpace()->GetBE(be)->GetOrder() + 2;
        const auto& rule = mfem::IntRules.Get(field.FESpace()->GetBE(be)->GetGeomType(), order);
        for (int q = 0; q < rule.GetNPoints(); ++q) {
            const auto& point = rule.IntPoint(q);
            transformation->SetIntPoint(&point);
            integral += point.weight * transformation->Weight() *
                        field.GetValue(*transformation, point);
        }
    }
    return integral;
}

void InterfaceFluxTransfer::apply(const mfem::GridFunction& source,
                                  mfem::GridFunction& target) const
{
    if (!finder_ || !scatter_ || source.FESpace() != source_ || target.FESpace() != target_) {
        throw std::runtime_error("InterfaceFluxTransfer was not set up for these fields");
    }
    finder_->Interpolate(source, point_values_);
    target = 0.0;
    scatter_->Mult(point_values_, target);
    source_flux_integral_ = boundaryIntegral(source, source_boundary_attributes_);
    target_flux_integral_ = boundaryIntegral(target, target_boundary_attributes_);
    const double target_measure = [&]() {
        mfem::GridFunction one(target.FESpace());
        one = 1.0;
        return boundaryIntegral(one, target_boundary_attributes_);
    }();
    const double correction = -(source_flux_integral_ + target_flux_integral_) / target_measure;
    double* values = target.HostReadWrite();
    for (int dof : target_boundary_dofs_) { values[dof] += correction; }
    target_flux_integral_ = boundaryIntegral(target, target_boundary_attributes_);
    conservation_residual_ = std::abs(source_flux_integral_ + target_flux_integral_) /
                             (std::abs(source_flux_integral_) + 1.0e-30);
}

std::map<std::string, double> InterfaceFluxTransfer::diagnostics() const
{
    return {{"source_interface_flux_integral", source_flux_integral_},
            {"target_interface_flux_integral", target_flux_integral_},
            {"interface_flux_conservation_residual", conservation_residual_},
            {"interface_orientation_sign", -1.0},
            {"interface_quadrature_points", static_cast<double>(point_count_)}};
}

} // namespace Nexus
