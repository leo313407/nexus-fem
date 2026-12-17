#include "nexus/coefficient/table_scalar_coefficient.hpp"

#include <yaml-cpp/yaml.h>

#include <cmath>
#include <algorithm>
#include <filesystem>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <tuple>
#include <fstream>
#include <sstream>

namespace Nexus {
namespace {

bool suffix(const std::string& value, const char* ending)
{
    const std::size_t length = std::char_traits<char>::length(ending);
    return value.size() >= length && value.compare(value.size() - length, length, ending) == 0;
}

void flatten(const YAML::Node& node, std::vector<double>& out, const std::string& path)
{
    if (node.IsSequence()) {
        for (const auto& child : node) { flatten(child, out, path); }
        return;
    }
    if (!node.IsScalar()) { throw std::runtime_error(path + " must contain numeric values"); }
    double value = 0.0;
    try { value = node.as<double>(); }
    catch (const YAML::Exception& error) {
        throw std::runtime_error(path + " contains a non-numeric value: " + error.what());
    }
    if (!std::isfinite(value)) { throw std::runtime_error(path + " contains a non-finite value"); }
    out.push_back(value);
}

std::vector<double> axisValues(const YAML::Node& axes, const std::string& name,
                               std::size_t index)
{
    YAML::Node values;
    if (axes.IsMap()) { values = axes[name]; }
    else if (axes.IsSequence() && index < axes.size()) {
        const auto item = axes[index];
        if (item.IsMap() && item["name"].as<std::string>() == name) values = item["values"];
    }
    if (!values || !values.IsSequence()) {
        throw std::runtime_error("Table axis '" + name + "' must provide a values sequence");
    }
    std::vector<double> result;
    flatten(values, result, "table axis " + name);
    if (result.empty()) { throw std::runtime_error("Table axis '" + name + "' is empty"); }
    if (result.size() < 2) { throw std::runtime_error("Table axis '" + name + "' requires at least two nodes"); }
    for (std::size_t i = 1; i < result.size(); ++i) {
        if (!(result[i] > result[i - 1])) {
            throw std::runtime_error("Table axis '" + name + "' must be strictly increasing");
        }
    }
    return result;
}

void parseCsv(const std::string& file, const std::vector<std::string>& axes,
              std::vector<std::vector<double>>& nodes, std::vector<double>& values)
{
    std::ifstream input(file);
    if (!input) throw std::runtime_error("Cannot open table file: " + file);
    std::string line;
    bool header_seen = false;
    std::vector<std::vector<double>> rows;
    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::vector<double> row;
        std::stringstream stream(line); std::string token;
        while (std::getline(stream, token, suffix(file, ".tsv") ? '\t' : ',')) {
            try {
                const double value = std::stod(token);
                if (!std::isfinite(value)) throw std::runtime_error("non-finite");
                row.push_back(value);
            }
            catch (...) { if (!header_seen) { header_seen = true; row.clear(); break; } throw std::runtime_error("Non-numeric value in table file: " + file); }
        }
        if (!row.empty()) rows.push_back(std::move(row));
    }
    const std::size_t expected = axes.size() + 1;
    for (const auto& row : rows) if (row.size() != expected) throw std::runtime_error("CSV table rows require one column per axis plus value");
    nodes.assign(axes.size(), {});
    for (const auto& row : rows) for (std::size_t i = 0; i < axes.size(); ++i) nodes[i].push_back(row[i]);
    for (auto& axis : nodes) { std::sort(axis.begin(), axis.end()); axis.erase(std::unique(axis.begin(), axis.end()), axis.end()); }
    std::vector<int> strides(axes.size()); std::size_t product = 1;
    for (std::size_t i = axes.size(); i-- > 0;) { strides[i] = static_cast<int>(product); product *= nodes[i].size(); }
    values.assign(product, 0.0); std::vector<bool> assigned(product, false);
    for (const auto& row : rows) { std::size_t index = 0; for (std::size_t i = 0; i < axes.size(); ++i) index += static_cast<std::size_t>(std::lower_bound(nodes[i].begin(), nodes[i].end(), row[i]) - nodes[i].begin()) * strides[i]; if (assigned[index]) throw std::runtime_error("Duplicate coordinate row in table file: " + file); assigned[index] = true; values[index] = row.back(); }
    for (bool present : assigned) if (!present) throw std::runtime_error("CSV table does not contain a complete regular grid");
}

class TableAdapter : public mfem::Coefficient {
public:
    TableAdapter(std::string file, std::vector<std::string> axes,
                 std::string interpolation, std::string extrapolation,
                 std::vector<const mfem::GridFunction*> fields,
                 std::vector<int> field_axis_indices, int dimension,
                 std::vector<std::vector<double>> inline_axes,
                 std::vector<double> inline_values)
        : axes_(std::move(axes)), extrapolation_(std::move(extrapolation)),
          fields_(std::move(fields)), field_axis_indices_(std::move(field_axis_indices)),
          dimension_(dimension)
    {
        if (interpolation != "linear") { throw std::runtime_error("Table interpolation must be linear"); }
        if (axes_.empty()) { throw std::runtime_error("Table requires at least one axis"); }
        if (axes_.size() > 3) {
            throw std::runtime_error("Table coefficients support one, two, or three axes");
        }
        if (std::set<std::string>(axes_.begin(), axes_.end()).size() != axes_.size()) {
            throw std::runtime_error("Table coefficient axes must be unique");
        }
        if (field_axis_indices_.empty()) {
            field_axis_indices_.assign(axes_.size(), -1);
        }
        if (axes_.size() != field_axis_indices_.size()) {
            throw std::runtime_error("Table axis metadata is inconsistent");
        }
        coordinate_index_.reserve(axes_.size());
        for (const auto& axis : axes_) {
            if (axis == "x") coordinate_index_.push_back(0);
            else if (axis == "y") coordinate_index_.push_back(1);
            else if (axis == "z") coordinate_index_.push_back(2);
            else if (axis == "t") coordinate_index_.push_back(-1);
            else coordinate_index_.push_back(-2);
        }
        if (!inline_axes.empty()) {
            nodes_ = std::move(inline_axes);
            std::vector<double> flat = std::move(inline_values);
            loadData(flat);
            return;
        }
        if (suffix(file, ".csv") || suffix(file, ".tsv")) {
            std::vector<double> flat;
            parseCsv(file, axes_, nodes_, flat);
            loadData(flat);
            return;
        }
        if (suffix(file, ".mat")) {
            throw std::runtime_error(
                "MAT table files are not supported by this build; use CSV, TSV, or YAML");
        }
        YAML::Node root;
        try { root = YAML::LoadFile(file); }
        catch (const YAML::Exception& error) {
            throw std::runtime_error("Cannot load table '" + file + "': " + error.what());
        }
        if (!root.IsMap() || !root["axes"] || !root["values"]) {
            throw std::runtime_error("Table file requires 'axes' and 'values'");
        }
        if (root["axis_order"]) {
            if (!root["axis_order"].IsSequence()) {
                throw std::runtime_error("Table axis_order must be a sequence");
            }
            const auto file_order = root["axis_order"].as<std::vector<std::string>>();
            if (file_order != axes_) {
                throw std::runtime_error(
                    "Table axis_order must exactly match coefficient axes order");
            }
        }
        const auto axis_node = root["axes"];
        strides_.resize(axes_.size());
        std::size_t product = 1;
        for (std::size_t reverse = axes_.size(); reverse-- > 0;) {
            const std::size_t i = reverse;
            nodes_.push_back(axisValues(axis_node, axes_[i], i));
            strides_[i] = product;
            product *= nodes_.back().size();
        }
        std::reverse(nodes_.begin(), nodes_.end());
        std::vector<double> flat;
        flatten(root["values"], flat, "table values");
        loadData(flat);
    }

private:
    void loadData(const std::vector<double>& flat)
    {
        std::size_t product = 1;
        strides_.resize(nodes_.size());
        for (std::size_t i = nodes_.size(); i-- > 0;) { if (nodes_[i].size() < 2) throw std::runtime_error("Table axes require at least two nodes"); strides_[i] = static_cast<int>(product); product *= nodes_[i].size(); }
        if (flat.size() != product) {
            throw std::runtime_error("Table values count does not match axis sizes");
        }
        values_.SetSize(static_cast<int>(flat.size()));
        for (int i = 0; i < values_.Size(); ++i) values_[i] = flat[static_cast<std::size_t>(i)];
        // axis_data_ stores all axis nodes consecutively for device lookup.
        std::size_t total_nodes = 0;
        for (const auto& node : nodes_) total_nodes += node.size();
        axis_data_.SetSize(static_cast<int>(total_nodes));
        axis_offsets_.resize(nodes_.size());
        std::size_t offset = 0;
        for (std::size_t i = 0; i < nodes_.size(); ++i) {
            axis_offsets_[i] = static_cast<int>(offset);
            for (double value : nodes_[i]) axis_data_[static_cast<int>(offset++)] = value;
        }
        node_counts_.resize(nodes_.size());
        for (std::size_t i = 0; i < nodes_.size(); ++i) node_counts_[i] = static_cast<int>(nodes_[i].size());
        if (extrapolation_ != "error" && extrapolation_ != "clamp") {
            throw std::runtime_error("Table extrapolation must be error or clamp");
        }
        if (dimension_ < 1 || dimension_ > 3) throw std::runtime_error("Table supports 1D to 3D coordinates");
        for (std::size_t i = 0; i < axes_.size(); ++i) {
            if (field_axis_indices_[i] < 0 && coordinate_index_[i] == -2) {
                throw std::runtime_error("Table axis '" + axes_[i] + "' requires a field dependency");
            }
            if (coordinate_index_[i] >= dimension_) {
                throw std::runtime_error("Table coordinate axis '" + axes_[i] + "' exceeds mesh dimension");
            }
        }
    }
public:
    double Eval(mfem::ElementTransformation& transformation, const mfem::IntegrationPoint& point) override
    {
        mfem::Vector coordinates; transformation.Transform(point, coordinates);
        double input[16] = {};
        for (std::size_t i = 0; i < axes_.size(); ++i) {
            const int field = field_axis_indices_[i];
            input[i] = field >= 0 ? fields_[static_cast<std::size_t>(field)]->GetValue(transformation, point)
                                  : (axes_[i] == "t" ? GetTime() : coordinate_index_[i] >= 0 ? coordinates[coordinate_index_[i]] : 0.0);
            if (extrapolation_ == "error" &&
                (input[i] < nodes_[i].front() || input[i] > nodes_[i].back())) {
                throw std::runtime_error("Table lookup coordinate is outside axis range: " + axes_[i]);
            }
        }
        return lookup(input, false, axis_data_.HostRead(), values_.HostRead(), static_cast<int>(nodes_.size()), axis_offsets_.data(), node_counts_.data(), strides_.data(), extrapolation_ == "error");
    }

    void Project(mfem::QuadratureFunction& output) override
    {
        auto& space = *output.GetSpace();
        const bool face = dynamic_cast<mfem::FaceQuadratureSpace*>(&space) != nullptr;
        const int face_type = face ? static_cast<int>(static_cast<mfem::FaceQuadratureSpace&>(space).GetFaceType()) : -1;
        const auto* rule = space.GetNE() == 0 ? nullptr : &space.GetIntRule(0);
        const CacheKey key{space.GetMesh(), rule, face, face_type, space.GetNE(), revision_, GetTime()};
        if (auto found = cache_.find(key); found != cache_.end()) { output = *found->second; return; }
        auto computed = std::make_unique<mfem::QuadratureFunction>(&space);
        computed->SetVDim(1);
        const int entities = space.GetNE();
        if (entities == 0) { output = *computed; return; }
        MFEM_VERIFY(&space.GetIntRule(0) == &space.GetIntRule(entities - 1), "Table projection requires one integration rule");
        const auto& ir = space.GetIntRule(0); const int points = ir.GetNPoints();
        const mfem::Vector* coordinates = face
            ? &space.GetMesh()->GetFaceGeometricFactors(ir, mfem::FaceGeometricFactors::COORDINATES,
                static_cast<mfem::FaceQuadratureSpace&>(space).GetFaceType())->X
            : &space.GetMesh()->GetGeometricFactors(ir, mfem::GeometricFactors::COORDINATES)->X;
        std::vector<mfem::QuadratureFunction> sampled;
        for (const auto* field : fields_) { sampled.emplace_back(&space); sampled.back().ProjectGridFunction(*field); }
        const auto x = mfem::Reshape(coordinates->Read(), points, dimension_, entities);
        auto y = mfem::Reshape(computed->Write(), points, entities);
        mfem::Vector dependency_data(entities * points * static_cast<int>(fields_.size()));
        double* dependency_output = dependency_data.Write();
        const int sampled_count = static_cast<int>(sampled.size());
        for (std::size_t f = 0; f < sampled.size(); ++f) {
            const double* source = sampled[f].Read();
            mfem::forall(entities * points, [=] MFEM_HOST_DEVICE(int i) {
                dependency_output[i * sampled_count + static_cast<int>(f)] = source[i];
            });
        }
        mfem::Array<int> axis_fields(static_cast<int>(field_axis_indices_.size()));
        mfem::Array<int> coordinate_indices(static_cast<int>(coordinate_index_.size()));
        mfem::Array<int> offsets(static_cast<int>(axis_offsets_.size()));
        mfem::Array<int> counts(static_cast<int>(node_counts_.size()));
        mfem::Array<int> strides(static_cast<int>(strides_.size()));
        for (int i = 0; i < axis_fields.Size(); ++i) { axis_fields[i] = field_axis_indices_[static_cast<std::size_t>(i)]; coordinate_indices[i] = coordinate_index_[static_cast<std::size_t>(i)]; offsets[i] = axis_offsets_[static_cast<std::size_t>(i)]; counts[i] = node_counts_[static_cast<std::size_t>(i)]; strides[i] = strides_[static_cast<std::size_t>(i)]; }
        const auto physical = x; const auto axis = axis_data_.Read(); const auto table = values_.Read();
        const double* dependencies = dependency_data.Read(); const int dims = static_cast<int>(axes_.size()); const int field_count = static_cast<int>(fields_.size()); const double time = GetTime();
        const bool error_on_outside = extrapolation_ == "error";
        const int* axis_field_data = axis_fields.Read();
        const int* coordinate_index_data = coordinate_indices.Read();
        const int* offset_data = offsets.Read();
        const int* count_data = counts.Read();
        const int* stride_data = strides.Read();
        mfem::forall(entities * points, [=] MFEM_HOST_DEVICE(int index) {
            const int p = index % points, e = index / points; double input[16] = {};
            for (int a = 0; a < dims; ++a) { const int field = axis_field_data[a]; const int coord = coordinate_index_data[a]; input[a] = field >= 0 ? dependencies[index * field_count + field] : (coord < 0 ? time : physical(p, coord, e)); }
            y(p, e) = lookup(input, true, axis, table, dims, offset_data, count_data, stride_data, error_on_outside);
        });
        if (extrapolation_ == "error") {
            const double* result = computed->HostRead();
            for (int i = 0; i < computed->Size(); ++i) {
                if (!std::isfinite(result[i])) {
                    throw std::runtime_error("Table lookup coordinate is outside axis range");
                }
            }
        }
        output = *computed; cache_.emplace(key, std::move(computed)); ++projection_count_;
    }

    void setRevision(std::uint64_t revision) { if (revision != revision_) cache_.clear(); revision_ = revision; }
    void setTime(double time) { if (time != GetTime()) cache_.clear(); SetTime(time); }
    std::uint64_t projectionCount() const noexcept { return projection_count_; }

private:
    using CacheKey = std::tuple<const mfem::Mesh*, const mfem::IntegrationRule*, bool, int, int, std::uint64_t, double>;
    MFEM_HOST_DEVICE static double lookup(const double* input, bool device, const double* axis, const double* table, int dims,
                         const int* offsets, const int* counts, const int* strides, bool error_on_outside)
    {
        int lower[16] = {}; double weight[16] = {}; bool outside = false;
        for (int d = 0; d < dims; ++d) {
            const double* nodes = axis + offsets[d]; const int n = counts[d]; double value = input[d];
            if (value < nodes[0] || value > nodes[n - 1]) { outside = true; value = value < nodes[0] ? nodes[0] : nodes[n - 1]; }
            int lo = 0, hi = n - 1; while (hi - lo > 1) { const int mid = (lo + hi) / 2; if (nodes[mid] <= value) lo = mid; else hi = mid; }
            lower[d] = lo; weight[d] = n == 1 ? 0.0 : (value - nodes[lo]) / (nodes[lo + 1] - nodes[lo]);
        }
        (void)device;
        if (outside && error_on_outside) { return NAN; }
        double result = 0.0; const int corners = 1 << dims;
        for (int corner = 0; corner < corners; ++corner) { std::size_t index = 0; double factor = 1.0;
            for (int d = 0; d < dims; ++d) { const bool upper = (corner >> d) & 1; index += static_cast<std::size_t>(lower[d] + (upper ? 1 : 0)) * strides[d]; factor *= upper ? weight[d] : 1.0 - weight[d]; }
            result += factor * table[index]; }
        return result;
    }
    std::vector<std::string> axes_; std::string extrapolation_; std::vector<const mfem::GridFunction*> fields_; std::vector<int> field_axis_indices_, coordinate_index_; int dimension_;
    std::vector<std::vector<double>> nodes_; std::vector<int> axis_offsets_, node_counts_, strides_; mfem::Vector axis_data_, values_;
    std::map<CacheKey, std::unique_ptr<mfem::QuadratureFunction>> cache_; std::uint64_t revision_ = 0, projection_count_ = 0;
};
}

class TableScalarCoefficient::Adapter : public TableAdapter { using TableAdapter::TableAdapter; };
TableScalarCoefficient::TableScalarCoefficient(std::string file, std::vector<std::string> axes, std::string interpolation, std::string extrapolation, std::vector<const mfem::GridFunction*> fields, std::vector<int> field_axis_indices, int dimension, std::vector<std::vector<double>> inline_axes, std::vector<double> inline_values) : coefficient_(std::make_unique<Adapter>(std::move(file), std::move(axes), std::move(interpolation), std::move(extrapolation), std::move(fields), std::move(field_axis_indices), dimension, std::move(inline_axes), std::move(inline_values))) {}
TableScalarCoefficient::~TableScalarCoefficient() = default;
mfem::Coefficient& TableScalarCoefficient::coefficient() { return *coefficient_; }
void TableScalarCoefficient::setTime(double time) { coefficient_->setTime(time); }
void TableScalarCoefficient::update(const CoefficientUpdateContext& context) { coefficient_->setTime(context.time); coefficient_->setRevision(context.revision); }
std::uint64_t TableScalarCoefficient::projectionCount() const noexcept { return coefficient_->projectionCount(); }
}
