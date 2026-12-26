#include "JsonReader.h"

#include <fstream>
#include <nlohmann/json.hpp>
#include <stdexcept>
#include <string>
#include <string_view>

#include "StructuredParser.h"

namespace file_reader {
namespace {

class JsonNode {
    const nlohmann::json *node_{nullptr};

   public:
    explicit JsonNode(const nlohmann::json *node) : node_(node) {}

    bool IsMissingOrNull() const { return !node_ || node_->is_null(); }
    bool IsMap() const { return node_ && node_->is_object(); }
    bool IsSequence() const { return node_ && node_->is_array(); }
    std::size_t Size() const { return node_ ? node_->size() : 0; }

    JsonNode Child(std::string_view key) const {
        if (!IsMap()) return JsonNode{nullptr};
        const auto it = node_->find(std::string(key));
        return it != node_->end() ? JsonNode{&*it} : JsonNode{nullptr};
    }

    JsonNode At(std::size_t idx) const { return JsonNode{&node_->at(idx)}; }
    auto begin() const { return SequenceIterator{this, 0}; }
    auto end() const { return SequenceIterator{this, Size()}; }

    double AsDouble(std::string_view field) const {
        if (!node_ || !node_->is_number()) {
            throw std::invalid_argument("'" + std::string(field) + "' must be a number");
        }
        return node_->get<double>();
    }

    long long AsInt64(std::string_view field) const {
        if (!node_ || !node_->is_number_integer()) {
            throw std::invalid_argument("'" + std::string(field) + "' must be an integer");
        }
        return node_->get<long long>();
    }

    std::string AsString(std::string_view field) const {
        if (!node_ || !node_->is_string()) {
            throw std::invalid_argument("'" + std::string(field) + "' must be a string");
        }
        return node_->get<std::string>();
    }
};

static_assert(ConfigNode<JsonNode>);

}  // namespace

SimulationSpec JsonReader::Read(const SimulationSettings fallback) {
    std::ifstream input_file(file_path_);
    if (!input_file) {
        throw std::invalid_argument("Could not open file: " + file_path_);
    }

    const nlohmann::json config = nlohmann::json::parse(input_file);
    return ParseSimulationSpec(JsonNode{&config}, fallback, file_path_);
}

}  // namespace file_reader
