#include "YamlReader.h"

#include <yaml-cpp/yaml.h>

#include <stdexcept>
#include <string>
#include <string_view>

#include "StructuredParser.h"

namespace file_reader {
namespace {

class YamlNode {
    YAML::Node node_;

   public:
    explicit YamlNode(YAML::Node node) : node_(std::move(node)) {}

    bool IsMissingOrNull() const { return !node_.IsDefined() || node_.IsNull(); }
    bool IsMap() const { return node_.IsMap(); }
    bool IsSequence() const { return node_.IsSequence(); }
    std::size_t Size() const { return node_.size(); }

    YamlNode Child(std::string_view key) const {
        if (!IsMap()) return YamlNode{YAML::Node{YAML::NodeType::Undefined}};
        return YamlNode{node_[std::string(key)]};
    }

    YamlNode At(std::size_t idx) const { return YamlNode{node_[idx]}; }
    auto begin() const { return SequenceIterator{this, 0}; }
    auto end() const { return SequenceIterator{this, Size()}; }

    double AsDouble(std::string_view field) const {
        if (!node_.IsScalar()) {
            throw std::invalid_argument("'" + std::string(field) + "' must be a number");
        }
        try {
            return node_.as<double>();
        } catch (const YAML::BadConversion &e) {
            throw std::invalid_argument("'" + std::string(field) +
                                        "' must be a number: " + std::string(e.what()));
        }
    }

    long long AsInt64(std::string_view field) const {
        if (!node_.IsScalar()) {
            throw std::invalid_argument("'" + std::string(field) + "' must be an integer");
        }
        try {
            return node_.as<long long>();
        } catch (const YAML::BadConversion &e) {
            throw std::invalid_argument("'" + std::string(field) +
                                        "' must be an integer: " + std::string(e.what()));
        }
    }

    std::string AsString(std::string_view field) const {
        if (!node_.IsScalar()) {
            throw std::invalid_argument("'" + std::string(field) + "' must be a string");
        }
        return node_.as<std::string>();
    }
};

static_assert(ConfigNode<YamlNode>);

}  // namespace

SimulationSpec YamlReader::Read(const SimulationSettings fallback) {
    const YAML::Node config = YAML::LoadFile(file_path_);
    return ParseSimulationSpec(YamlNode{config}, fallback, file_path_);
}

}  // namespace file_reader
