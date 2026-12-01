#include "ini.h"

#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

namespace sayram {
namespace {

std::string trim(const std::string& value) {
  const auto begin = value.find_first_not_of(" \t\r\n");
  if (begin == std::string::npos) return {};
  const auto end = value.find_last_not_of(" \t\r\n");
  return value.substr(begin, end - begin + 1);
}

[[noreturn]] void fail(const std::filesystem::path& path, int line,
                       const std::string& message) {
  throw std::runtime_error(path.string() + ":" + std::to_string(line) + ": " +
                           message);
}

}  // namespace

Ini Ini::load(const std::filesystem::path& path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("cannot open config file: " + path.string());
  }

  Ini ini;
  ini.path_ = path;
  std::string section;
  std::string line;
  int line_number = 0;
  while (std::getline(input, line)) {
    ++line_number;
    const auto comment = line.find_first_of("#;");
    if (comment != std::string::npos) line.resize(comment);
    line = trim(line);
    if (line.empty()) continue;

    if (line.front() == '[') {
      if (line.back() != ']') {
        fail(path, line_number, "malformed section header");
      }
      section = trim(line.substr(1, line.size() - 2));
      if (section.empty()) fail(path, line_number, "empty section name");
      if (ini.section_lines_.count(section) != 0) {
        fail(path, line_number, "duplicate section [" + section + "]");
      }
      ini.section_lines_[section] = line_number;
      continue;
    }

    const auto equals = line.find('=');
    if (equals == std::string::npos) {
      fail(path, line_number, "expected 'key = value'");
    }
    if (section.empty()) fail(path, line_number, "key outside a section");
    const std::string key = trim(line.substr(0, equals));
    const std::string value = trim(line.substr(equals + 1));
    if (key.empty() || value.empty()) {
      fail(path, line_number, "empty key or value");
    }
    if (ini.sections_[section].count(key) != 0) {
      fail(path, line_number, "duplicate key [" + section + "] " + key);
    }
    ini.sections_[section][key] = Entry{value, line_number};
  }
  return ini;
}

const Ini::Entry* Ini::find(const std::string& section,
                            const std::string& key) const {
  const auto section_it = sections_.find(section);
  if (section_it == sections_.end()) return nullptr;
  const auto key_it = section_it->second.find(key);
  return key_it == section_it->second.end() ? nullptr : &key_it->second;
}

bool Ini::has(const std::string& section, const std::string& key) const {
  return find(section, key) != nullptr;
}

std::vector<std::string> Ini::sections() const {
  std::vector<std::string> names;
  names.reserve(sections_.size());
  for (const auto& section : sections_) names.push_back(section.first);
  return names;
}

std::vector<std::string> Ini::keys(const std::string& section) const {
  std::vector<std::string> names;
  const auto section_it = sections_.find(section);
  if (section_it == sections_.end()) return names;
  names.reserve(section_it->second.size());
  for (const auto& key : section_it->second) names.push_back(key.first);
  return names;
}

std::string Ini::get(const std::string& section, const std::string& key) const {
  const Entry* entry = find(section, key);
  if (entry == nullptr) missing(section, key);
  return entry->value;
}

std::string Ini::get(const std::string& section, const std::string& key,
                     const std::string& default_value) const {
  const Entry* entry = find(section, key);
  return entry == nullptr ? default_value : entry->value;
}

std::string Ini::get(const std::string& section, const std::string& key,
                     const char* default_value) const {
  return get(section, key, std::string(default_value));
}

[[noreturn]] void Ini::missing(const std::string& section,
                               const std::string& key) const {
  throw std::runtime_error(path_.string() + ": missing required key [" +
                           section + "] " + key);
}

double Ini::parse_double(const Entry& entry, const std::string& section,
                         const std::string& key) const {
  char* end = nullptr;
  errno = 0;
  const double value = std::strtod(entry.value.c_str(), &end);
  if (end == entry.value.c_str() || *end != '\0' || errno == ERANGE ||
      !std::isfinite(value)) {
    fail(path_, entry.line, "invalid number for [" + section + "] " + key);
  }
  return value;
}

std::size_t Ini::parse_size(const Entry& entry, const std::string& section,
                            const std::string& key) const {
  if (entry.value.find('-') != std::string::npos) {
    fail(path_, entry.line, "invalid integer for [" + section + "] " + key);
  }
  char* end = nullptr;
  errno = 0;
  const unsigned long long value = std::strtoull(entry.value.c_str(), &end, 10);
  if (end == entry.value.c_str() || *end != '\0' || errno == ERANGE) {
    fail(path_, entry.line, "invalid integer for [" + section + "] " + key);
  }
  return static_cast<std::size_t>(value);
}

int Ini::parse_int(const Entry& entry, const std::string& section,
                   const std::string& key) const {
  char* end = nullptr;
  errno = 0;
  const long value = std::strtol(entry.value.c_str(), &end, 10);
  if (end == entry.value.c_str() || *end != '\0' || errno == ERANGE ||
      value < std::numeric_limits<int>::min() ||
      value > std::numeric_limits<int>::max()) {
    fail(path_, entry.line, "invalid integer for [" + section + "] " + key);
  }
  return static_cast<int>(value);
}

}  // namespace sayram
