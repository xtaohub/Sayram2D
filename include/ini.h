#pragma once

#include <cstddef>
#include <filesystem>
#include <map>
#include <string>
#include <type_traits>
#include <vector>

namespace sayram {

// INI reader with strict syntax checking. Syntax errors and duplicate
// sections/keys are rejected by load(). Every parsed section and key is
// retained and can be read with get(); there is no schema validation.
//
// Basic usage:
//
//   const Ini ini = Ini::load("case.ini");
//   const std::string run_id = ini.get("run", "run_id");
//   const double dt = ini.get<double>("time", "dt");
//   const int threads = ini.get<int>("run", "threads", 0);
//
// get() returns a string; get<T>() returns T. A missing key throws when no
// default is supplied and returns the default when one is supplied. A present
// but invalid numeric value always throws.
class Ini {
 public:
  static Ini load(const std::filesystem::path& path);

  bool has(const std::string& section, const std::string& key) const;

  // Section and key names, for application-specific schema validation.
  std::vector<std::string> sections() const;
  std::vector<std::string> keys(const std::string& section) const;

  std::string get(const std::string& section, const std::string& key) const;
  std::string get(const std::string& section, const std::string& key,
                  const std::string& default_value) const;
  std::string get(const std::string& section, const std::string& key,
                  const char* default_value) const;

  template <typename T>
  T get(const std::string& section, const std::string& key) const {
    if constexpr (std::is_same_v<T, std::string>) {
      return get(section, key);
    } else {
      static_assert(std::is_same_v<T, double> || std::is_same_v<T, int> ||
                        std::is_same_v<T, std::size_t>,
                    "Ini::get<T>: unsupported type");
      const Entry* entry = find(section, key);
      if (entry == nullptr) missing(section, key);
      if constexpr (std::is_same_v<T, double>) {
        return parse_double(*entry, section, key);
      } else if constexpr (std::is_same_v<T, int>) {
        return parse_int(*entry, section, key);
      } else {
        return parse_size(*entry, section, key);
      }
    }
  }

  template <typename T>
  T get(const std::string& section, const std::string& key,
        T default_value) const {
    if constexpr (std::is_same_v<T, std::string>) {
      return get(section, key, default_value);
    } else {
      static_assert(std::is_same_v<T, double> || std::is_same_v<T, int> ||
                        std::is_same_v<T, std::size_t>,
                    "Ini::get<T>: unsupported type");
      const Entry* entry = find(section, key);
      if (entry == nullptr) return default_value;
      if constexpr (std::is_same_v<T, double>) {
        return parse_double(*entry, section, key);
      } else if constexpr (std::is_same_v<T, int>) {
        return parse_int(*entry, section, key);
      } else {
        return parse_size(*entry, section, key);
      }
    }
  }

  const std::filesystem::path& path() const noexcept { return path_; }

 private:
  struct Entry {
    std::string value;
    int line = 0;
  };

  const Entry* find(const std::string& section, const std::string& key) const;
  [[noreturn]] void missing(const std::string& section,
                            const std::string& key) const;
  double parse_double(const Entry& entry, const std::string& section,
                      const std::string& key) const;
  std::size_t parse_size(const Entry& entry, const std::string& section,
                         const std::string& key) const;
  int parse_int(const Entry& entry, const std::string& section,
                const std::string& key) const;

  std::filesystem::path path_;
  std::map<std::string, std::map<std::string, Entry>> sections_;
  std::map<std::string, int> section_lines_;
};

}  // namespace sayram
