#include "config.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace sayram::solver2d::app {
namespace {

bool valid_run_id(const std::string& run_id) {
  if (run_id.empty()) return false;
  return std::all_of(run_id.begin(), run_id.end(), [](unsigned char c) {
    return std::isalnum(c) != 0 || c == '_' || c == '-';
  });
}

std::filesystem::path relative_to_config(
    const std::filesystem::path& config_dir,
    const std::filesystem::path& value) {
  if (value.is_absolute()) return value;
  return config_dir / value;
}

bool known_section(const std::string& section) {
  return section == "run" || section == "input" || section == "time" ||
         section == "output" || section == "solver";
}

bool known_key(const std::string& section, const std::string& key) {
  if (section == "run") return key == "run_id" || key == "output_dir";
  if (section == "input") return key == "data_file";
  if (section == "time") return key == "dt" || key == "nsteps";
  if (section == "output") return key == "n_frames";
  if (section == "solver") {
    return key == "method" || key == "max_iterations" ||
           key == "relative_tolerance" || key == "relaxation";
  }
  return false;
}

void validate_schema(const Ini& ini) {
  for (const std::string& section : ini.sections()) {
    if (!known_section(section)) {
      throw std::runtime_error(ini.path().string() + ": unknown section [" +
                               section + "]");
    }
    for (const std::string& key : ini.keys(section)) {
      if (!known_key(section, key)) {
        throw std::runtime_error(ini.path().string() + ": unknown key [" +
                                 section + "] " + key);
      }
    }
  }
}

}  // namespace

Config load_config(const sayram::Ini& ini) {
  validate_schema(ini);
  Config config;
  const std::filesystem::path config_dir = ini.path().parent_path();
  config.run_id = ini.get<std::string>("run", "run_id");
  if (!valid_run_id(config.run_id)) {
    throw std::runtime_error(
        ini.path().string() +
        ": run_id must contain only letters, digits, '_' or '-'");
  }

  config.output_dir = relative_to_config(
      config_dir, ini.get<std::string>("run", "output_dir", "output"));
  if (config.output_dir.empty()) {
    throw std::runtime_error(ini.path().string() +
                             ": output_dir must not be empty");
  }

  config.data_file = relative_to_config(
      config_dir, ini.get<std::string>("input", "data_file"));
  if (config.data_file.empty()) {
    throw std::runtime_error(ini.path().string() +
                             ": data_file must not be empty");
  }

  config.dt = ini.get<double>("time", "dt");
  if (!(config.dt > 0.0)) {
    throw std::runtime_error(ini.path().string() +
                             ": time.dt must be positive");
  }

  config.nsteps = ini.get<int>("time", "nsteps");
  if (config.nsteps <= 0) {
    throw std::runtime_error(ini.path().string() +
                             ": time.nsteps must be positive");
  }
  if (config.nsteps == std::numeric_limits<int>::max()) {
    throw std::runtime_error(ini.path().string() +
                             ": time.nsteps is too large");
  }

  std::string method = ini.get<std::string>("solver", "method", "picard");
  std::transform(method.begin(), method.end(), method.begin(),
                 [](unsigned char c) { return std::tolower(c); });
  if (method == "linear") {
    config.solver_mode = SolveMode::linearized;
  } else if (method == "picard") {
    config.solver_mode = SolveMode::picard;
  } else {
    throw std::runtime_error(ini.path().string() +
                             ": solver.method must be 'linear' or 'picard'");
  }

  config.picard.max_iterations = ini.get<std::size_t>(
      "solver", "max_iterations", config.picard.max_iterations);
  config.picard.relative_tolerance = ini.get<double>(
      "solver", "relative_tolerance", config.picard.relative_tolerance);
  config.picard.relaxation =
      ini.get<double>("solver", "relaxation", config.picard.relaxation);

  if (config.picard.max_iterations == 0) {
    throw std::runtime_error(ini.path().string() +
                             ": solver.max_iterations must be at least 1");
  }
  if (!(config.picard.relative_tolerance > 0.0) ||
      !std::isfinite(config.picard.relative_tolerance)) {
    throw std::runtime_error(
        ini.path().string() +
        ": solver.relative_tolerance must be finite and positive");
  }
  if (!(config.picard.relaxation > 0.0) ||
      config.picard.relaxation > 1.0 ||
      !std::isfinite(config.picard.relaxation)) {
    throw std::runtime_error(
        ini.path().string() +
        ": solver.relaxation must be finite and in (0, 1]");
  }

  config.n_frames = ini.get<int>("output", "n_frames", config.nsteps + 1);
  if (config.n_frames < 2) {
    throw std::runtime_error(ini.path().string() +
                             ": output.n_frames must be >= 2");
  }
  if (config.nsteps % (config.n_frames - 1) != 0) {
    throw std::runtime_error(ini.path().string() +
                             ": (n_frames - 1) must divide nsteps exactly");
  }

  return config;
}

Config load_config(const std::filesystem::path& path) {
  return load_config(sayram::Ini::load(path));
}

}  // namespace sayram::solver2d::app
