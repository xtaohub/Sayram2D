#pragma once

#include <filesystem>
#include <string>

#include "ini.h"
#include "solver2d/solver.h"

namespace sayram::solver2d::app {

// Application configuration. Relative paths in the INI resolve against the
// directory containing the INI file.
struct Config {
  std::string run_id;
  std::filesystem::path output_dir = "output";
  std::filesystem::path data_file;
  double dt = 0.0;  // days
  int nsteps = 0;
  int n_frames = 0;  // includes initial and final frames
  SolveMode solver_mode = SolveMode::linearized;
  PicardOptions picard;
};

// Reads the application schema from an already parsed INI file.
Config load_config(const sayram::Ini& ini);

// Convenience overload for the common path-based call.
Config load_config(const std::filesystem::path& path);

}  // namespace sayram::solver2d::app
