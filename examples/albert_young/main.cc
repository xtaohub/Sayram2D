// Standalone SAYRAM2D Albert-Young simulation application.
//
// Usage: albert_young_app [config.ini]
// The default configuration path is examples/albert_young.ini, resolved from
// the current working directory.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "albert_young.h"
#include "array2d.h"
#include "config.h"
#include "solver2d/equation.h"
#include "io.h"
#include "mesh2d.h"
#include "physics.h"
#include "solver2d/solver.h"

int main(int argc, char** argv) {
  if (argc > 2) {
    std::cerr << "usage: " << argv[0] << " [config.ini]\n";
    return 2;
  }

  std::filesystem::path config_path;
  if (argc == 2) {
    config_path = argv[1];
  } else {
    config_path = "examples/albert_young.ini";
    if (!std::filesystem::exists(config_path)) {
      config_path = "albert_young.ini";
    }
  }

  try {
    const sayram::solver2d::app::Config config =
        sayram::solver2d::app::load_config(config_path);
    const sayram::solver2d::app::InputData input =
        sayram::solver2d::app::load_input(config.data_file);

    sayram::Mesh2D mesh(input.q1_edges, input.q2_edges);
    if (mesh.n1() != input.n1 || mesh.n2() != input.n2) {
      throw std::runtime_error("input dimensions do not match mesh");
    }

    sayram::albert_young::AlbertYoungModel model(mesh);
    sayram::solver2d::Equation equation(input.G.view(), input.D11.view(),
                                        input.D12.view(), input.D22.view(),
                                        model.bc());
    sayram::solver2d::Solver solver(mesh);

    const std::size_t n1 = mesh.n1();
    const std::size_t n2 = mesh.n2();
    const int interval = config.nsteps / (config.n_frames - 1);

    std::vector<double> alpha0_deg(n1);
    std::vector<double> log_e(n2);
    std::vector<double> times(static_cast<std::size_t>(config.n_frames));
    for (std::size_t i = 0; i < n1; ++i) {
      alpha0_deg[i] = sayram::physics::radians_to_degrees(mesh.q1_center(i));
    }
    for (std::size_t j = 0; j < n2; ++j) {
      log_e[j] = mesh.q2_center(j);  // log(E/MeV)
    }
    for (int frame = 0; frame < config.n_frames; ++frame) {
      times[static_cast<std::size_t>(frame)] =
          static_cast<double>(frame * interval) * config.dt;
    }

    const std::filesystem::path output_dir = config.output_dir / config.run_id;
    std::filesystem::create_directories(output_dir);
    const std::filesystem::path h5_path =
        output_dir / (config.run_id + "_data.h5");

    sayram::solver2d::app::HDF5Output output(h5_path, n1, n2);
    output.write_vector(alpha0_deg, "alpha0", "deg");
    output.write_vector(log_e, "logE", "log(MeV)");
    output.write_vector(times, "t", "day");

    sayram::Array2D<double> f_in = model.initial_field();
    sayram::Array2D<double> f_out(n1, n2);
    output.write_field(0, f_in.view());

    int saved_frame = 1;
    std::vector<std::size_t> picard_iterations;
    for (int step = 1; step <= config.nsteps; ++step) {
      sayram::solver2d::SolveOptions solve_options;
      solve_options.mode = config.solver_mode;
      solve_options.picard = config.picard;
      const sayram::solver2d::SolveResult result =
          solver.solve(equation, f_in.view(), f_out.view(), config.dt,
                       solve_options);
      if (config.solver_mode == sayram::solver2d::SolveMode::picard) {
        picard_iterations.push_back(result.iterations);
        if (!result.converged) {
          std::cerr << "albert_young_app: warning: Picard did not converge at "
                    << "step " << step << " after " << result.iterations
                    << " iterations; residual = " << result.relative_residual
                    << "; continuing\n";
        }
      }
      std::swap(f_in, f_out);
      if (step % interval == 0) {
        output.write_field(static_cast<std::size_t>(saved_frame), f_in.view());
        ++saved_frame;
      }
    }

    if (saved_frame != config.n_frames) {
      throw std::runtime_error("internal frame-count mismatch");
    }

    if (!picard_iterations.empty()) {
      std::sort(picard_iterations.begin(), picard_iterations.end());
      const std::size_t middle = picard_iterations.size() / 2;
      const double median =
          picard_iterations.size() % 2 == 1
              ? static_cast<double>(picard_iterations[middle])
              : 0.5 * (picard_iterations[middle - 1] +
                       picard_iterations[middle]);
      std::cout << "Picard iterations: min=" << picard_iterations.front()
                << " max=" << picard_iterations.back()
                << " median=" << median << "\n";
    }

    std::cout << "wrote " << h5_path << "\n"
              << "  n1=" << n1 << " n2=" << n2 << " nsteps=" << config.nsteps
              << " n_frames=" << config.n_frames << " dt=" << config.dt
              << " days solver="
              << (config.solver_mode ==
                          sayram::solver2d::SolveMode::picard
                      ? "picard"
                      : "linearized")
              << "\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "albert_young_app: " << error.what() << "\n";
    return 1;
  }
}
