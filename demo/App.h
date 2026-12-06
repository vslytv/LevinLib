// Demo scene state: surface configs, solver config, solution, UI state.
#pragma once

#include "levin_curves.h"
#include "levin_intersector.h"
#include "levin_serialization.h"
#include "levin_surfaces.h"
#include "levin_types.h"

#include <string>
#include <vector>

namespace demo {

struct SurfaceConfig {
  levins_lib::SurfaceType type = levins_lib::SurfaceType::Sphere;
  double origin[3] = {0.0, 0.0, 0.0};
  double axis_x[3] = {1.0, 0.0, 0.0};
  double axis_y[3] = {0.0, 1.0, 0.0};
  double axis_z[3] = {0.0, 0.0, 1.0};
  double yaw_deg = 0.0;
  double pitch_deg = 90.0;
  double radius = 1.0;
  double cone_half_angle_deg = 45.0;
  double uv[4] = {0.0, 6.283185307179586, -1.5707963267948966, 1.5707963267948966};
  bool u_periodic = true;
  float color[3] = {0.30f, 0.55f, 0.85f};
};

struct AppState {
  SurfaceConfig s1;
  SurfaceConfig s2;
  levins_lib::SolverConfig solver;
  levins_lib::IntersectionOutput result;
  std::string status_text = "Ready";
  double compute_ms = 0.0;
  bool stale = true;
  bool cleared = false;
  int selected = 1;
  int selected_curve = -1;
  float panel1_size[2] = {340.0f, 0.0f};
  float panel2_size[2] = {340.0f, 0.0f};
  float strip_size[2] = {0.0f, 190.0f};
  bool show_grid = true;
  bool show_surfaces = true;
  char scene_path[256] = "scene.txt";
  std::string scene_message;
};

levins_lib::UVDomain MakeDomain(const SurfaceConfig& cfg);
levins_lib::QuadricSurface MakeSurface(const SurfaceConfig& cfg);
levins_lib::IntersectionInput MakeInput(const AppState& app);
SurfaceConfig DefaultSurface(levins_lib::SurfaceType type);
SurfaceConfig ConfigFromSurface(const levins_lib::QuadricSurface& s,
                                const levins_lib::UVDomain& uv, const float color[3]);
void SetFrameFromAngles(SurfaceConfig& cfg, double yaw_deg, double pitch_deg);
void UpdateAnglesFromFrame(SurfaceConfig& cfg);
void ApplyPreset(AppState& app, int preset);
std::string DefaultScenePath();
void ClearScene(AppState& app);
void Recompute(AppState& app);
int RayPickSurface(const AppState& app, const double ray_origin[3],
                   const double ray_dir[3]);
const char* ErrorText(levins_lib::ErrorCode code);

}  // namespace demo
