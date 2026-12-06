// Scene state for the demo: builds quadric matrices and frames from UI
// configs, presets, solver invocation, error text and mouse ray picking.
#include "App.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <filesystem>

#if defined(_WIN32)
#include <windows.h>
#elif defined(__APPLE__)
#include <mach-o/dyld.h>
#endif

namespace demo {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 6.283185307179586476925286766559;
constexpr double kHalfPi = 1.57079632679489661923132169163975;

// Symmetric 4x4 quadric matrices in the local frame: x^T M x = 0.
levins_lib::Mat4 PlaneMatrix() {
  levins_lib::Mat4 m{};
  m(2, 3) = 0.5;
  m(3, 2) = 0.5;
  return m;
}

levins_lib::Mat4 SphereMatrix(double radius) {
  levins_lib::Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = 1.0;
  m(3, 3) = -radius * radius;
  return m;
}

levins_lib::Mat4 CylinderMatrix(double radius) {
  levins_lib::Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(3, 3) = -radius * radius;
  return m;
}

levins_lib::Mat4 ConeMatrix(double half_angle) {
  const double t = std::tan(half_angle);
  levins_lib::Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = -t * t;
  return m;
}

levins_lib::Vec3 Orthogonalize(const levins_lib::Vec3& v, const levins_lib::Vec3& ref) {
  const double dot = v[0] * ref[0] + v[1] * ref[1] + v[2] * ref[2];
  levins_lib::Vec3 r{v[0] - dot * ref[0], v[1] - dot * ref[1], v[2] - dot * ref[2]};
  const double n = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
  if (n < 1e-12) return {0.0, 0.0, 0.0};
  return {r[0] / n, r[1] / n, r[2] / n};
}

double VecDot(const levins_lib::Vec3& a, const levins_lib::Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

levins_lib::Vec3 VecCross(const levins_lib::Vec3& a, const levins_lib::Vec3& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

}  // namespace

std::string DefaultScenePath() {
#if defined(_WIN32)
  char buf[MAX_PATH] = {0};
  GetModuleFileNameA(nullptr, buf, MAX_PATH);
  std::filesystem::path exe(buf);
#elif defined(__APPLE__)
  std::filesystem::path exe("/proc/self/exe");
  try {
    exe = std::filesystem::canonical("/proc/self/exe");
  } catch (...) {
    char buf[4096] = {0};
    uint32_t size = sizeof(buf);
    _NSGetExecutablePath(buf, &size);
    exe = buf;
  }
#else
  std::error_code ec;
  std::filesystem::path exe = std::filesystem::canonical("/proc/self/exe", ec);
  if (ec) exe = std::filesystem::absolute("levin_demo");
#endif
  return (exe.parent_path() / "scene.txt").string();
}

levins_lib::UVDomain MakeDomain(const SurfaceConfig& cfg) {
  levins_lib::UVDomain d;
  d.u_range = {cfg.uv[0], cfg.uv[1]};
  d.v_range = {cfg.uv[2], cfg.uv[3]};
  d.u_periodic = cfg.u_periodic;
  return d;
}

levins_lib::QuadricSurface MakeSurface(const SurfaceConfig& cfg) {
  levins_lib::QuadricSurface s;
  s.type = cfg.type;
  switch (cfg.type) {
    case levins_lib::SurfaceType::Plane:
      s.matrix = PlaneMatrix();
      break;
    case levins_lib::SurfaceType::Sphere:
      s.matrix = SphereMatrix(cfg.radius);
      s.radius = cfg.radius;
      break;
    case levins_lib::SurfaceType::Cylinder:
      s.matrix = CylinderMatrix(cfg.radius);
      s.radius = cfg.radius;
      break;
    case levins_lib::SurfaceType::Cone: {
      const double half = cfg.cone_half_angle_deg * kPi / 180.0;
      s.matrix = ConeMatrix(half);
      s.radius = 1.0;
      s.cone_half_angle = half;
      break;
    }
  }
  levins_lib::Vec3 z = {cfg.axis_z[0], cfg.axis_z[1], cfg.axis_z[2]};
  // Snap near-exact components so rotation sliders yield perfectly
  // axis-aligned frames instead of degenerate ones.
  for (int k = 0; k < 3; ++k) {
    if (std::abs(z[k]) < 1e-9) z[k] = 0.0;
    if (std::abs(z[k]) > 1.0 - 1e-9) z[k] = (z[k] > 0.0) ? 1.0 : -1.0;
  }
  double zn = std::sqrt(z[0] * z[0] + z[1] * z[1] + z[2] * z[2]);
  if (zn < 1e-12) {
    z = {0.0, 0.0, 1.0};
    zn = 1.0;
  }
  z[0] /= zn;
  z[1] /= zn;
  z[2] /= zn;
  levins_lib::Vec3 x = Orthogonalize({cfg.axis_x[0], cfg.axis_x[1], cfg.axis_x[2]}, z);
  if (x[0] == 0.0 && x[1] == 0.0 && x[2] == 0.0) {
    const levins_lib::Vec3 ref{std::abs(z[2]) < 0.9 ? 0.0 : 1.0,
                               std::abs(z[2]) < 0.9 ? 0.0 : 0.0,
                               std::abs(z[2]) < 0.9 ? 1.0 : 0.0};
    x = VecCross(z, ref);
    const double xn = std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    x = {x[0] / xn, x[1] / xn, x[2] / xn};
  }
  const levins_lib::Vec3 y = VecCross(z, x);
  s.frame = levins_lib::LocalFrame::identity();
  s.frame.origin = {cfg.origin[0], cfg.origin[1], cfg.origin[2]};
  s.frame.axis_x = x;
  s.frame.axis_y = y;
  s.frame.axis_z = z;
  return s;
}

levins_lib::IntersectionInput MakeInput(const AppState& app) {
  levins_lib::IntersectionInput in;
  in.surface1 = MakeSurface(app.s1);
  in.surface2 = MakeSurface(app.s2);
  in.uv1 = MakeDomain(app.s1);
  in.uv2 = MakeDomain(app.s2);
  return in;
}

SurfaceConfig DefaultSurface(levins_lib::SurfaceType type) {
  SurfaceConfig cfg;
  cfg.type = type;
  cfg.u_periodic = (type != levins_lib::SurfaceType::Plane);
  cfg.axis_x[0] = 1.0;
  cfg.axis_x[1] = 0.0;
  cfg.axis_x[2] = 0.0;
  cfg.axis_y[0] = 0.0;
  cfg.axis_y[1] = 1.0;
  cfg.axis_y[2] = 0.0;
  cfg.axis_z[0] = 0.0;
  cfg.axis_z[1] = 0.0;
  cfg.axis_z[2] = 1.0;
  cfg.yaw_deg = 0.0;
  cfg.pitch_deg = 90.0;
  if (type == levins_lib::SurfaceType::Plane) {
    cfg.uv[0] = -10.0;
    cfg.uv[1] = 10.0;
    cfg.uv[2] = -10.0;
    cfg.uv[3] = 10.0;
    cfg.color[0] = 0.85f;
    cfg.color[1] = 0.45f;
    cfg.color[2] = 0.30f;
  }
  else if (type == levins_lib::SurfaceType::Sphere) {
    cfg.uv[0] = 0.0;
    cfg.uv[1] = kTwoPi;
    cfg.uv[2] = -kHalfPi;
    cfg.uv[3] = kHalfPi;
  }
  else {
    cfg.uv[0] = 0.0;
    cfg.uv[1] = kTwoPi;
    cfg.uv[2] = -10.0;
    cfg.uv[3] = 10.0;
  }
  return cfg;
}

SurfaceConfig ConfigFromSurface(const levins_lib::QuadricSurface& s,
                                const levins_lib::UVDomain& uv,
                                const float color[3]) {
  SurfaceConfig cfg;
  cfg.type = s.type;
  cfg.origin[0] = s.frame.origin[0];
  cfg.origin[1] = s.frame.origin[1];
  cfg.origin[2] = s.frame.origin[2];
  cfg.axis_x[0] = s.frame.axis_x[0];
  cfg.axis_x[1] = s.frame.axis_x[1];
  cfg.axis_x[2] = s.frame.axis_x[2];
  cfg.axis_y[0] = s.frame.axis_y[0];
  cfg.axis_y[1] = s.frame.axis_y[1];
  cfg.axis_y[2] = s.frame.axis_y[2];
  cfg.axis_z[0] = s.frame.axis_z[0];
  cfg.axis_z[1] = s.frame.axis_z[1];
  cfg.axis_z[2] = s.frame.axis_z[2];
  cfg.radius = s.radius;
  cfg.cone_half_angle_deg = s.cone_half_angle * 180.0 / kPi;
  cfg.yaw_deg = std::atan2(s.frame.axis_z[1], s.frame.axis_z[0]) * 180.0 / kPi;
  cfg.pitch_deg = std::asin(std::clamp(s.frame.axis_z[2], -1.0, 1.0)) * 180.0 / kPi;
  cfg.uv[0] = uv.u_range[0];
  cfg.uv[1] = uv.u_range[1];
  cfg.uv[2] = uv.v_range[0];
  cfg.uv[3] = uv.v_range[1];
  cfg.u_periodic = uv.u_periodic;
  cfg.color[0] = color[0];
  cfg.color[1] = color[1];
  cfg.color[2] = color[2];
  return cfg;
}

void SetFrameFromAngles(SurfaceConfig& cfg, double yaw_deg, double pitch_deg) {
  const double yaw = yaw_deg * kPi / 180.0;
  const double pitch = pitch_deg * kPi / 180.0;
  const double cz = std::cos(pitch);
  levins_lib::Vec3 z{cz * std::cos(yaw), cz * std::sin(yaw), std::sin(pitch)};
  for (int k = 0; k < 3; ++k) {
    if (std::abs(z[k]) < 1e-9) z[k] = 0.0;
    if (std::abs(z[k]) > 1.0 - 1e-9) z[k] = (z[k] > 0.0) ? 1.0 : -1.0;
  }
  const levins_lib::Vec3 ref{std::abs(z[2]) < 0.9 ? 0.0 : 1.0,
                             std::abs(z[2]) < 0.9 ? 0.0 : 0.0,
                             std::abs(z[2]) < 0.9 ? 1.0 : 0.0};
  const levins_lib::Vec3 x = VecCross(z, ref);
  cfg.axis_z[0] = z[0];
  cfg.axis_z[1] = z[1];
  cfg.axis_z[2] = z[2];
  cfg.axis_x[0] = x[0];
  cfg.axis_x[1] = x[1];
  cfg.axis_x[2] = x[2];
  const levins_lib::Vec3 y = VecCross(z, x);
  cfg.axis_y[0] = y[0];
  cfg.axis_y[1] = y[1];
  cfg.axis_y[2] = y[2];
  cfg.yaw_deg = yaw_deg;
  cfg.pitch_deg = pitch_deg;
}

void UpdateAnglesFromFrame(SurfaceConfig& cfg) {
  cfg.yaw_deg = std::atan2(cfg.axis_z[1], cfg.axis_z[0]) * 180.0 / kPi;
  cfg.pitch_deg = std::asin(std::clamp(cfg.axis_z[2], -1.0, 1.0)) * 180.0 / kPi;
}

void ApplyPreset(AppState& app, int preset) {
  app.solver.absolute_tolerance = 1e-7;
  app.solver.relative_tolerance = 1e-9;
  app.solver.sample_min_count = 64;
  app.solver.sample_max_count = 4096;
  app.solver.recognize_analytic = true;
  app.solver.trim_by_uv = true;
  app.solver.tolerance_mode = levins_lib::ToleranceMode::Strict;
  switch (preset) {
    case 0:
      app.s1 = DefaultSurface(levins_lib::SurfaceType::Sphere);
      app.s1.radius = 2.0;
      app.s2 = DefaultSurface(levins_lib::SurfaceType::Plane);
      break;
    case 1:
      app.s1 = DefaultSurface(levins_lib::SurfaceType::Cone);
      app.s2 = DefaultSurface(levins_lib::SurfaceType::Sphere);
      app.s2.radius = 1.0;
      app.s2.origin[2] = std::sqrt(2.0);
      break;
    case 2:
      app.s1 = DefaultSurface(levins_lib::SurfaceType::Cylinder);
      app.s2 = DefaultSurface(levins_lib::SurfaceType::Sphere);
      break;
    case 3:
      app.s1 = DefaultSurface(levins_lib::SurfaceType::Plane);
      app.s2 = DefaultSurface(levins_lib::SurfaceType::Plane);
      SetFrameFromAngles(app.s2, 0.0, 0.0);
      break;
    case 4:
      app.s1 = DefaultSurface(levins_lib::SurfaceType::Cylinder);
      app.s2 = DefaultSurface(levins_lib::SurfaceType::Cylinder);
      app.s2.radius = 2.0;
      SetFrameFromAngles(app.s2, 90.0, 0.0);
      break;
    default:
      break;
  }
  app.selected = 1;
  app.cleared = false;
  app.stale = true;
}

void ClearScene(AppState& app) {
  app.cleared = true;
  app.stale = false;
}

void Recompute(AppState& app) {
  if (!app.solver.IsValid()) {
    app.result.curves.clear();
    app.result.singular_points.clear();
    app.status_text = "Invalid solver settings (sample counts, tolerances)";
    app.stale = false;
    return;
  }
  const auto start = std::chrono::steady_clock::now();
  const levins_lib::IntersectionInput input = MakeInput(app);
  if (!input.uv1.IsValid() || !input.uv2.IsValid()) {
    app.result.curves.clear();
    app.result.singular_points.clear();
    app.status_text = "Empty UV domain (min < max required)";
    app.stale = false;
    return;
  }
  const levins_lib::IntersectionOutput out = IntersectQuadrics(input, app.solver);
  const auto stop = std::chrono::steady_clock::now();
  app.compute_ms = std::chrono::duration<double, std::milli>(stop - start).count();
  app.result = out;
  app.status_text = ErrorText(out.status);
  app.stale = false;
  if (app.selected_curve >= static_cast<int>(out.curves.size()))
    app.selected_curve = -1;
}

int RayPickSurface(const AppState& app, const double ray_origin[3],
                   const double ray_dir[3]) {
  // Contract the quadric Q with the ray o + t*d into a*t^2 + 2*b*t + c;
  // the a ~ 0 branch handles rays tangent to the axis direction linearly.
  int best = 0;
  double best_t = 1e300;
  const levins_lib::QuadricSurface surfaces[2] = {MakeSurface(app.s1),
                                                 MakeSurface(app.s2)};
  for (int k = 0; k < 2; ++k) {
    const auto& s = surfaces[k];
    const levins_lib::Vec3 rel{ray_origin[0] - s.frame.origin[0],
                               ray_origin[1] - s.frame.origin[1],
                               ray_origin[2] - s.frame.origin[2]};
    const double o[3] = {VecDot(rel, s.frame.axis_x), VecDot(rel, s.frame.axis_y),
                         VecDot(rel, s.frame.axis_z)};
    const double d[3] = {VecDot({ray_dir[0], ray_dir[1], ray_dir[2]}, s.frame.axis_x),
                         VecDot({ray_dir[0], ray_dir[1], ray_dir[2]}, s.frame.axis_y),
                         VecDot({ray_dir[0], ray_dir[1], ray_dir[2]}, s.frame.axis_z)};
    double a = 0.0;
    double b = 0.0;
    double c = 0.0;
    const double* m = s.matrix.data.data();
    for (int i = 0; i < 4; ++i) {
      for (int j = 0; j < 4; ++j) {
        const double di = (i < 3) ? d[i] : 0.0;
        const double dj = (j < 3) ? d[j] : 0.0;
        const double oi = (i < 3) ? o[i] : 1.0;
        const double oj = (j < 3) ? o[j] : 1.0;
        a += m[static_cast<size_t>(i) * 4 + j] * di * dj;
        b += m[static_cast<size_t>(i) * 4 + j] * di * oj;
        c += m[static_cast<size_t>(i) * 4 + j] * oi * oj;
      }
    }
    b *= 2.0;
    double t = -1.0;
    const double aa = std::abs(a);
    if (aa < 1e-14 * (std::abs(b) + std::abs(c))) {
      if (std::abs(b) > 1e-300) {
        const double tt = -c / (2.0 * b);
        if (tt > 1e-6) t = tt;
      }
    }
    else {
      const double big_b = 2.0 * b;
      const double disc = big_b * big_b - 4.0 * a * c;
      if (disc >= 0.0) {
        const double sq = std::sqrt(disc);
        const double r1 = (-big_b - sq) / (2.0 * a);
        const double r2 = (-big_b + sq) / (2.0 * a);
        double best = -1.0;
        if (r1 > 1e-6) best = r1;
        if (r2 > 1e-6 && (best < 0.0 || r2 < best)) best = r2;
        t = best;
      }
    }
    if (t > 1e-6 && t < best_t) {
      best_t = t;
      best = k + 1;
    }
  }
  return best;
}

const char* ErrorText(levins_lib::ErrorCode code) {
  switch (code) {
    case levins_lib::ErrorCode::Success:
      return "Success";
    case levins_lib::ErrorCode::InvalidInput:
      return "Invalid input";
    case levins_lib::ErrorCode::NoIntersection:
      return "No intersection";
    case levins_lib::ErrorCode::SurfacesCoincident:
      return "Surfaces coincide";
    case levins_lib::ErrorCode::IllConditioned:
      return "Ill-conditioned";
    case levins_lib::ErrorCode::ToleranceNotMet:
      return "Tolerance not met";
    case levins_lib::ErrorCode::UnsupportedInput:
      return "Unsupported input";
    case levins_lib::ErrorCode::UvTrimmingFailed:
      return "UV trimming failed";
    case levins_lib::ErrorCode::SamplingFailed:
      return "Sampling failed";
    case levins_lib::ErrorCode::NotImplemented:
      return "Not implemented";
    case levins_lib::ErrorCode::InternalError:
      return "Internal error";
  }
  return "Unknown";
}

}  // namespace demo
