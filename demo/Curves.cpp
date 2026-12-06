// Geometry builders: quadric UV grids as triangle meshes, polylines from
// TrimmedCurve analytic variants, and the orbit-camera view/projection.
#include "Curves.h"

#include <cmath>

namespace demo {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 6.283185307179586476925286766559;
constexpr float kCurvePalette[6][3] = {
    {1.00f, 0.08f, 0.03f}, {0.05f, 1.00f, 0.15f}, {0.10f, 0.70f, 1.00f},
    {1.00f, 0.92f, 0.05f}, {1.00f, 0.25f, 0.95f}, {0.10f, 1.00f, 1.00f}};

levins_lib::Vec3 SurfacePointLocal(const levins_lib::QuadricSurface& s, double u, double v) {
  switch (s.type) {
    case levins_lib::SurfaceType::Plane:
      return {u, v, 0.0};
    case levins_lib::SurfaceType::Sphere: {
      const double cv = std::cos(v);
      return {s.radius * cv * std::cos(u), s.radius * cv * std::sin(u),
              s.radius * std::sin(v)};
    }
    case levins_lib::SurfaceType::Cylinder:
      return {s.radius * std::cos(u), s.radius * std::sin(u), v};
    case levins_lib::SurfaceType::Cone: {
      const double k = std::tan(s.cone_half_angle);
      const double r = std::abs(v) * k;
      return {r * std::cos(u), r * std::sin(u), v};
    }
  }
  return {0.0, 0.0, 0.0};
}

levins_lib::Vec3 SurfaceNormalLocal(const levins_lib::QuadricSurface& s, double u, double v) {
  switch (s.type) {
    case levins_lib::SurfaceType::Plane:
      return {0.0, 0.0, 1.0};
    case levins_lib::SurfaceType::Sphere: {
      const double cv = std::cos(v);
      return {cv * std::cos(u), cv * std::sin(u), std::sin(v)};
    }
    case levins_lib::SurfaceType::Cylinder:
      return {std::cos(u), std::sin(u), 0.0};
    case levins_lib::SurfaceType::Cone: {
      const double k = std::tan(s.cone_half_angle);
      const double r = std::abs(v) * k;
      const double n = std::sqrt(r * r + k * k * v * v);
      return {r / n, 0.0, -k * k * v / n};
    }
  }
  return {0.0, 0.0, 1.0};
}

void PushSurfaceNormal(const levins_lib::QuadricSurface& s,
                       const levins_lib::Vec3& n, std::vector<float>& out) {
  const levins_lib::Vec3 world{s.frame.origin[0] + n[0] * s.frame.axis_x[0] + n[1] * s.frame.axis_y[0] +
                       n[2] * s.frame.axis_z[0],
                   s.frame.origin[1] + n[0] * s.frame.axis_x[1] + n[1] * s.frame.axis_y[1] +
                       n[2] * s.frame.axis_z[1],
                   s.frame.origin[2] + n[0] * s.frame.axis_x[2] + n[1] * s.frame.axis_y[2] +
                       n[2] * s.frame.axis_z[2]};
  out.push_back(static_cast<float>(world[0]));
  out.push_back(static_cast<float>(world[1]));
  out.push_back(static_cast<float>(world[2]));
}

void PushSurfacePoint(const levins_lib::QuadricSurface& s,
                      const levins_lib::Vec3& p, std::vector<float>& out) {
  const levins_lib::Vec3 world{s.frame.origin[0] + p[0] * s.frame.axis_x[0] + p[1] * s.frame.axis_y[0] +
                       p[2] * s.frame.axis_z[0],
                   s.frame.origin[1] + p[0] * s.frame.axis_x[1] + p[1] * s.frame.axis_y[1] +
                       p[2] * s.frame.axis_z[1],
                   s.frame.origin[2] + p[0] * s.frame.axis_x[2] + p[1] * s.frame.axis_y[2] +
                       p[2] * s.frame.axis_z[2]};
  out.push_back(static_cast<float>(world[0]));
  out.push_back(static_cast<float>(world[1]));
  out.push_back(static_cast<float>(world[2]));
}

}  // namespace

void CurveColor(int index, float out[3]) {
  const int i = ((index % 6) + 6) % 6;
  out[0] = kCurvePalette[i][0];
  out[1] = kCurvePalette[i][1];
  out[2] = kCurvePalette[i][2];
}

Mesh BuildSurfaceMesh(const levins_lib::QuadricSurface& s, const levins_lib::UVDomain& uv) {
  Mesh mesh;
  // u runs to u1 inclusive: on periodic domains the duplicated seam column
  // keeps the grid watertight without a vertex-wrap trick.
  const int nu = 96;
  const int nv = 48;
  const double u0 = uv.u_range[0];
  const double u1 = uv.u_range[1];
  const double v0 = uv.v_range[0];
  const double v1 = uv.v_range[1];
  for (int i = 0; i <= nv; ++i) {
    const double fv = static_cast<double>(i) / nv;
    const double v = v0 + fv * (v1 - v0);
    for (int j = 0; j <= nu; ++j) {
      const double fu = static_cast<double>(j) / nu;
      const double u = u0 + fu * (u1 - u0);
      PushSurfacePoint(s, SurfacePointLocal(s, u, v), mesh.vertices);
      PushSurfaceNormal(s, SurfaceNormalLocal(s, u, v), mesh.vertices);
    }
  }
  const int stride = nu + 1;
  for (int i = 0; i < nv; ++i) {
    for (int j = 0; j < nu; ++j) {
      const unsigned int a = static_cast<unsigned int>(i * stride + j);
      mesh.indices.insert(mesh.indices.end(),
                          {a, a + 1, a + stride, a + 1, a + stride + 1, a + stride});
    }
  }
  return mesh;
}

std::vector<Vec3f> BuildCurvePolyline(const levins_lib::TrimmedCurve& tc) {
  std::vector<Vec3f> out;
  // Closed curves append the first point so the polyline ends where it starts.
  auto push = [&out](const levins_lib::Vec3& p) {
    out.push_back({static_cast<float>(p[0]), static_cast<float>(p[1]),
                   static_cast<float>(p[2])});
  };
  auto sample = [&](int count, const auto& f) {
    const int n = std::max(2, count);
    for (int i = 0; i < n; ++i) {
      const double t = static_cast<double>(i) / (n - 1);
      push(f(t));
    }
  };
  if (const auto* line = std::get_if<levins_lib::LineData>(&tc.geometry)) {
    const double t0 = tc.ParameterDomain[0];
    const double t1 = tc.ParameterDomain[1];
    sample(128, [&](double t) {
      const double s = t0 + t * (t1 - t0);
      return levins_lib::Vec3{line->origin[0] + s * line->direction[0],
                              line->origin[1] + s * line->direction[1],
                              line->origin[2] + s * line->direction[2]};
    });
    return out;
  }
  if (const auto* circle = std::get_if<levins_lib::CircleData>(&tc.geometry)) {
    // ay is the in-plane second axis: normal x axis_x completes the basis.
    const levins_lib::Vec3 ay{circle->normal[1] * circle->axis_x[2] -
                                  circle->normal[2] * circle->axis_x[1],
                              circle->normal[2] * circle->axis_x[0] -
                                  circle->normal[0] * circle->axis_x[2],
                              circle->normal[0] * circle->axis_x[1] -
                                  circle->normal[1] * circle->axis_x[0]};
    const double t0 = tc.IsClosed() ? 0.0 : tc.ParameterDomain[0];
    const double t1 = tc.IsClosed() ? kTwoPi : tc.ParameterDomain[1];
    sample(256, [&](double t) {
      const double a = t0 + t * (t1 - t0);
      const double ca = std::cos(a);
      const double sa = std::sin(a);
      return levins_lib::Vec3{circle->center[0] +
                                  circle->radius * (ca * circle->axis_x[0] + sa * ay[0]),
                              circle->center[1] +
                                  circle->radius * (ca * circle->axis_x[1] + sa * ay[1]),
                              circle->center[2] +
                                  circle->radius * (ca * circle->axis_x[2] + sa * ay[2])};
    });
    if (tc.IsClosed()) out.push_back(out.front());
    return out;
  }
  if (const auto* ellipse = std::get_if<levins_lib::EllipseData>(&tc.geometry)) {
    const double t0 = tc.IsClosed() ? 0.0 : tc.ParameterDomain[0];
    const double t1 = tc.IsClosed() ? kTwoPi : tc.ParameterDomain[1];
    sample(256, [&](double t) {
      const double a = t0 + t * (t1 - t0);
      return levins_lib::Vec3{
          ellipse->center[0] +
              ellipse->radius_x * std::cos(a) * ellipse->axis_x[0] +
              ellipse->radius_y * std::sin(a) * ellipse->axis_y[0],
          ellipse->center[1] +
              ellipse->radius_x * std::cos(a) * ellipse->axis_x[1] +
              ellipse->radius_y * std::sin(a) * ellipse->axis_y[1],
          ellipse->center[2] +
              ellipse->radius_x * std::cos(a) * ellipse->axis_x[2] +
              ellipse->radius_y * std::sin(a) * ellipse->axis_y[2]};
    });
    if (tc.IsClosed()) out.push_back(out.front());
    return out;
  }
  if (const auto* parabola = std::get_if<levins_lib::ParabolaData>(&tc.geometry)) {
    const double t0 = tc.ParameterDomain[0];
    const double t1 = tc.ParameterDomain[1];
    sample(128, [&](double t) {
      const double s = t0 + t * (t1 - t0);
      return levins_lib::Vec3{parabola->origin[0] + s * parabola->axis_x[0] +
                                  parabola->a * s * s * parabola->axis_y[0],
                              parabola->origin[1] + s * parabola->axis_x[1] +
                                  parabola->a * s * s * parabola->axis_y[1],
                              parabola->origin[2] + s * parabola->axis_x[2] +
                                  parabola->a * s * s * parabola->axis_y[2]};
    });
    return out;
  }
  if (const auto* hyper = std::get_if<levins_lib::HyperbolaData>(&tc.geometry)) {
    const double t0 = tc.ParameterDomain[0];
    const double t1 = tc.ParameterDomain[1];
    sample(128, [&](double t) {
      const double s = t0 + t * (t1 - t0);
      return levins_lib::Vec3{hyper->center[0] +
                                  hyper->branch * (hyper->a * std::cosh(s) * hyper->axis_x[0] +
                                                   hyper->b * std::sinh(s) * hyper->axis_y[0]),
                              hyper->center[1] +
                                  hyper->branch * (hyper->a * std::cosh(s) * hyper->axis_x[1] +
                                                   hyper->b * std::sinh(s) * hyper->axis_y[1]),
                              hyper->center[2] +
                                  hyper->branch * (hyper->a * std::cosh(s) * hyper->axis_x[2] +
                                                   hyper->b * std::sinh(s) * hyper->axis_y[2])};
    });
    return out;
  }
  if (const auto* raw = std::get_if<levins_lib::RawLevinCurve>(&tc.geometry)) {
    const double t0 = tc.ParameterDomain[0];
    const double t1 = tc.ParameterDomain[1];
    sample(256, [&](double t) {
      const auto p = levins_lib::EvaluateLevinCurve(*raw, t0 + t * (t1 - t0));
      return p.value_or(levins_lib::Vec3{0.0, 0.0, 0.0});
    });
    return out;
  }
  const auto* sampled = std::get_if<levins_lib::SampledCurveData>(&tc.geometry);
  if (sampled != nullptr) {
    for (const auto& p : sampled->points) push(p);
    if (sampled->is_periodic && sampled->points.size() > 2) {
      out.push_back(out.front());
    }
  }
  return out;
}

Transform BuildTransform(const Camera& cam, int width, int height) {
  Transform t;
  const double yaw = cam.yaw_deg * kPi / 180.0;
  const double pitch = cam.pitch_deg * kPi / 180.0;
  const double cp = std::cos(pitch);
  const double eye[3] = {cam.target[0] + cam.distance * cp * std::cos(yaw),
                         cam.target[1] + cam.distance * cp * std::sin(yaw),
                         cam.target[2] + cam.distance * std::sin(pitch)};
  double f[3] = {cam.target[0] - eye[0], cam.target[1] - eye[1], cam.target[2] - eye[2]};
  const double fl = std::sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]);
  f[0] /= fl;
  f[1] /= fl;
  f[2] /= fl;
  const double upw[3] = {0.0, 0.0, 1.0};
  double r[3] = {f[1] * upw[2] - f[2] * upw[1], f[2] * upw[0] - f[0] * upw[2],
                 f[0] * upw[1] - f[1] * upw[0]};
  const double rl = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
  r[0] /= rl;
  r[1] /= rl;
  r[2] /= rl;
  const double u[3] = {r[1] * f[2] - r[2] * f[1], r[2] * f[0] - r[0] * f[2],
                       r[0] * f[1] - r[1] * f[0]};
  const double aspect = (height > 0) ? static_cast<double>(width) / height : 1.0;
  // Column-major GL matrices; view row 3 holds -fwd because GL cameras
  // look down -Z.
  const double fov = 45.0 * kPi / 180.0;
  const double near_z = 0.01;
  const double far_z = 5000.0;
  const double tan_half = std::tan(0.5 * fov);
  float view[16] = {static_cast<float>(r[0]), static_cast<float>(u[0]),
                    static_cast<float>(-f[0]), 0.0f,
                    static_cast<float>(r[1]), static_cast<float>(u[1]),
                    static_cast<float>(-f[1]), 0.0f,
                    static_cast<float>(r[2]), static_cast<float>(u[2]),
                    static_cast<float>(-f[2]), 0.0f,
                    0.0f, 0.0f, 0.0f, 1.0f};
  const double tx = -(r[0] * eye[0] + r[1] * eye[1] + r[2] * eye[2]);
  const double ty = -(u[0] * eye[0] + u[1] * eye[1] + u[2] * eye[2]);
  const double tz = (f[0] * eye[0] + f[1] * eye[1] + f[2] * eye[2]);
  view[12] = static_cast<float>(tx);
  view[13] = static_cast<float>(ty);
  view[14] = static_cast<float>(tz);
  float proj[16] = {static_cast<float>(1.0 / (aspect * tan_half)), 0.0f, 0.0f, 0.0f,
                    0.0f, static_cast<float>(1.0 / tan_half), 0.0f, 0.0f,
                    0.0f, 0.0f,
                    static_cast<float>(-(far_z + near_z) / (far_z - near_z)), -1.0f,
                    0.0f, 0.0f,
                    static_cast<float>(-2.0 * far_z * near_z / (far_z - near_z)), 0.0f};
  for (int c2 = 0; c2 < 4; ++c2) {
    for (int rw = 0; rw < 4; ++rw) {
      float acc = 0.0f;
      for (int k = 0; k < 4; ++k)
        acc += proj[k * 4 + rw] * view[c2 * 4 + k];
      t.mvp[c2 * 4 + rw] = acc;
    }
  }
  for (int i = 0; i < 16; ++i) {
    t.view[i] = view[i];
    t.proj[i] = proj[i];
  }
  for (int i = 0; i < 3; ++i) {
    t.eye[i] = static_cast<float>(eye[i]);
    t.right[i] = static_cast<float>(r[i]);
    t.up[i] = static_cast<float>(u[i]);
    t.fwd[i] = static_cast<float>(f[i]);
  }
  t.fov_tan_half = static_cast<float>(tan_half);
  t.aspect = static_cast<float>(aspect);
  return t;
}

}  // namespace demo
