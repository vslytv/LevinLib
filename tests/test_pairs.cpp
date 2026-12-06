// =============================================================================
// levins_lib — the "swapping surfaces does not change the result" property:
// 10 quadric pair types x 10 deterministic scenarios. All scenes are given
// by explicit fixtures, no random values: each scene's parameters are pure
// functions of the scenario index.
// =============================================================================
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "levin_curves.h"
#include "levin_intersector.h"
#include "levin_surfaces.h"

namespace levins_lib {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 6.283185307179586476925286766559;

Vec3 Cross(const Vec3& a, const Vec3& b) {
  return { a[1] * b[2] - a[2] * b[1],
           a[2] * b[0] - a[0] * b[2],
           a[0] * b[1] - a[1] * b[0] };
}

double Dot(const Vec3& a, const Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

Vec3 Add(const Vec3& a, const Vec3& b) {
  return { a[0] + b[0], a[1] + b[1], a[2] + b[2] };
}

Vec3 Scale(const Vec3& a, double s) {
  return { a[0] * s, a[1] * s, a[2] * s };
}

double Norm(const Vec3& a) {
  return std::sqrt(Dot(a, a));
}

Vec3 Normalized(const Vec3& a) {
  return Scale(a, 1.0 / Norm(a));
}

Vec3 Rodrigues(const Vec3& v, const Vec3& axis, double angle) {
  const Vec3 k = Normalized(axis);
  const Vec3 kv = Scale(k, Dot(k, v));
  const Vec3 kxv = Cross(k, v);
  return Add(Add(kv, Scale(Add(v, Scale(kv, -1.0)), std::cos(angle))),
             Scale(kxv, std::sin(angle)));
}

// Eight fixed directions: a deterministic scatter of axes.
const Vec3& Axis(int k) {
  static const Vec3 axes[8] = {
      Normalized(Vec3{1.0, 2.0, 3.0}),
      Normalized(Vec3{-1.0, 3.0, 1.0}),
      Normalized(Vec3{2.0, -1.0, 3.0}),
      Normalized(Vec3{3.0, 1.0, -2.0}),
      Normalized(Vec3{-2.0, -3.0, -1.0}),
      Normalized(Vec3{1.0, -3.0, 2.0}),
      Normalized(Vec3{3.0, -2.0, 1.0}),
      Normalized(Vec3{-1.0, -1.0, 3.0}),
  };
  return axes[((k % 8) + 8) % 8];
}

double Angle(int k) {
  return 0.35 * static_cast<double>(k % 6);
}

LocalFrame Frame(int k, const Vec3& origin, const Vec3& axis_z) {
  const Vec3 az = Normalized(axis_z);
  const Vec3 raw = Rodrigues(Vec3{1.0, 0.0, 0.0}, Axis(k + 3), Angle(k + 2));
  const Vec3 ax = Normalized(Add(raw, Scale(az, -Dot(raw, az))));
  LocalFrame f;
  f.origin = origin;
  f.axis_x = ax;
  f.axis_y = Cross(az, ax);
  f.axis_z = az;
  return f;
}

Vec3 Origin(int k, int salt) {
  const int j = (k * 7 + salt * 3) % 9;
  return Vec3{-8.0 + 2.0 * static_cast<double>(j),
              -8.0 + 2.0 * static_cast<double>((j * 5 + 2) % 9),
              -8.0 + 2.0 * static_cast<double>((j * 7 + 4) % 9)};
}

double Radius(int k) {
  static const double radii[5] = {0.5, 1.0, 2.0, 4.0, 8.0};
  return radii[k % 5];
}

double HalfAngle(int k) {
  return 0.05 + 1.35 * static_cast<double>(k % 9) / 8.0;
}

Mat4 PlaneMatrix() {
  Mat4 m{};
  m(2, 3) = 0.5;
  m(3, 2) = 0.5;
  return m;
}

Mat4 SphereMatrix(double radius) {
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = 1.0;
  m(3, 3) = -radius * radius;
  return m;
}

Mat4 CylinderMatrix(double radius) {
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(3, 3) = -radius * radius;
  return m;
}

Mat4 ConeMatrix(double half_angle) {
  const double t = std::tan(half_angle);
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = -t * t;
  return m;
}

UVDomain LargePlaneUV() {
  UVDomain d;
  d.u_range = { -20.0, 20.0 };
  d.v_range = { -20.0, 20.0 };
  return d;
}

UVDomain FullSphereUV() {
  UVDomain d;
  d.u_range = { 0.0, kTwoPi };
  d.v_range = { -0.5 * kPi, 0.5 * kPi };
  d.u_periodic = true;
  return d;
}

UVDomain FullCylinderUV(double half_height) {
  UVDomain d;
  d.u_range = { 0.0, kTwoPi };
  d.u_periodic = true;
  d.v_range = { -half_height, half_height };
  return d;
}

UVDomain FullConeUV(double half_height) {
  UVDomain d;
  d.u_range = { 0.0, kTwoPi };
  d.u_periodic = true;
  d.v_range = { -half_height, half_height };
  return d;
}

// Partial window: deterministic fractions of the full range.
UVDomain PartialSphereUV(int k) {
  UVDomain d = FullSphereUV();
  const double u0 = kTwoPi * static_cast<double>(k % 8) / 8.0;
  d.u_range = { u0, u0 + 0.6 * kTwoPi };
  const double v0 = -0.5 * kPi + 0.15 * kPi * static_cast<double>(k % 4);
  d.v_range = { std::max(-0.5 * kPi, v0),
                std::min(0.5 * kPi, v0 + 0.5 * kPi) };
  return d;
}

UVDomain PartialCylinderUV(int k, double half_height) {
  UVDomain d = FullCylinderUV(half_height);
  const double u0 = kTwoPi * static_cast<double>(k % 8) / 8.0;
  d.u_range = { u0, u0 + 0.6 * kTwoPi };
  if (k % 2 == 1) d.v_range = { -half_height, 0.0 };
  return d;
}

UVDomain PartialConeUV(int k, double half_height) {
  UVDomain d = FullConeUV(half_height);
  const double u0 = kTwoPi * static_cast<double>((k + 1) % 8) / 8.0;
  d.u_range = { u0, u0 + 0.6 * kTwoPi };
  if (k % 3 == 0) d.v_range = { 0.0, half_height };
  return d;
}

UVDomain PlaneWindow(int k) {
  const double l = 2.0 + 4.0 * static_cast<double>(k % 5);
  UVDomain d;
  d.u_range = { -l, l };
  d.v_range = { -l, l };
  return d;
}

struct SurfaceSpec {
  QuadricSurface surface;
  UVDomain uv;
};

SurfaceSpec MakePlane(int k, const Vec3& origin, bool large_uv) {
  SurfaceSpec s;
  s.surface.type = SurfaceType::Plane;
  s.surface.matrix = PlaneMatrix();
  s.surface.frame = Frame(k + 1, origin, Axis(k + 5));
  s.uv = large_uv ? LargePlaneUV() : PlaneWindow(k);
  return s;
}

SurfaceSpec MakeSphere(int k, const Vec3& center, double radius, bool large_uv) {
  SurfaceSpec s;
  s.surface.type = SurfaceType::Sphere;
  s.surface.matrix = SphereMatrix(radius);
  s.surface.frame = Frame(k + 2, center, Axis(k + 6));
  s.surface.radius = radius;
  s.uv = large_uv ? FullSphereUV() : PartialSphereUV(k);
  return s;
}

SurfaceSpec MakeCylinder(int k, const Vec3& center, const Vec3& axis,
                         double radius, bool large_uv) {
  SurfaceSpec s;
  s.surface.type = SurfaceType::Cylinder;
  s.surface.matrix = CylinderMatrix(radius);
  s.surface.frame = Frame(k, center, axis);
  s.surface.radius = radius;
  const double h = 2.0 + 3.0 * static_cast<double>(k % 4);
  s.uv = large_uv ? FullCylinderUV(20.0) : PartialCylinderUV(k, h);
  return s;
}

SurfaceSpec MakeCone(int k, const Vec3& apex, const Vec3& axis,
                     double half_angle, bool large_uv) {
  SurfaceSpec s;
  s.surface.type = SurfaceType::Cone;
  s.surface.matrix = ConeMatrix(half_angle);
  s.surface.frame = Frame(k, apex, axis);
  s.surface.radius = 1.0;
  s.surface.cone_half_angle = half_angle;
  const double h = 2.0 + 3.0 * static_cast<double>(k % 4);
  s.uv = large_uv ? FullConeUV(20.0) : PartialConeUV(k, h);
  return s;
}

SurfaceSpec FreeSurface(SurfaceType type, int k, int salt) {
  const Vec3 origin = Origin(k, salt);
  switch (type) {
    case SurfaceType::Plane:
      return MakePlane(k, origin, false);
    case SurfaceType::Sphere:
      return MakeSphere(k, origin, Radius(k + salt), false);
    case SurfaceType::Cylinder:
      return MakeCylinder(k, origin, Axis(k + salt + 1), Radius(k + salt), false);
    case SurfaceType::Cone:
      return MakeCone(k, origin, Axis(k + salt + 2), HalfAngle(k + salt), false);
  }
  return MakePlane(k, origin, false);
}

SurfaceSpec SurfaceThrough(SurfaceType type, int k, const Vec3& p) {
  switch (type) {
    case SurfaceType::Plane:
      return MakePlane(k, p, true);
    case SurfaceType::Sphere: {
      const double r = Radius(k + 1);
      return MakeSphere(k, Add(p, Scale(Axis(k), -r)), r, true);
    }
    case SurfaceType::Cylinder: {
      const Vec3 axis = Axis(k + 4);
      const Vec3 raw = Rodrigues(Vec3{0.0, 1.0, 0.0}, Axis(k + 1), Angle(k));
      const Vec3 u = Normalized(Add(raw, Scale(axis, -Dot(raw, axis))));
      const double r = Radius(k + 2);
      return MakeCylinder(k, Add(p, Scale(u, -r)), axis, r, true);
    }
    case SurfaceType::Cone: {
      const Vec3 axis = Axis(k + 5);
      const Vec3 raw = Rodrigues(Vec3{0.0, 1.0, 0.0}, Axis(k + 2), Angle(k + 1));
      const Vec3 u = Normalized(Add(raw, Scale(axis, -Dot(raw, axis))));
      const double alpha = HalfAngle(k + 3);
      const double t = 1.0 + static_cast<double>(k % 6);
      const Vec3 g = Add(Scale(axis, std::cos(alpha)), Scale(u, std::sin(alpha)));
      return MakeCone(k, Add(p, Scale(g, -t)), axis, alpha, true);
    }
  }
  return MakePlane(k, p, true);
}

std::pair<SurfaceSpec, SurfaceSpec> TangentPlanePlane(int k) {
  const Vec3 origin = Origin(k, 1);
  SurfaceSpec a = MakePlane(k, origin, true);
  SurfaceSpec b = a;
  for (int i = 0; i < 16; ++i) b.surface.matrix.data[i] *= 2.0;
  return { a, b };
}

std::pair<SurfaceSpec, SurfaceSpec> TangentPlaneSphere(int k) {
  const Vec3 center = Origin(k, 2);
  const double r = Radius(k + 1);
  const Vec3 n = Axis(k);
  SurfaceSpec sphere = MakeSphere(k, center, r, true);
  SurfaceSpec plane = MakePlane(k, Add(center, Scale(n, r)), true);
  plane.surface.frame = Frame(k, Add(center, Scale(n, r)), n);
  return { plane, sphere };
}

std::pair<SurfaceSpec, SurfaceSpec> TangentPlaneCylinder(int k) {
  const Vec3 center = Origin(k, 3);
  const Vec3 axis = Axis(k + 4);
  const double r = Radius(k + 2);
  const Vec3 raw = Rodrigues(Vec3{0.0, 1.0, 0.0}, Axis(k + 1), Angle(k));
  const Vec3 n = Normalized(Add(raw, Scale(axis, -Dot(raw, axis))));
  SurfaceSpec cylinder = MakeCylinder(k, center, axis, r, true);
  SurfaceSpec plane = MakePlane(k, Add(center, Scale(n, r)), true);
  plane.surface.frame = Frame(k + 1, Add(center, Scale(n, r)), n);
  return { plane, cylinder };
}

std::pair<SurfaceSpec, SurfaceSpec> TangentPlaneCone(int k) {
  const Vec3 apex = Origin(k, 4);
  const Vec3 axis = Axis(k + 5);
  const double alpha = HalfAngle(k + 1);
  const Vec3 raw = Rodrigues(Vec3{0.0, 1.0, 0.0}, Axis(k + 2), Angle(k + 1));
  const Vec3 u = Normalized(Add(raw, Scale(axis, -Dot(raw, axis))));
  const Vec3 n = Add(Scale(u, std::cos(alpha)), Scale(axis, -std::sin(alpha)));
  SurfaceSpec cone = MakeCone(k, apex, axis, alpha, true);
  SurfaceSpec plane = MakePlane(k, apex, true);
  plane.surface.frame = Frame(k + 2, apex, n);
  return { plane, cone };
}

std::pair<SurfaceSpec, SurfaceSpec> TangentSphereSphere(int k) {
  const Vec3 c1 = Origin(k, 5);
  const double r1 = Radius(k);
  const double r2 = Radius(k + 3);
  SurfaceSpec a = MakeSphere(k, c1, r1, true);
  SurfaceSpec b = MakeSphere(k + 1, Add(c1, Scale(Axis(k), r1 + r2)), r2, true);
  return { a, b };
}

std::pair<SurfaceSpec, SurfaceSpec> TangentSphereCylinder(int k) {
  const Vec3 center = Origin(k, 6);
  const Vec3 axis = Axis(k + 6);
  const double R = Radius(k + 1);
  const double r = Radius(k + 4);
  const Vec3 raw = Rodrigues(Vec3{0.0, 1.0, 0.0}, Axis(k + 2), Angle(k));
  const Vec3 u = Normalized(Add(raw, Scale(axis, -Dot(raw, axis))));
  const Vec3 p = Add(center, Scale(u, R));
  SurfaceSpec cylinder = MakeCylinder(k, center, axis, R, true);
  SurfaceSpec sphere = MakeSphere(k + 1, Add(p, Scale(u, r)), r, true);
  return { sphere, cylinder };
}

std::pair<SurfaceSpec, SurfaceSpec> TangentSphereCone(int k) {
  const Vec3 apex = Origin(k, 7);
  const Vec3 axis = Axis(k + 7);
  const double alpha = HalfAngle(k + 2);
  const double h = 1.0 + static_cast<double>(k % 6);
  const double r = h * std::sin(alpha);
  SurfaceSpec cone = MakeCone(k, apex, axis, alpha, true);
  SurfaceSpec sphere = MakeSphere(k + 2, Add(apex, Scale(axis, h)), r, true);
  return { sphere, cone };
}

std::pair<SurfaceSpec, SurfaceSpec> TangentCylinderCylinder(int k) {
  const Vec3 c1 = Origin(k, 8);
  const Vec3 axis = Axis(k);
  const double r1 = Radius(k + 1);
  const double r2 = Radius(k + 4);
  const Vec3 raw = Rodrigues(Vec3{0.0, 1.0, 0.0}, Axis(k + 3), Angle(k + 1));
  const Vec3 u = Normalized(Add(raw, Scale(axis, -Dot(raw, axis))));
  SurfaceSpec a = MakeCylinder(k, c1, axis, r1, true);
  SurfaceSpec b = MakeCylinder(k + 1, Add(c1, Scale(u, r1 + r2)), axis, r2, true);
  return { a, b };
}

std::pair<SurfaceSpec, SurfaceSpec> TangentCylinderCone(int k) {
  const Vec3 apex = Origin(k, 9);
  const Vec3 axis = Axis(k + 1);
  const double alpha = HalfAngle(k + 3);
  const double t = 1.0 + static_cast<double>(k % 6);
  const double R = Radius(k + 2);
  const Vec3 raw = Rodrigues(Vec3{0.0, 1.0, 0.0}, Axis(k + 4), Angle(k));
  const Vec3 u = Normalized(Add(raw, Scale(axis, -Dot(raw, axis))));
  const Vec3 g = Add(Scale(axis, std::cos(alpha)), Scale(u, std::sin(alpha)));
  const Vec3 n = Add(Scale(u, std::cos(alpha)), Scale(axis, -std::sin(alpha)));
  const Vec3 center = Add(Add(apex, Scale(g, t)), Scale(n, R));
  SurfaceSpec cone = MakeCone(k, apex, axis, alpha, true);
  SurfaceSpec cylinder = MakeCylinder(k + 1, center, g, R, true);
  return { cylinder, cone };
}

std::pair<SurfaceSpec, SurfaceSpec> TangentConeCone(int k) {
  const Vec3 apex = Origin(k, 10);
  const Vec3 axis = Axis(k + 2);
  const double a1 = 0.1 + 0.3 * static_cast<double>(k % 3);
  const double a2 = 0.8 + 0.25 * static_cast<double>(k % 3);
  SurfaceSpec a = MakeCone(k, apex, axis, a1, true);
  SurfaceSpec b = MakeCone(k + 1, apex, axis, a2, true);
  return { a, b };
}

std::pair<SurfaceSpec, SurfaceSpec> TangentPair(SurfaceType a, SurfaceType b,
                                                int k) {
  if (a == SurfaceType::Plane && b == SurfaceType::Plane) return TangentPlanePlane(k);
  if (a == SurfaceType::Plane && b == SurfaceType::Sphere) return TangentPlaneSphere(k);
  if (a == SurfaceType::Plane && b == SurfaceType::Cylinder) return TangentPlaneCylinder(k);
  if (a == SurfaceType::Plane && b == SurfaceType::Cone) return TangentPlaneCone(k);
  if (a == SurfaceType::Sphere && b == SurfaceType::Sphere) return TangentSphereSphere(k);
  if (a == SurfaceType::Sphere && b == SurfaceType::Cylinder) return TangentSphereCylinder(k);
  if (a == SurfaceType::Sphere && b == SurfaceType::Cone) return TangentSphereCone(k);
  if (a == SurfaceType::Cylinder && b == SurfaceType::Cylinder) return TangentCylinderCylinder(k);
  if (a == SurfaceType::Cylinder && b == SurfaceType::Cone) return TangentCylinderCone(k);
  return TangentConeCone(k);
}

IntersectionInput MakeInput(SurfaceType a, SurfaceType b, int k) {
  IntersectionInput in;
  if (k <= 5) {
    const SurfaceSpec sa = FreeSurface(a, k, 1);
    const SurfaceSpec sb = FreeSurface(b, k, 2);
    in.surface1 = sa.surface;
    in.surface2 = sb.surface;
    in.uv1 = sa.uv;
    in.uv2 = sb.uv;
  }
  else if (k <= 7) {
    const Vec3 p = Origin(k, 11);
    const SurfaceSpec sa = SurfaceThrough(a, k, p);
    const SurfaceSpec sb = SurfaceThrough(b, k + 1, p);
    in.surface1 = sa.surface;
    in.surface2 = sb.surface;
    in.uv1 = sa.uv;
    in.uv2 = sb.uv;
  }
  else {
    std::pair<SurfaceSpec, SurfaceSpec> pair = TangentPair(a, b, k);
    if (k == 8) {
      const double size = std::max({ pair.first.surface.CharacteristicSize(),
                                     pair.second.surface.CharacteristicSize(),
                                     1e-3 });
      const double eps = 1e-5 * size;
      pair.first.surface.frame.origin =
          Add(pair.first.surface.frame.origin, Scale(Axis(k), eps));
    }
    in.surface1 = pair.first.surface;
    in.surface2 = pair.second.surface;
    in.uv1 = pair.first.uv;
    in.uv2 = pair.second.uv;
  }
  return in;
}

SolverConfig MakeConfig(int k) {
  SolverConfig c;
  c.trim_by_uv = true;
  c.tolerance_mode = ToleranceMode::Relaxed;
  c.relative_tolerance = 1e-9;
  if (k <= 3 || k == 8) {
    c.absolute_tolerance = 1e-6;
    c.sample_min_count = 24;
    c.sample_max_count = 256;
    c.recognize_analytic = false;
  }
  else if (k <= 7) {
    c.absolute_tolerance = 1e-7;
    c.sample_min_count = 32;
    c.sample_max_count = 512;
    c.recognize_analytic = true;
  }
  else {
    c.absolute_tolerance = 1e-9;
    c.sample_min_count = 48;
    c.sample_max_count = 512;
    c.recognize_analytic = true;
  }
  return c;
}

IntersectionInput SwapInput(const IntersectionInput& in) {
  IntersectionInput s = in;
  std::swap(s.surface1, s.surface2);
  std::swap(s.uv1, s.uv2);
  return s;
}

double PointOnSurfaceError(const QuadricSurface& surface, const Vec3& p) {
  const Vec3 d{ p[0] - surface.frame.origin[0], p[1] - surface.frame.origin[1],
                p[2] - surface.frame.origin[2] };
  const double x = Dot(d, surface.frame.axis_x);
  const double y = Dot(d, surface.frame.axis_y);
  const double z = Dot(d, surface.frame.axis_z);
  const Mat4& m = surface.matrix;
  const double f = m(0, 0) * x * x + m(1, 1) * y * y + m(2, 2) * z * z +
                   2.0 * (m(0, 1) * x * y + m(0, 2) * x * z + m(1, 2) * y * z) +
                   2.0 * (m(0, 3) * x + m(1, 3) * y + m(2, 3) * z) + m(3, 3);
  const double gx = 2.0 * (m(0, 0) * x + m(0, 1) * y + m(0, 2) * z + m(0, 3));
  const double gy = 2.0 * (m(0, 1) * x + m(1, 1) * y + m(1, 2) * z + m(1, 3));
  const double gz = 2.0 * (m(0, 2) * x + m(1, 2) * y + m(2, 2) * z + m(2, 3));
  const double g = std::sqrt(gx * gx + gy * gy + gz * gz);
  if (!(g > 0.0)) return std::numeric_limits<double>::infinity();
  return std::abs(f) / g;
}

double AlgebraicResidual(const QuadricSurface& surface, const Vec3& p) {
  const Vec3 d{ p[0] - surface.frame.origin[0], p[1] - surface.frame.origin[1],
                p[2] - surface.frame.origin[2] };
  const double x = Dot(d, surface.frame.axis_x);
  const double y = Dot(d, surface.frame.axis_y);
  const double z = Dot(d, surface.frame.axis_z);
  const Mat4& m = surface.matrix;
  const double f = m(0, 0) * x * x + m(1, 1) * y * y + m(2, 2) * z * z +
                   2.0 * (m(0, 1) * x * y + m(0, 2) * x * z + m(1, 2) * y * z) +
                   2.0 * (m(0, 3) * x + m(1, 3) * y + m(2, 3) * z) + m(3, 3);
  double scale = 1.0;
  for (int i = 0; i < 16; ++i) scale = std::max(scale, std::abs(m.data[i]));
  const double den = scale * std::max(1.0, x * x + y * y + z * z);
  return std::abs(f) / den;
}

struct SampledCurve {
  std::vector<Vec3> points;
  bool closed = false;
};

std::vector<Vec3> SampleAnalytic(const CurveGeometry& g, const Vec2& domain, int n) {
  std::vector<Vec3> out;
  out.reserve(static_cast<size_t>(n));
  const double t0 = domain[0];
  const double t1 = domain[1];
  const double span = t1 - t0;
  if (!(span > 0.0)) return out;

  auto canonical_axis = [](Vec3 axis) {
    for (int i = 0; i < 3; ++i) {
      if (std::abs(axis[i]) > 1e-12) {
        if (axis[i] < 0.0) { axis[0] = -axis[0]; axis[1] = -axis[1]; axis[2] = -axis[2]; }
        break;
      }
    }
    return axis;
  };

  for (int i = 0; i < n; ++i) {
    const double t = t0 + span * static_cast<double>(i) / static_cast<double>(n - 1);
    if (const auto* line = std::get_if<LineData>(&g)) {
      Vec3 dir = canonical_axis(line->direction);
      const Vec3 p0 = Add(line->origin, Scale(line->direction, t0));
      const Vec3 p1 = Add(line->origin, Scale(line->direction, t1));
      const double d = Dot(line->origin, dir);
      const Vec3 origin = Add(line->origin, Scale(dir, -d));
      double a = Dot(Add(p0, Scale(origin, -1.0)), dir);
      double b = Dot(Add(p1, Scale(origin, -1.0)), dir);
      if (a > b) std::swap(a, b);
      const double tt = a + (b - a) * static_cast<double>(i) / static_cast<double>(n - 1);
      out.push_back(Add(origin, Scale(dir, tt)));
    }
    else if (const auto* circle = std::get_if<CircleData>(&g)) {
      const Vec3 nrm = canonical_axis(circle->normal);
      const Vec3 ref = (std::abs(nrm[0]) < 0.9) ? Vec3{ 1.0, 0.0, 0.0 } : Vec3{ 0.0, 1.0, 0.0 };
      Vec3 u = Cross(nrm, ref);
      const double un = std::sqrt(Dot(u, u));
      if (un > 1e-12) u = Scale(u, 1.0 / un);
      const Vec3 v = Cross(nrm, u);
      out.push_back(Add(circle->center, Add(Scale(u, circle->radius * std::cos(t)),
                                            Scale(v, circle->radius * std::sin(t)))));
    }
    else if (const auto* ellipse = std::get_if<EllipseData>(&g)) {
      Vec3 major = ellipse->axis_x;
      Vec3 minor = ellipse->axis_y;
      double rmajor = ellipse->radius_x;
      double rminor = ellipse->radius_y;
      if (rmajor < rminor) {
        std::swap(major, minor);
        std::swap(rmajor, rminor);
      }
      major = canonical_axis(major);
      minor = canonical_axis(minor);
      out.push_back(Add(ellipse->center,
          Add(Scale(major, rmajor * std::cos(t)), Scale(minor, rminor * std::sin(t)))));
    }
    else if (const auto* parabola = std::get_if<ParabolaData>(&g)) {
      Vec3 ax = canonical_axis(parabola->axis_x);
      Vec3 ay = canonical_axis(parabola->axis_y);
      double a = parabola->a;
      if (Dot(ay, parabola->axis_y) < 0.0) a = -a;
      out.push_back(Add(parabola->origin, Add(Scale(ax, t), Scale(ay, a * t * t))));
    }
    else if (const auto* hyperbola = std::get_if<HyperbolaData>(&g)) {
      Vec3 ax = canonical_axis(hyperbola->axis_x);
      Vec3 ay = canonical_axis(hyperbola->axis_y);
      double branch = hyperbola->branch;
      if (Dot(ax, hyperbola->axis_x) < 0.0) branch = -branch;
      out.push_back(Add(hyperbola->center,
          Add(Scale(ax, branch * hyperbola->a * std::cosh(t)),
              Scale(ay, hyperbola->b * std::sinh(t)))));
    }
    else if (const auto* sampled = std::get_if<SampledCurveData>(&g)) {
      if (sampled->points.empty()) return out;
      const size_t idx = static_cast<size_t>(i) * (sampled->points.size() - 1) /
                         static_cast<size_t>(std::max(1, n - 1));
      out.push_back(sampled->points[std::min(idx, sampled->points.size() - 1)]);
    }
    else if (const auto* raw = std::get_if<RawLevinCurve>(&g)) {
      const auto p = EvaluateLevinCurve(*raw, t);
      if (p) out.push_back(*p);
    }
  }
  return out;
}

std::vector<SampledCurve> SampleOutput(const IntersectionOutput& out, int n = 64) {
  std::vector<SampledCurve> curves;
  for (const auto& tc : out.curves) {
    SampledCurve sc;
    if (const auto* sampled = std::get_if<SampledCurveData>(&tc.geometry)) {
      sc.points = sampled->points;
      sc.closed = sampled->is_periodic;
      if (sc.points.size() > static_cast<size_t>(n)) {
        std::vector<Vec3> reduced;
        reduced.reserve(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
          const size_t idx = static_cast<size_t>(i) * (sc.points.size() - 1) /
                             static_cast<size_t>(n - 1);
          reduced.push_back(sc.points[idx]);
        }
        sc.points = std::move(reduced);
      }
    }
    else {
      Vec2 domain = tc.ParameterDomain;
      if (tc.IsClosed()) domain = { 0.0, kTwoPi };
      if (!(domain[1] > domain[0])) domain = { -1.0, 1.0 };
      sc.points = SampleAnalytic(tc.geometry, domain, n);
      sc.closed = tc.IsClosed();
    }
    if (!sc.points.empty()) curves.push_back(std::move(sc));
  }
  return curves;
}

double PointSegmentDistance(const Vec3& p, const Vec3& a, const Vec3& b) {
  const Vec3 ab{ b[0] - a[0], b[1] - a[1], b[2] - a[2] };
  const double l2 = Dot(ab, ab);
  if (l2 < 1e-300) {
    const Vec3 d{ p[0] - a[0], p[1] - a[1], p[2] - a[2] };
    return std::sqrt(Dot(d, d));
  }
  double t = Dot(Vec3{ p[0] - a[0], p[1] - a[1], p[2] - a[2] }, ab) / l2;
  t = std::min(std::max(t, 0.0), 1.0);
  const Vec3 q{ a[0] + t * ab[0], a[1] + t * ab[1], a[2] + t * ab[2] };
  const Vec3 d{ p[0] - q[0], p[1] - q[1], p[2] - q[2] };
  return std::sqrt(Dot(d, d));
}

double OneSideHausdorff(const std::vector<SampledCurve>& a,
                        const std::vector<SampledCurve>& b) {
  if (a.empty()) return b.empty() ? 0.0 : std::numeric_limits<double>::infinity();
  if (b.empty()) return std::numeric_limits<double>::infinity();
  double worst = 0.0;
  for (const auto& ca : a) {
    for (const auto& p : ca.points) {
      double best = std::numeric_limits<double>::infinity();
      for (const auto& cb : b) {
        if (cb.points.size() == 1) {
          const Vec3 d{ p[0] - cb.points[0][0], p[1] - cb.points[0][1],
                        p[2] - cb.points[0][2] };
          best = std::min(best, std::sqrt(Dot(d, d)));
        }
        else {
          for (size_t i = 1; i < cb.points.size(); ++i)
            best = std::min(best, PointSegmentDistance(p, cb.points[i - 1], cb.points[i]));
          if (cb.closed && cb.points.size() > 2)
            best = std::min(best, PointSegmentDistance(p, cb.points.back(), cb.points.front()));
        }
      }
      worst = std::max(worst, best);
    }
  }
  return worst;
}

double CurveSetHausdorff(const std::vector<SampledCurve>& a,
                         const std::vector<SampledCurve>& b) {
  return std::max(OneSideHausdorff(a, b), OneSideHausdorff(b, a));
}

double PointSetHausdorff(const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
  if (a.empty()) return b.empty() ? 0.0 : std::numeric_limits<double>::infinity();
  if (b.empty()) return std::numeric_limits<double>::infinity();
  double worst = 0.0;
  for (const auto& p : a) {
    double best = std::numeric_limits<double>::infinity();
    for (const auto& q : b) {
      const Vec3 d{ p[0] - q[0], p[1] - q[1], p[2] - q[2] };
      best = std::min(best, std::sqrt(Dot(d, d)));
    }
    worst = std::max(worst, best);
  }
  for (const auto& p : b) {
    double best = std::numeric_limits<double>::infinity();
    for (const auto& q : a) {
      const Vec3 d{ p[0] - q[0], p[1] - q[1], p[2] - q[2] };
      best = std::min(best, std::sqrt(Dot(d, d)));
    }
    worst = std::max(worst, best);
  }
  return worst;
}

void ExpectOutputConsistent(const IntersectionInput& in, const IntersectionOutput& out,
                            const SolverConfig& cfg) {
  EXPECT_TRUE(out.status == ErrorCode::Success ||
              out.status == ErrorCode::NoIntersection ||
              out.status == ErrorCode::SurfacesCoincident ||
              out.status == ErrorCode::ToleranceNotMet ||
              out.status == ErrorCode::IllConditioned);
  EXPECT_TRUE(std::isfinite(out.achieved_error));
  EXPECT_GE(out.achieved_error, 0.0);
  EXPECT_GE(out.scale_ratio, 1.0);
  EXPECT_GE(out.condition, 1.0);

  if (out.status == ErrorCode::NoIntersection) {
    EXPECT_TRUE(out.curves.empty());
    EXPECT_TRUE(out.singular_points.empty());
  }
  if (out.status == ErrorCode::SurfacesCoincident) {
    EXPECT_TRUE(out.is_overlapped);
  }
  if (out.status == ErrorCode::Success) {
    EXPECT_TRUE(!out.curves.empty() || !out.singular_points.empty());
  }

  const double tol = std::max(10.0 * cfg.absolute_tolerance,
                              1e-7 * std::max(1.0, out.characteristic_length));
  for (const auto& tc : out.curves) {
    const auto curves = SampleOutput(IntersectionOutput{ ErrorCode::Success, { tc }, {}, 0.0, false });
    for (const auto& c : curves) {
      for (const auto& p : c.points) {
        EXPECT_TRUE(std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]));
        EXPECT_LE(PointOnSurfaceError(in.surface1, p), tol);
        EXPECT_LE(PointOnSurfaceError(in.surface2, p), tol);
      }
    }
  }
  for (const auto& p : out.singular_points) {
    EXPECT_TRUE(std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]));
    EXPECT_LE(AlgebraicResidual(in.surface1, p), 1e-6);
    EXPECT_LE(AlgebraicResidual(in.surface2, p), 1e-6);
  }
}

void ExpectSwapInvariant(const IntersectionOutput& a, const IntersectionOutput& b,
                         const SolverConfig& cfg) {
  EXPECT_EQ(a.status, b.status);
  EXPECT_EQ(a.is_overlapped, b.is_overlapped);
  EXPECT_EQ(a.curves.size(), b.curves.size());
  EXPECT_EQ(a.singular_points.size(), b.singular_points.size());

  bool all_analytic = true;
  for (const auto& c : a.curves)
    if (!c.IsAnalytic()) all_analytic = false;
  for (const auto& c : b.curves)
    if (!c.IsAnalytic()) all_analytic = false;
  const double lref = std::max(1.0, std::max(a.characteristic_length, b.characteristic_length));
  const double tol = all_analytic
      ? std::max(10.0 * cfg.absolute_tolerance, 1e-8 * lref)
      : std::max(10.0 * cfg.absolute_tolerance, 1e-3 * lref);
  EXPECT_LE(CurveSetHausdorff(SampleOutput(a), SampleOutput(b)), tol);
  EXPECT_LE(PointSetHausdorff(a.singular_points, b.singular_points), tol);
  EXPECT_NEAR(a.scale_ratio, b.scale_ratio, 1e-9 * std::max(1.0, a.scale_ratio));
  EXPECT_NEAR(a.characteristic_length, b.characteristic_length,
              1e-9 * std::max(1.0, a.characteristic_length));
}

struct PairCase {
  SurfaceType a;
  SurfaceType b;
  const char* name;
};

const std::vector<PairCase>& Pairs() {
  static const std::vector<PairCase> pairs = {
    { SurfaceType::Plane, SurfaceType::Plane, "PlanePlane" },
    { SurfaceType::Plane, SurfaceType::Sphere, "PlaneSphere" },
    { SurfaceType::Plane, SurfaceType::Cylinder, "PlaneCylinder" },
    { SurfaceType::Plane, SurfaceType::Cone, "PlaneCone" },
    { SurfaceType::Sphere, SurfaceType::Sphere, "SphereSphere" },
    { SurfaceType::Sphere, SurfaceType::Cylinder, "SphereCylinder" },
    { SurfaceType::Sphere, SurfaceType::Cone, "SphereCone" },
    { SurfaceType::Cylinder, SurfaceType::Cylinder, "CylinderCylinder" },
    { SurfaceType::Cylinder, SurfaceType::Cone, "CylinderCone" },
    { SurfaceType::Cone, SurfaceType::Cone, "ConeCone" }
  };
  return pairs;
}

class PairPropertiesTest : public ::testing::TestWithParam<std::tuple<PairCase, int>> {};

TEST_P(PairPropertiesTest, SwapInvariant) {
  const PairCase pair = std::get<0>(GetParam());
  const int k = std::get<1>(GetParam());
  SCOPED_TRACE(std::string(pair.name) + " scenario=" + std::to_string(k));

  IntersectionInput in = MakeInput(pair.a, pair.b, k);
  SolverConfig cfg = MakeConfig(k);

  if (k == 3 || k == 5) {
    const double offset = (k == 3) ? 1e6 : 1e3;
    const Vec3 shift{ offset, -offset, offset };
    in.surface1.frame.origin = Add(in.surface1.frame.origin, shift);
    in.surface2.frame.origin = Add(in.surface2.frame.origin, shift);
    cfg.use_reference_origin = true;
    cfg.reference_origin = shift;
  }

  const IntersectionOutput out_ab = IntersectQuadrics(in, cfg);
  const IntersectionOutput out_ba = IntersectQuadrics(SwapInput(in), cfg);

  ExpectOutputConsistent(in, out_ab, cfg);
  ExpectOutputConsistent(SwapInput(in), out_ba, cfg);
  ExpectSwapInvariant(out_ab, out_ba, cfg);

  if (k == 6 || k == 7) {
    EXPECT_NE(out_ab.status, ErrorCode::NoIntersection)
        << "scenario " << k << " passes through a common point";
  }
}

INSTANTIATE_TEST_SUITE_P(
    AllPairs, PairPropertiesTest,
    ::testing::Combine(::testing::ValuesIn(Pairs()), ::testing::Range(0, 10)),
    [](const ::testing::TestParamInfo<std::tuple<PairCase, int>>& info) {
      return std::string(std::get<0>(info.param).name) + "_" +
             std::to_string(std::get<1>(info.param));
    });

}  // namespace
}  // namespace levins_lib
