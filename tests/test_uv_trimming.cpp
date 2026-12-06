// =============================================================================
// levins_lib — UV trimming tests: untrimmed/trimmed solver pairs, window
// semantics on periodic domains, angular vs linear UV tolerances
// =============================================================================
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "levin_internal.h"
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

Vec3 Sub(const Vec3& a, const Vec3& b) {
  return { a[0] - b[0], a[1] - b[1], a[2] - b[2] };
}

Vec3 Scale(const Vec3& a, double s) {
  return { a[0] * s, a[1] * s, a[2] * s };
}

Mat4 PlaneMatrix(double offset = 0.0) {
  Mat4 m{};
  m(2, 3) = 0.5;
  m(3, 2) = 0.5;
  m(3, 3) = -offset;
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

QuadricSurface Plane(double offset = 0.0) {
  QuadricSurface s;
  s.type = SurfaceType::Plane;
  s.matrix = PlaneMatrix(offset);
  s.frame = LocalFrame::identity();
  return s;
}

QuadricSurface Sphere(double radius, Vec3 center = { 0.0, 0.0, 0.0 }) {
  QuadricSurface s;
  s.type = SurfaceType::Sphere;
  s.matrix = SphereMatrix(radius);
  s.frame = LocalFrame::identity();
  s.frame.origin = center;
  s.radius = radius;
  return s;
}

QuadricSurface Cylinder(double radius, Vec3 center = { 0.0, 0.0, 0.0 }) {
  QuadricSurface s;
  s.type = SurfaceType::Cylinder;
  s.matrix = CylinderMatrix(radius);
  s.frame = LocalFrame::identity();
  s.frame.origin = center;
  s.radius = radius;
  return s;
}

QuadricSurface Cone(double half_angle, Vec3 apex = { 0.0, 0.0, 0.0 }) {
  QuadricSurface s;
  s.type = SurfaceType::Cone;
  s.matrix = ConeMatrix(half_angle);
  s.frame = LocalFrame::identity();
  s.frame.origin = apex;
  s.radius = 1.0;
  s.cone_half_angle = half_angle;
  return s;
}

UVDomain PlaneUV(double umin, double umax, double vmin, double vmax) {
  UVDomain d;
  d.u_range = { umin, umax };
  d.v_range = { vmin, vmax };
  return d;
}

UVDomain FullSphereUV() {
  UVDomain d;
  d.u_range = { 0.0, kTwoPi };
  d.v_range = { -0.5 * kPi, 0.5 * kPi };
  d.u_periodic = true;
  return d;
}

UVDomain FullCylinderUV(double h = 10.0) {
  UVDomain d;
  d.u_range = { 0.0, kTwoPi };
  d.v_range = { -h, h };
  d.u_periodic = true;
  return d;
}

UVDomain FullConeUV(double h = 3.0) {
  UVDomain d;
  d.u_range = { 0.0, kTwoPi };
  d.v_range = { -h, h };
  d.u_periodic = true;
  return d;
}

SolverConfig Config(double abs_tol = 1e-7, bool recognize = false) {
  SolverConfig c;
  c.absolute_tolerance = abs_tol;
  c.relative_tolerance = 1e-9;
  c.sample_min_count = 128;
  c.sample_max_count = 4096;
  c.recognize_analytic = recognize;
  c.trim_by_uv = true;
  return c;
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
  for (int i = 0; i < n; ++i) {
    const double t = t0 + span * static_cast<double>(i) / static_cast<double>(n - 1);
    if (const auto* line = std::get_if<LineData>(&g)) {
      out.push_back(Add(line->origin, Scale(line->direction, t)));
    }
    else if (const auto* circle = std::get_if<CircleData>(&g)) {
      const Vec3 ay = Cross(circle->normal, circle->axis_x);
      out.push_back(Add(circle->center, Add(Scale(circle->axis_x, circle->radius * std::cos(t)),
                                            Scale(ay, circle->radius * std::sin(t)))));
    }
    else if (const auto* ellipse = std::get_if<EllipseData>(&g)) {
      out.push_back(Add(ellipse->center,
          Add(Scale(ellipse->axis_x, ellipse->radius_x * std::cos(t)),
              Scale(ellipse->axis_y, ellipse->radius_y * std::sin(t)))));
    }
    else if (const auto* parabola = std::get_if<ParabolaData>(&g)) {
      out.push_back(Add(parabola->origin,
          Add(Scale(parabola->axis_x, t), Scale(parabola->axis_y, parabola->a * t * t))));
    }
    else if (const auto* hyperbola = std::get_if<HyperbolaData>(&g)) {
      out.push_back(Add(hyperbola->center,
          Add(Scale(hyperbola->axis_x, hyperbola->branch * hyperbola->a * std::cosh(t)),
              Scale(hyperbola->axis_y, hyperbola->b * std::sinh(t)))));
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

std::vector<SampledCurve> SampleOutput(const IntersectionOutput& out, int n = 256) {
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
  const Vec3 ab = Sub(b, a);
  const double l2 = Dot(ab, ab);
  if (l2 < 1e-300) {
    const Vec3 d = Sub(p, a);
    return std::sqrt(Dot(d, d));
  }
  double t = Dot(Sub(p, a), ab) / l2;
  t = std::min(std::max(t, 0.0), 1.0);
  const Vec3 q = Add(a, Scale(ab, t));
  const Vec3 d = Sub(p, q);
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
          const Vec3 d = Sub(p, cb.points[0]);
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

double TotalLength(const std::vector<SampledCurve>& curves) {
  double total = 0.0;
  for (const auto& c : curves) {
    for (size_t i = 1; i < c.points.size(); ++i) {
      const Vec3 d = Sub(c.points[i], c.points[i - 1]);
      total += std::sqrt(Dot(d, d));
    }
    if (c.closed && c.points.size() > 2) {
      const Vec3 d = Sub(c.points.front(), c.points.back());
      total += std::sqrt(Dot(d, d));
    }
  }
  return total;
}

double PointOnSurfaceError(const QuadricSurface& surface, const Vec3& p) {
  const Vec3 d = Sub(p, surface.frame.origin);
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

Vec2 SurfaceUV(const QuadricSurface& surface, const Vec3& p) {
  const Vec3 d = Sub(p, surface.frame.origin);
  const double x = Dot(d, surface.frame.axis_x);
  const double y = Dot(d, surface.frame.axis_y);
  const double z = Dot(d, surface.frame.axis_z);
  switch (surface.type) {
    case SurfaceType::Plane:
      return { x, y };
    case SurfaceType::Sphere: {
      const double u = std::atan2(y, x);
      const double v = std::asin(std::clamp(z / surface.radius, -1.0, 1.0));
      return { u, v };
    }
    case SurfaceType::Cylinder:
      return { std::atan2(y, x), z };
    case SurfaceType::Cone:
      return { std::atan2(y, x), z };
  }
  return { 0.0, 0.0 };
}

double WrapAngle(double u, const UVDomain& d) {
  if (!d.u_periodic) return u;
  double r = std::fmod(u - d.u_range[0], kTwoPi);
  if (r < 0.0) r += kTwoPi;
  return d.u_range[0] + r;
}

bool EndpointOnBoundary(const Vec3& p, const QuadricSurface& surface,
                        const UVDomain& d, double u_tol, double v_tol) {
  Vec2 uv = SurfaceUV(surface, p);
  const double u = WrapAngle(uv[0], d);
  const double du = std::min({ std::abs(u - d.u_range[0]), std::abs(u - d.u_range[1]),
      std::abs(u - d.u_range[0] - kTwoPi), std::abs(u - d.u_range[0] + kTwoPi),
      std::abs(u - d.u_range[1] - kTwoPi), std::abs(u - d.u_range[1] + kTwoPi) });
  const double dv = std::min(std::abs(uv[1] - d.v_range[0]), std::abs(uv[1] - d.v_range[1]));
  return du <= u_tol || dv <= v_tol;
}

bool ContainsUV(const UVDomain& d, double u, double v, double tol) {
  bool u_ok = false;
  if (d.u_periodic) {
    const double uw = WrapAngle(u, d);
    u_ok = (uw >= d.u_range[0] - tol && uw <= d.u_range[1] + tol) ||
           (uw - kTwoPi >= d.u_range[0] - tol && uw - kTwoPi <= d.u_range[1] + tol) ||
           (uw + kTwoPi >= d.u_range[0] - tol && uw + kTwoPi <= d.u_range[1] + tol);
  }
  else {
    u_ok = u >= d.u_range[0] - tol && u <= d.u_range[1] + tol;
  }
  bool v_ok = false;
  if (d.v_periodic) {
    const double vw = WrapAngle(v, UVDomain{ d.u_range, d.v_range, false, true });
    v_ok = (vw >= d.v_range[0] - tol && vw <= d.v_range[1] + tol) ||
           (vw - kTwoPi >= d.v_range[0] - tol && vw - kTwoPi <= d.v_range[1] + tol) ||
           (vw + kTwoPi >= d.v_range[0] - tol && vw + kTwoPi <= d.v_range[1] + tol);
  }
  else {
    v_ok = v >= d.v_range[0] - tol && v <= d.v_range[1] + tol;
  }
  return u_ok && v_ok;
}

void ExpectPointsInsideUV(const IntersectionInput& in,
                          const std::vector<SampledCurve>& curves,
                          double tol) {
  for (const auto& c : curves) {
    for (const auto& p : c.points) {
      const Vec2 uv1 = SurfaceUV(in.surface1, p);
      const Vec2 uv2 = SurfaceUV(in.surface2, p);
      EXPECT_TRUE(ContainsUV(in.uv1, uv1[0], uv1[1], tol));
      EXPECT_TRUE(ContainsUV(in.uv2, uv2[0], uv2[1], tol));
    }
  }
}

struct TrimResult {
  IntersectionOutput untrimmed;
  IntersectionOutput trimmed;
  std::vector<SampledCurve> u_curves;
  std::vector<SampledCurve> t_curves;
};

TrimResult RunTrim(const IntersectionInput& in, SolverConfig cfg) {
  TrimResult r;
  cfg.trim_by_uv = false;
  r.untrimmed = IntersectQuadrics(in, cfg);
  cfg.trim_by_uv = true;
  r.trimmed = IntersectQuadrics(in, cfg);
  r.u_curves = SampleOutput(r.untrimmed);
  r.t_curves = SampleOutput(r.trimmed);
  const double tol = std::max(5e-3, 10.0 * cfg.absolute_tolerance);
  ExpectPointsInsideUV(in, r.t_curves, tol);
  if (!r.t_curves.empty()) {
    EXPECT_LE(OneSideHausdorff(r.t_curves, r.u_curves),
              std::max(5e-2, 1e-5 * std::max(1.0, r.untrimmed.characteristic_length)));
  }
  return r;
}

void ExpectPointsOnBoth(const IntersectionInput& in, const std::vector<SampledCurve>& curves,
                        double tol) {
  for (const auto& c : curves) {
    for (const auto& p : c.points) {
      EXPECT_LE(PointOnSurfaceError(in.surface1, p), tol);
      EXPECT_LE(PointOnSurfaceError(in.surface2, p), tol);
    }
  }
}

void ExpectEndpointsOnCuttingSurface(const std::vector<SampledCurve>& curves,
                                     const QuadricSurface& surface, const UVDomain& uv,
                                     double u_tol, double v_tol) {
  for (const auto& c : curves) {
    if (c.closed || c.points.size() < 2) continue;
    EXPECT_TRUE(EndpointOnBoundary(c.points.front(), surface, uv, u_tol, v_tol));
    EXPECT_TRUE(EndpointOnBoundary(c.points.back(), surface, uv, u_tol, v_tol));
  }
}

IntersectionInput PlaneSphereInput(const UVDomain& plane_uv) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Sphere(1.0);
  in.uv1 = plane_uv;
  in.uv2 = FullSphereUV();
  return in;
}

UVDomain BoxUV(double umin, double umax, double vmin, double vmax) {
  UVDomain d;
  d.u_range = {umin, umax};
  d.v_range = {vmin, vmax};
  return d;
}

UVDomain PeriodicUV(double umin, double umax, double vmin, double vmax) {
  UVDomain d = BoxUV(umin, umax, vmin, vmax);
  d.u_periodic = true;
  return d;
}

QuadricSurface Cone45() {
  QuadricSurface s;
  s.type = SurfaceType::Cone;
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = -1.0;
  s.matrix = m;
  s.frame = LocalFrame::identity();
  s.radius = 1.0;
  s.cone_half_angle = 0.25 * kPi;
  return s;
}

TEST(UvTrimming, PlaneSphereHalfPlane) {
  IntersectionInput in = PlaneSphereInput(PlaneUV(-2.0, 0.0, -2.0, 2.0));
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_TRUE(r.u_curves.front().closed);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_FALSE(r.t_curves.front().closed);
  EXPECT_NEAR(TotalLength(r.u_curves), kTwoPi, 5e-3);
  EXPECT_NEAR(TotalLength(r.t_curves), kPi, 5e-3);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface1, in.uv1, 1e-3, 1e-3);
}

TEST(UvTrimming, PlaneSphereSphereHalfU) {
  IntersectionInput in = PlaneSphereInput(PlaneUV(-10.0, 10.0, -10.0, 10.0));
  in.uv2.u_range = { 0.0, kPi };
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_FALSE(r.t_curves.front().closed);
  EXPECT_NEAR(TotalLength(r.t_curves), kPi, 5e-3);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface2, in.uv2, 1e-3, 1e-3);
}

TEST(UvTrimming, PlaneCylinderEllipseQuarter) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  const double s = 1.0 / std::sqrt(2.0);
  in.surface1.frame.axis_x = { s, 0.0, s };
  in.surface1.frame.axis_y = { 0.0, 1.0, 0.0 };
  in.surface1.frame.axis_z = { -s, 0.0, s };
  in.uv1 = PlaneUV(0.0, std::sqrt(2.0), 0.0, 1.0);
  in.surface2 = Cylinder(1.0);
  in.uv2 = FullCylinderUV();
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_FALSE(r.t_curves.front().closed);
  EXPECT_NEAR(TotalLength(r.t_curves), 1.9101, 5e-3);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface1, in.uv1, 1e-3, 1e-3);
}

TEST(UvTrimming, CylinderPlaneTwoLinesV) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.axis_x = { 1.0, 0.0, 0.0 };
  in.surface1.frame.axis_y = { 0.0, 0.0, -1.0 };
  in.surface1.frame.axis_z = { 0.0, 1.0, 0.0 };
  in.uv1 = PlaneUV(-10.0, 10.0, -10.0, 10.0);
  in.surface2 = Cylinder(1.0);
  in.uv2 = FullCylinderUV(0.5);
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 2u);
  EXPECT_EQ(r.t_curves.size(), 2u);
  EXPECT_NEAR(TotalLength(r.t_curves), 2.0, 1e-6);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface2, in.uv2, 1e-3, 1e-3);
}

TEST(UvTrimming, CylinderPlaneTangentLineV) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.origin = { 1.0, 0.0, 0.0 };
  in.surface1.frame.axis_x = { 0.0, 1.0, 0.0 };
  in.surface1.frame.axis_y = { 0.0, 0.0, 1.0 };
  in.surface1.frame.axis_z = { 1.0, 0.0, 0.0 };
  in.uv1 = PlaneUV(-10.0, 10.0, -10.0, 10.0);
  in.surface2 = Cylinder(1.0);
  in.uv2 = FullCylinderUV(0.2);
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_NEAR(TotalLength(r.t_curves), 0.4, 1e-6);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface2, in.uv2, 1e-3, 1e-3);
}

TEST(UvTrimming, ConePlaneTwoBranchesOneNappe) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.origin = { 1.0, 0.0, 0.0 };
  in.surface1.frame.axis_x = { 0.0, 0.0, 1.0 };
  in.surface1.frame.axis_y = { 0.0, -1.0, 0.0 };
  in.surface1.frame.axis_z = { 1.0, 0.0, 0.0 };
  in.uv1 = PlaneUV(-10.0, 10.0, -10.0, 10.0);
  in.surface2 = Cone(0.25 * kPi);
  in.uv2 = FullConeUV(3.0);
  in.uv2.v_range = { 0.0, 3.0 };
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_GE(r.u_curves.size(), 1u);
  EXPECT_GT(r.t_curves.size(), 0u);
  EXPECT_LT(r.t_curves.size(), r.u_curves.size());
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  for (const auto& c : r.t_curves) {
    for (const auto& p : c.points) EXPECT_GE(p[2], -1e-6);
  }
}

TEST(UvTrimming, ConePlaneParabolaU) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.origin = { 0.0, 0.0, 1.0 };
  const double s = 1.0 / std::sqrt(2.0);
  in.surface1.frame.axis_x = { 0.0, 1.0, 0.0 };
  in.surface1.frame.axis_y = { -s, 0.0, -s };
  in.surface1.frame.axis_z = { -s, 0.0, s };
  in.uv1 = PlaneUV(-20.0, 20.0, -20.0, 20.0);
  in.surface2 = Cone(0.25 * kPi);
  in.uv2 = FullConeUV(3.0);
  in.uv2.u_range = { -0.5 * kPi, 0.5 * kPi };
  in.uv2.u_periodic = true;
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_GE(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 2u);
  for (const auto& c : r.t_curves) {
    for (const auto& p : c.points) {
      EXPECT_GE(p[2], 1.0 - 1e-6);
      EXPECT_LE(p[2], 3.0 + 1e-6);
    }
  }
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface2, in.uv2, 1e-3, 1e-3);
}

TEST(UvTrimming, SpherePlaneSeam) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.origin = { 0.0, 0.0, 0.5 };
  in.uv1 = PlaneUV(-10.0, 10.0, -10.0, 10.0);
  in.surface2 = Sphere(1.0);
  in.uv2 = FullSphereUV();
  in.uv2.u_range = { 5.5, kTwoPi + 0.5 };
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_GE(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_FALSE(r.t_curves.front().closed);
  EXPECT_NEAR(TotalLength(r.t_curves), 1.1113, 5e-3);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface2, in.uv2, 1e-3, 1e-3);
}

TEST(UvTrimming, EmptyWindow) {
  IntersectionInput in = PlaneSphereInput(PlaneUV(2.0, 3.0, 2.0, 3.0));
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_TRUE(r.t_curves.empty());
}

TEST(UvTrimming, FullContainment) {
  IntersectionInput in = PlaneSphereInput(PlaneUV(-2.0, 2.0, -2.0, 2.0));
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_TRUE(r.t_curves.front().closed);
  EXPECT_NEAR(TotalLength(r.u_curves), kTwoPi, 5e-3);
  EXPECT_NEAR(TotalLength(r.t_curves), kTwoPi, 5e-3);
  EXPECT_LE(CurveSetHausdorff(r.u_curves, r.t_curves), 1e-6);
}

TEST(UvTrimming, SpherePoleGreatCircle) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.axis_x = { 0.0, 1.0, 0.0 };
  in.surface1.frame.axis_y = { 0.0, 0.0, 1.0 };
  in.surface1.frame.axis_z = { 1.0, 0.0, 0.0 };
  in.uv1 = PlaneUV(-10.0, 10.0, -10.0, 10.0);
  in.surface2 = Sphere(1.0);
  in.uv2 = FullSphereUV();
  in.uv2.v_range = { -0.5 * kPi, 0.0 };
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_NEAR(TotalLength(r.t_curves), kPi, 5e-3);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface2, in.uv2, 1e-3, 1e-3);
}

TEST(UvTrimming, CylinderCylinderParallelTrim) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.uv1 = FullCylinderUV(10.0);
  in.surface2 = Cylinder(1.0, { 1.0, 0.0, 0.0 });
  in.uv2 = FullCylinderUV(0.3);
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 2u);
  EXPECT_EQ(r.t_curves.size(), 2u);
  EXPECT_NEAR(TotalLength(r.t_curves), 1.2, 1e-6);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface2, in.uv2, 1e-3, 1e-3);
}

TEST(UvTrimming, ShortWindow) {
  IntersectionInput in = PlaneSphereInput(PlaneUV(0.9, 1.0, -0.05, 0.05));
  SolverConfig cfg = Config();
  cfg.sample_min_count = 512;
  cfg.sample_max_count = 8192;
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_NEAR(TotalLength(r.t_curves), 0.1, 1e-3);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface1, in.uv1, 1e-3, 1e-3);
}

TEST(UvTrimming, TwoSeparatedArcsVerticalStrip) {
  IntersectionInput in = PlaneSphereInput(PlaneUV(-0.5, 0.5, -2.0, 2.0));
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 2u);
  EXPECT_NEAR(TotalLength(r.t_curves), 2.0944, 5e-3);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface1, in.uv1, 1e-3, 1e-3);
}

TEST(UvTrimming, TangentialBoundaryKeepsClosed) {
  IntersectionInput in = PlaneSphereInput(PlaneUV(-2.0, 2.0, -2.0, 1.0));
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_TRUE(r.t_curves.front().closed);
  EXPECT_NEAR(TotalLength(r.t_curves), kTwoPi, 5e-3);
}

TEST(UvTrimming, NonIdentityPlaneFrame) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.origin = { 1.0, 0.0, 0.0 };
  in.surface1.frame.axis_x = { 0.0, 1.0, 0.0 };
  in.surface1.frame.axis_y = { 1.0, 0.0, 0.0 };
  in.surface1.frame.axis_z = { 0.0, 0.0, -1.0 };
  in.uv1 = PlaneUV(0.0, 2.0, -2.0, 2.0);
  in.surface2 = Sphere(1.0);
  in.uv2 = FullSphereUV();
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_FALSE(r.t_curves.front().closed);
  EXPECT_NEAR(TotalLength(r.t_curves), kPi, 5e-3);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface1, in.uv1, 1e-3, 1e-3);
}

TEST(UvTrimming, BothSurfacesTrimLines) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.axis_x = { 1.0, 0.0, 0.0 };
  in.surface1.frame.axis_y = { 0.0, 0.0, -1.0 };
  in.surface1.frame.axis_z = { 0.0, 1.0, 0.0 };
  in.uv1 = PlaneUV(0.5, 1.5, -0.3, 0.3);
  in.surface2 = Cylinder(1.0);
  in.uv2 = FullCylinderUV(0.5);
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 2u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_NEAR(TotalLength(r.t_curves), 0.6, 1e-6);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
}

TEST(UvTrimming, SphereConeCircleHalf) {
  IntersectionInput in;
  in.surface1 = Sphere(0.5, { 0.0, 0.0, 0.5 });
  in.uv1 = FullSphereUV();
  in.uv1.u_range = { 0.5, 2.5 };
  in.uv1.v_range = { -1.4, 0.5 * kPi };
  in.surface2 = Cone(kPi / 4.0);
  in.uv2 = FullConeUV(1.0);
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_GE(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_FALSE(r.t_curves.front().closed);
  EXPECT_NEAR(TotalLength(r.t_curves), 1.0, 5e-3);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface1, in.uv1, 1e-3, 1e-3);
}

TEST(UvTrimming, ParabolaVBand) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.origin = { 0.0, 0.0, 1.0 };
  const double s = 1.0 / std::sqrt(2.0);
  in.surface1.frame.axis_x = { 0.0, 1.0, 0.0 };
  in.surface1.frame.axis_y = { -s, 0.0, -s };
  in.surface1.frame.axis_z = { -s, 0.0, s };
  in.uv1 = PlaneUV(-20.0, 20.0, -20.0, 20.0);
  in.surface2 = Cone(0.25 * kPi);
  in.uv2 = FullConeUV(3.0);
  in.uv2.v_range = { 1.5, 2.5 };
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_GE(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 2u);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  ExpectEndpointsOnCuttingSurface(r.t_curves, in.surface2, in.uv2, 1e-3, 1e-3);
}

TEST(UvTrimming, TwoDomainsCutCircleToOneArc) {
  IntersectionInput in = PlaneSphereInput(PlaneUV(-0.5, 0.5, -2.0, 2.0));
  in.uv2.u_range = { 0.0, kPi };
  SolverConfig cfg = Config();
  TrimResult r = RunTrim(in, cfg);
  EXPECT_EQ(r.u_curves.size(), 1u);
  EXPECT_EQ(r.t_curves.size(), 1u);
  EXPECT_FALSE(r.t_curves.front().closed);
  ExpectPointsOnBoth(in, r.t_curves, 1e-6);
  EXPECT_NEAR(TotalLength(r.t_curves), 1.0472, 5e-3);
}

TEST(UvTrimming, ShortPlaneWindow) {
  IntersectionInput in = PlaneSphereInput(PlaneUV(0.9, 1.0, -0.1, 0.1));
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
}

TEST(UvTrimming, UvPointTolerancesBySurfaceType) {
  // u is angular, so u_tol = lin_tol / radius; v_tol stays linear. The cone
  // point sits at horizontal radius 50, hence u_tol = 2e-5.
  const double lin = 1e-3;
  double u_tol = 0.0;
  double v_tol = 0.0;

  QuadricSurface sphere = Sphere(100.0);
  const Vec3 ps{100.0, 0.0, 0.0};
  internal::UvPointTolerances(sphere, ps, lin, u_tol, v_tol);
  EXPECT_NEAR(u_tol, 1e-5, 1e-12);
  EXPECT_NEAR(v_tol, 1e-5, 1e-12);

  QuadricSurface cyl = Cylinder(100.0);
  const Vec3 pc{100.0, 0.0, 5.0};
  internal::UvPointTolerances(cyl, pc, lin, u_tol, v_tol);
  EXPECT_NEAR(u_tol, 1e-5, 1e-12);
  EXPECT_NEAR(v_tol, 1e-3, 1e-12);

  QuadricSurface plane = Plane(0.0);
  const Vec3 pp{1.0, 2.0, 0.0};
  internal::UvPointTolerances(plane, pp, lin, u_tol, v_tol);
  EXPECT_NEAR(u_tol, 1e-3, 1e-12);
  EXPECT_NEAR(v_tol, 1e-3, 1e-12);

  QuadricSurface cone = Cone45();
  const Vec3 pcone{50.0, 0.0, 50.0};
  internal::UvPointTolerances(cone, pcone, lin, u_tol, v_tol);
  EXPECT_NEAR(u_tol, 2e-5, 1e-9);
  EXPECT_NEAR(v_tol, 1e-3, 1e-12);
}

TEST(UvTrimming, UvDomainSplitTolerance) {
  UVDomain d = BoxUV(0.0, 2.0 * kPi, -1.0, 1.0);
  const double u_outside = -1e-4;
  EXPECT_TRUE(d.contains(u_outside, 0.0, 1e-3, 1e-9));
  EXPECT_FALSE(d.contains(u_outside, 0.0, 1e-9, 1e-3));
  EXPECT_TRUE(d.contains(0.0, 1.0 + 5e-4, 1e-9, 1e-3));
  EXPECT_FALSE(d.contains(0.0, 1.0 + 5e-4, 1e-3, 1e-9));
  UVDomain p = PeriodicUV(0.0, 2.0 * kPi, -1.0, 1.0);
  EXPECT_TRUE(p.contains(u_outside, 0.0, 1e-9, 1e-9));
}

TEST(UvTrimming, LargeCylinderBoundaryTrimTight) {
  // Overshoot is measured in arc length (angle x radius), so the same 1e-3
  // budget demands a boundary window of 1e-3/r radians at r = 1e4.
  const double r = 1e4;
  IntersectionInput in;
  in.surface1 = Cylinder(r);
  in.uv1 = BoxUV(0.0, 1.0, -1.0, 1.0);
  in.surface2 = Plane(0.0);
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.0, 1.0};
  in.surface2.frame.axis_z = {0.0, 1.0, 0.0};
  in.uv2 = BoxUV(r - 10.0, r + 10.0, -10.0, 10.0);

  SolverConfig cfg = Config(1e-7, false);
  cfg.tolerance_mode = ToleranceMode::Relaxed;
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* sampled = std::get_if<SampledCurveData>(&out.curves.front().geometry);
  ASSERT_NE(sampled, nullptr);
  for (const auto& p : sampled->points) {
    const Vec3 d{p[0], p[1], p[2]};
    const double ang = std::atan2(d[1], d[0]);
    const double du_out = std::max(std::max(-ang, ang - 1.0), 0.0);
    const double overshoot = du_out * r;
    EXPECT_LE(overshoot, 1e-3) << "point (" << p[0] << "," << p[1] << "," << p[2] << ")";
    EXPECT_NEAR(std::sqrt(p[0] * p[0] + p[1] * p[1]), r, 1e-3);
  }
}

TEST(UvTrimming, ConePlaneCircleDomainTrim) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, 1.0, 3.0);
  in.surface2 = Plane(2.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  EXPECT_NEAR(circle->radius, 2.0, 1e-6);
}

TEST(UvTrimming, ConePlaneCircleOutsideDomainEmpty) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, 3.0, 5.0);
  in.surface2 = Plane(2.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config(1e-7, true));
  EXPECT_TRUE(out.curves.empty());
}

}  // namespace

namespace {

IntersectionInput PlaneConeEllipseInput(const UVDomain& plane_uv) {
  IntersectionInput in;
  const double cb = std::cos(kPi / 6.0);
  const double sb = std::sin(kPi / 6.0);
  in.surface1 = Plane(0.0);
  in.surface1.frame.origin = {0.0, 0.0, 2.0};
  in.surface1.frame.axis_x = {cb, 0.0, -sb};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {sb, 0.0, cb};
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = plane_uv;
  in.uv2 = FullConeUV(10.0);
  return in;
}

}  // namespace

TEST(UvTrimming, PlaneConeEllipseQuarterDomain) {
  IntersectionInput in = PlaneConeEllipseInput(BoxUV(-20.0, -2.0, -20.0, 20.0));
  const auto out = IntersectQuadrics(in, Config(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto& tc = out.curves.front();
  const auto* ellipse = std::get_if<EllipseData>(&tc.geometry);
  ASSERT_NE(ellipse, nullptr);
  EXPECT_FALSE(tc.IsClosed());
  const auto pts = SampleAnalytic(tc.geometry, tc.ParameterDomain, 24);
  ASSERT_GE(pts.size(), 2u);
  for (const auto& p : pts) {
    EXPECT_LE(PointOnSurfaceError(in.surface1, p), 1e-6);
    EXPECT_LE(PointOnSurfaceError(in.surface2, p), 1e-6);
  }
}

TEST(UvTrimming, ConeConeCoaxialCirclesVBand) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.surface2 = Cone45();
  in.surface2.frame.origin = {0.0, 0.0, 3.0};
  in.uv1 = FullConeUV(10.0);
  in.uv2 = FullConeUV(10.0);
  in.uv1.v_range = {0.0, 2.0};
  const auto kept = IntersectQuadrics(in, Config(1e-7, true));
  ASSERT_EQ(kept.status, ErrorCode::Success);
  ASSERT_EQ(kept.curves.size(), 1u);
  const auto* circle = std::get_if<CircleData>(&kept.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  EXPECT_NEAR(circle->radius, 1.5, 1e-6);
  EXPECT_NEAR(circle->center[2], 1.5, 1e-6);
  EXPECT_TRUE(kept.curves.front().IsClosed());
  in.uv1.v_range = {3.0, 5.0};
  const auto removed = IntersectQuadrics(in, Config(1e-7, true));
  EXPECT_EQ(removed.status, ErrorCode::NoIntersection);
  EXPECT_TRUE(removed.curves.empty());
}

TEST(UvTrimming, SphereConeCircleUWrapSeam) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.surface2 = Sphere(3.0);
  in.uv1 = FullConeUV(10.0);
  in.uv2 = FullSphereUV();
  in.uv2.u_range = {5.8, 6.8};
  const auto out = IntersectQuadrics(in, Config(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  for (const auto& tc : out.curves) {
    const auto* circle = std::get_if<CircleData>(&tc.geometry);
    ASSERT_NE(circle, nullptr);
    EXPECT_NEAR(circle->radius, 3.0 / std::sqrt(2.0), 1e-6);
    EXPECT_NEAR(tc.ParameterDomain[1] - tc.ParameterDomain[0], 1.0, 1e-3);
    EXPECT_FALSE(tc.IsClosed());
    const auto pts = SampleAnalytic(tc.geometry, tc.ParameterDomain, 16);
    for (const auto& p : pts) {
      EXPECT_LE(PointOnSurfaceError(in.surface1, p), 1e-6);
      EXPECT_LE(PointOnSurfaceError(in.surface2, p), 1e-6);
    }
  }
}

TEST(UvTrimming, NeedleCylinderVWindowTwoLines) {
  IntersectionInput in;
  in.surface1 = Cylinder(1e-3);
  in.surface2 = Plane(0.0);
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.0, 1.0};
  in.surface2.frame.axis_z = {0.0, 1.0, 0.0};
  in.uv1 = FullCylinderUV(10.0);
  in.uv1.v_range = {2.0, 8.0};
  in.uv2 = BoxUV(-20.0, 20.0, -20.0, 20.0);
  const auto out = IntersectQuadrics(in, Config(1e-8, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  for (const auto& tc : out.curves) {
    const auto* line = std::get_if<LineData>(&tc.geometry);
    ASSERT_NE(line, nullptr);
    EXPECT_NEAR(std::abs(line->origin[0]), 1e-3, 1e-9);
    EXPECT_NEAR(line->origin[1], 0.0, 1e-12);
    EXPECT_NEAR(line->origin[2], 5.0, 1e-6);
    EXPECT_NEAR(std::abs(line->direction[2]), 1.0, 1e-9);
    EXPECT_NEAR(tc.ParameterDomain[0], -3.0, 1e-3);
    EXPECT_NEAR(tc.ParameterDomain[1], 3.0, 1e-3);
  }
}

namespace {

IntersectionInput NeedleScene(double radius, double v_half) {
  IntersectionInput in;
  in.surface1 = Cylinder(radius);
  in.surface2 = Plane(0.0);
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.0, 1.0};
  in.surface2.frame.axis_z = {0.0, 1.0, 0.0};
  in.uv1 = FullCylinderUV(v_half);
  in.uv2 = BoxUV(-2.0 * v_half, 2.0 * v_half, -2.0 * v_half, 2.0 * v_half);
  return in;
}

void ExpectTwoAxisLines(const IntersectionOutput& out, double radius,
    double v_half) {
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  std::vector<double> xs;
  for (const auto& tc : out.curves) {
    const auto* line = std::get_if<LineData>(&tc.geometry);
    ASSERT_NE(line, nullptr);
    EXPECT_NEAR(line->origin[1], 0.0, 1e-3 * radius);
    EXPECT_NEAR(std::abs(line->direction[2]), 1.0, 1e-9);
    xs.push_back(line->origin[0]);
    EXPECT_NEAR(tc.ParameterDomain[0], -v_half, 1e-2 * v_half);
    EXPECT_NEAR(tc.ParameterDomain[1], v_half, 1e-2 * v_half);
  }
  ASSERT_EQ(xs.size(), 2u);
  std::sort(xs.begin(), xs.end());
  EXPECT_NEAR(std::abs(xs[0]), radius, 1e-2 * radius);
  EXPECT_NEAR(std::abs(xs[1]), radius, 1e-2 * radius);
  EXPECT_NEAR(std::abs(xs[1] - xs[0]), 2.0 * radius, 1e-2 * radius);
}

}  // namespace

TEST(UvTrimming, NeedleCylinderFullWindowTwoLinesStrict) {
  const auto out = IntersectQuadrics(NeedleScene(1e-5, 10.0), Config(1e-8, true));
  ExpectTwoAxisLines(out, 1e-5, 10.0);
}

TEST(UvTrimming, NeedleCylinderFullWindowTwoLinesRelaxed) {
  SolverConfig cfg = Config(1e-8, true);
  cfg.tolerance_mode = ToleranceMode::Relaxed;
  const auto out = IntersectQuadrics(NeedleScene(1e-5, 10.0), cfg);
  ExpectTwoAxisLines(out, 1e-5, 10.0);
}

TEST(UvTrimming, NeedleCylinderPinnedWindowNoHalfLoss) {
  IntersectionInput in = NeedleScene(1e-5, 10.0);
  in.uv1.v_range = {2.0, 8.0};
  const auto out = IntersectQuadrics(in, Config(1e-8, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  std::vector<double> zs;
  for (const auto& tc : out.curves) {
    const auto* line = std::get_if<LineData>(&tc.geometry);
    ASSERT_NE(line, nullptr);
    EXPECT_NEAR(std::abs(line->origin[0]), 1e-5, 1e-7);
    EXPECT_NEAR(line->origin[2], 5.0, 1e-4);
    zs.push_back(tc.ParameterDomain[0]);
  }
  EXPECT_NEAR(std::abs(zs[0]), 3.0, 1e-2);
}

TEST(UvTrimming, NeedleCylinderRadiusSweep) {
  for (const double r : {3e-6, 1e-4, 3e-4, 1e-3}) {
    const auto out = IntersectQuadrics(NeedleScene(r, 10.0), Config(1e-8, true));
    ASSERT_EQ(out.status, ErrorCode::Success) << "r = " << r;
    ASSERT_EQ(out.curves.size(), 2u) << "r = " << r;
  }
}

TEST(UvTrimming, NeedleCylinderNormalizeOffSolves) {
  SolverConfig cfg = Config(1e-8, true);
  cfg.auto_normalize = false;
  const auto out = IntersectQuadrics(NeedleScene(1e-5, 10.0), cfg);
  ExpectTwoAxisLines(out, 1e-5, 10.0);
}

TEST(UvTrimming, NeedleCylinderNormalizeOffThickRejected) {
  SolverConfig cfg = Config(1e-8, true);
  cfg.auto_normalize = false;
  const auto out = IntersectQuadrics(NeedleScene(1e-3, 10.0), cfg);
  EXPECT_EQ(out.status, ErrorCode::UnsupportedInput);
}

TEST(UvTrimming, NeedleCylinderScaleInvariant) {
  const auto out = IntersectQuadrics(NeedleScene(1e-4, 100.0), Config(1e-6, true));
  ExpectTwoAxisLines(out, 1e-4, 100.0);
}

TEST(UvTrimming, HyperbolaBranchCutByPlaneUWindow) {
  IntersectionInput in;
  const double cb = std::cos(kPi / 3.0);
  const double sb = std::sin(kPi / 3.0);
  in.surface1 = Plane(0.0);
  in.surface1.frame.axis_x = {cb, 0.0, -sb};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {sb, 0.0, cb};
  in.surface2 = Cone(0.25 * kPi, {0.0, 0.0, 3.0});
  in.uv1 = BoxUV(-10.0, -5.0, -20.0, 20.0);
  in.uv2 = FullConeUV(10.0);
  const auto out = IntersectQuadrics(in, Config(1e-9, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto& tc = out.curves.front();
  const auto* hyperbola = std::get_if<HyperbolaData>(&tc.geometry);
  ASSERT_NE(hyperbola, nullptr);
  EXPECT_FALSE(tc.IsClosed());
  const auto pts = SampleAnalytic(tc.geometry, tc.ParameterDomain, 24);
  for (const auto& p : pts) {
    EXPECT_LE(PointOnSurfaceError(in.surface1, p), 1e-6);
    EXPECT_LE(PointOnSurfaceError(in.surface2, p), 1e-6);
  }
}

}  // namespace levins_lib
