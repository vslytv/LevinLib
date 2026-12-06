// =============================================================================
// levins_lib — UV trimming tests on partial UV boxes
// Contract: result points lie inside the UV domains of BOTH surfaces; arc
// vs full circle is decided by the actual point coverage.
// =============================================================================
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <variant>
#include <vector>

#include "levin_internal.h"
#include "levin_intersector.h"
#include "levin_surfaces.h"

namespace levins_lib {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 6.283185307179586476925286766559;
constexpr double kHalfPi = 1.57079632679489661923132169163975;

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

Mat4 ConeMatrix45() {
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = -1.0;
  return m;
}

QuadricSurface Plane(double offset = 0.0) {
  QuadricSurface s;
  s.type = SurfaceType::Plane;
  s.matrix = PlaneMatrix(offset);
  s.frame = LocalFrame::identity();
  return s;
}

QuadricSurface Sphere(double radius, Vec3 center = {0.0, 0.0, 0.0}) {
  QuadricSurface s;
  s.type = SurfaceType::Sphere;
  s.matrix = SphereMatrix(radius);
  s.frame = LocalFrame::identity();
  s.frame.origin = center;
  s.radius = radius;
  return s;
}

QuadricSurface Cylinder(double radius) {
  QuadricSurface s;
  s.type = SurfaceType::Cylinder;
  s.matrix = CylinderMatrix(radius);
  s.frame = LocalFrame::identity();
  s.radius = radius;
  return s;
}

QuadricSurface Cone45() {
  QuadricSurface s;
  s.type = SurfaceType::Cone;
  s.matrix = ConeMatrix45();
  s.frame = LocalFrame::identity();
  s.radius = 1.0;
  s.cone_half_angle = 0.25 * kPi;
  return s;
}

UVDomain BoxUV(double u0, double u1, double v0, double v1) {
  UVDomain d;
  d.u_range = {u0, u1};
  d.v_range = {v0, v1};
  return d;
}

UVDomain PeriodicUV(double u0, double u1, double v0, double v1) {
  UVDomain d = BoxUV(u0, u1, v0, v1);
  d.u_periodic = true;
  return d;
}

UVDomain SphereUVFull() {
  return PeriodicUV(0.0, kTwoPi, -kHalfPi, kHalfPi);
}

UVDomain CylinderUVFull() {
  return PeriodicUV(0.0, kTwoPi, -10.0, 10.0);
}

SolverConfig Config() {
  SolverConfig c;
  c.absolute_tolerance = 1e-7;
  c.relative_tolerance = 1e-9;
  c.sample_min_count = 64;
  c.sample_max_count = 4096;
  c.recognize_analytic = true;
  c.trim_by_uv = true;
  return c;
}

std::vector<Vec3> SampleCurve(const TrimmedCurve& tc) {
  std::vector<Vec3> out;
  auto push = [&out](const Vec3& p) { out.push_back(p); };
  auto sample = [&](int count, const auto& f) {
    const int n = std::max(2, count);
    for (int i = 0; i < n; ++i) {
      const double t = static_cast<double>(i) / (n - 1);
      push(f(t));
    }
  };
  if (const auto* line = std::get_if<LineData>(&tc.geometry)) {
    const double t0 = tc.ParameterDomain[0];
    const double t1 = tc.ParameterDomain[1];
    sample(64, [&](double t) {
      const double s = t0 + t * (t1 - t0);
      return Vec3{line->origin[0] + s * line->direction[0],
                  line->origin[1] + s * line->direction[1],
                  line->origin[2] + s * line->direction[2]};
    });
    return out;
  }
  if (const auto* circle = std::get_if<CircleData>(&tc.geometry)) {
    const Vec3 ay{circle->normal[1] * circle->axis_x[2] - circle->normal[2] * circle->axis_x[1],
                  circle->normal[2] * circle->axis_x[0] - circle->normal[0] * circle->axis_x[2],
                  circle->normal[0] * circle->axis_x[1] - circle->normal[1] * circle->axis_x[0]};
    const double t0 = tc.IsClosed() ? 0.0 : tc.ParameterDomain[0];
    const double t1 = tc.IsClosed() ? kTwoPi : tc.ParameterDomain[1];
    sample(128, [&](double t) {
      const double a = t0 + t * (t1 - t0);
      return Vec3{circle->center[0] +
                      circle->radius * (std::cos(a) * circle->axis_x[0] + std::sin(a) * ay[0]),
                  circle->center[1] +
                      circle->radius * (std::cos(a) * circle->axis_x[1] + std::sin(a) * ay[1]),
                  circle->center[2] +
                      circle->radius * (std::cos(a) * circle->axis_x[2] + std::sin(a) * ay[2])};
    });
    return out;
  }
  if (const auto* ellipse = std::get_if<EllipseData>(&tc.geometry)) {
    const double t0 = tc.IsClosed() ? 0.0 : tc.ParameterDomain[0];
    const double t1 = tc.IsClosed() ? kTwoPi : tc.ParameterDomain[1];
    sample(128, [&](double t) {
      const double a = t0 + t * (t1 - t0);
      return Vec3{ellipse->center[0] +
                      ellipse->radius_x * std::cos(a) * ellipse->axis_x[0] +
                      ellipse->radius_y * std::sin(a) * ellipse->axis_y[0],
                  ellipse->center[1] +
                      ellipse->radius_x * std::cos(a) * ellipse->axis_x[1] +
                      ellipse->radius_y * std::sin(a) * ellipse->axis_y[1],
                  ellipse->center[2] +
                      ellipse->radius_x * std::cos(a) * ellipse->axis_x[2] +
                      ellipse->radius_y * std::sin(a) * ellipse->axis_y[2]};
    });
    return out;
  }
  if (const auto* parabola = std::get_if<ParabolaData>(&tc.geometry)) {
    const double t0 = tc.ParameterDomain[0];
    const double t1 = tc.ParameterDomain[1];
    sample(64, [&](double t) {
      const double s = t0 + t * (t1 - t0);
      return Vec3{parabola->origin[0] + s * parabola->axis_x[0] +
                      parabola->a * s * s * parabola->axis_y[0],
                  parabola->origin[1] + s * parabola->axis_x[1] +
                      parabola->a * s * s * parabola->axis_y[1],
                  parabola->origin[2] + s * parabola->axis_x[2] +
                      parabola->a * s * s * parabola->axis_y[2]};
    });
    return out;
  }
  if (const auto* hyper = std::get_if<HyperbolaData>(&tc.geometry)) {
    const double t0 = tc.ParameterDomain[0];
    const double t1 = tc.ParameterDomain[1];
    sample(64, [&](double t) {
      const double s = t0 + t * (t1 - t0);
      return Vec3{hyper->center[0] +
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
  if (const auto* raw = std::get_if<RawLevinCurve>(&tc.geometry)) {
    const double t0 = tc.ParameterDomain[0];
    const double t1 = tc.ParameterDomain[1];
    sample(128, [&](double t) {
      const auto p = EvaluateLevinCurve(*raw, t0 + t * (t1 - t0));
      return p.value_or(Vec3{0.0, 0.0, 0.0});
    });
    return out;
  }
  const auto* sampled = std::get_if<SampledCurveData>(&tc.geometry);
  if (sampled != nullptr) {
    for (const auto& p : sampled->points) push(p);
    if (sampled->is_periodic && sampled->points.size() > 2) out.push_back(out.front());
  }
  return out;
}

void ExpectAllPointsInDomains(const IntersectionInput& in,
                              const IntersectionOutput& out, double tol) {
  ASSERT_FALSE(out.curves.empty());
  for (const auto& tc : out.curves) {
    const auto pts = SampleCurve(tc);
    ASSERT_GE(pts.size(), 2u);
    for (const auto& p : pts) {
      const Vec2 uv1 = internal::trimming::SurfaceToUv(in.surface1, p);
      const Vec2 uv2 = internal::trimming::SurfaceToUv(in.surface2, p);
      EXPECT_TRUE(in.uv1.contains(uv1[0], uv1[1], tol, tol))
          << "point outside surface1 UV domain: uv1=(" << uv1[0] << "," << uv1[1] << ")";
      EXPECT_TRUE(in.uv2.contains(uv2[0], uv2[1], tol, tol))
          << "point outside surface2 UV domain: uv2=(" << uv2[0] << "," << uv2[1] << ")";
    }
  }
}

void ExpectNoClosedCurves(const IntersectionOutput& out) {
  for (const auto& tc : out.curves) {
    EXPECT_FALSE(tc.IsClosed()) << "expected arcs, found a closed curve";
  }
}

void ExpectNoCurves(const IntersectionOutput& out) {
  EXPECT_TRUE(out.curves.empty()) << "expected no intersection curves";
}

double CurveLength(const std::vector<Vec3>& pts) {
  double len = 0.0;
  for (size_t k = 1; k < pts.size(); ++k) {
    const double dx = pts[k][0] - pts[k - 1][0];
    const double dy = pts[k][1] - pts[k - 1][1];
    const double dz = pts[k][2] - pts[k - 1][2];
    len += std::sqrt(dx * dx + dy * dy + dz * dz);
  }
  return len;
}

// Cylinder with axis rotated about Y by tilt_deg.
QuadricSurface TiltedCylinder(double radius, double tilt_deg) {
  QuadricSurface s = Cylinder(radius);
  const double t = tilt_deg * kPi / 180.0;
  const double ct = std::cos(t);
  const double st = std::sin(t);
  s.frame.axis_x = {ct, 0.0, st};
  s.frame.axis_y = {0.0, 1.0, 0.0};
  s.frame.axis_z = {-st, 0.0, ct};
  return s;
}

}  // namespace

// Regression: user scene — sphere fragment (u 39..211 deg, v 46..90 deg)
// x tilted cylinder. Result is arcs, all points inside the fragment.
TEST(PartialUV, SphereFragmentTiltedCylinderArcs) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(0.688, 3.689, 0.805, kHalfPi);
  in.surface2 = Cylinder(1.0);
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.61075197476191501, -0.7918219656743688};
  in.surface2.frame.axis_z = {0.0, 0.7918219656743688, 0.61075197476191501};
  in.uv2 = CylinderUVFull();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  ExpectNoClosedCurves(out);
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, SphereUFragmentCylinder) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(0.7, 3.7, -kHalfPi, kHalfPi);
  in.surface2 = Cylinder(1.0);
  in.uv2 = CylinderUVFull();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  ExpectNoClosedCurves(out);
  ExpectAllPointsInDomains(in, out, 1e-6);
}

// Cylinder circles sit at latitudes v = +-1.047; the band [0.8, 1.2]
// contains the upper one entirely.
TEST(PartialUV, SphereVBandContainsCircle) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(0.0, kTwoPi, 0.8, 1.2);
  in.surface2 = Cylinder(1.0);
  in.uv2 = CylinderUVFull();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  EXPECT_TRUE(out.curves.front().IsClosed());
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, SphereVBandAboveCircles) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(0.0, kTwoPi, 1.2, 1.5);
  in.surface2 = Cylinder(1.0);
  in.uv2 = CylinderUVFull();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  ExpectNoCurves(out);
}

// Tilted cylinder: circle latitude on the sphere varies along the curve,
// the band [0.8, 1.0] cuts it into arcs.
TEST(PartialUV, SphereVBandTiltedCylinderArcs) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(0.0, kTwoPi, 0.8, 1.0);
  in.surface2 = Cylinder(1.0);
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.61075197476191501, -0.7918219656743688};
  in.surface2.frame.axis_z = {0.0, 0.7918219656743688, 0.61075197476191501};
  in.uv2 = CylinderUVFull();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  ExpectNoClosedCurves(out);
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, SpherePolarCapNoCircle) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(0.0, kTwoPi, 1.4, kHalfPi);
  in.surface2 = Cylinder(1.0);
  in.uv2 = CylinderUVFull();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  ExpectNoCurves(out);
}

// Plane z=0 through the sphere center: circle r=2; the window u >= 0.5 cuts
// it into one arc.
TEST(PartialUV, PlaneWindowOneArc) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.uv1 = BoxUV(0.5, 3.0, -3.0, 3.0);
  in.surface2 = Sphere(2.0);
  in.uv2 = SphereUVFull();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  EXPECT_FALSE(out.curves.front().IsClosed());
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, PlaneWindowOutsideCircle) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.uv1 = BoxUV(10.0, 20.0, -3.0, 3.0);
  in.surface2 = Sphere(2.0);
  in.uv2 = SphereUVFull();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  ExpectNoCurves(out);
}

// The window u in [-1, 1] cuts the circle into two arcs.
TEST(PartialUV, PlaneWindowTwoArcs) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.uv1 = BoxUV(-1.0, 1.0, -3.0, 3.0);
  in.surface2 = Sphere(2.0);
  in.uv2 = SphereUVFull();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  ExpectNoClosedCurves(out);
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, CylinderUFragmentSphereArcs) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.uv1 = PeriodicUV(0.2, 2.0, -10.0, 10.0);
  in.surface2 = Sphere(2.0);
  in.uv2 = SphereUVFull();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  ExpectNoClosedCurves(out);
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, CylinderUFragmentPlaneArc) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.uv1 = PeriodicUV(0.2, 2.0, -10.0, 10.0);
  in.surface2 = Plane(0.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  EXPECT_FALSE(out.curves.front().IsClosed());
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, CylinderVBandContainsCircle) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.uv1 = PeriodicUV(0.0, kTwoPi, -0.5, 0.5);
  in.surface2 = Plane(0.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  EXPECT_TRUE(out.curves.front().IsClosed());
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, CylinderVBandOutsidePlane) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.uv1 = PeriodicUV(0.0, kTwoPi, 0.2, 0.5);
  in.surface2 = Plane(0.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  ExpectNoCurves(out);
}

TEST(PartialUV, ConeUFragmentSphereArcs) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.uv1 = PeriodicUV(0.0, kPi, -10.0, 10.0);
  in.surface2 = Sphere(2.0);
  in.uv2 = SphereUVFull();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  ExpectNoClosedCurves(out);
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, ConeVBandContainsCircle) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.uv1 = PeriodicUV(0.0, kTwoPi, 1.0, 3.0);
  in.surface2 = Plane(2.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  EXPECT_TRUE(out.curves.front().IsClosed());
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, ConeVBandAbovePlane) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.uv1 = PeriodicUV(0.0, kTwoPi, 3.0, 5.0);
  in.surface2 = Plane(2.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  ExpectNoCurves(out);
}

TEST(PartialUV, ConeVBandBelowPlane) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.uv1 = PeriodicUV(0.0, kTwoPi, 1.0, 1.5);
  in.surface2 = Plane(2.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  ExpectNoCurves(out);
}

// Both fragments: the cylinder circle must fall inside both domains.
TEST(PartialUV, BothDomainsAgree) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(0.0, kTwoPi, 0.8, 1.2);
  in.surface2 = Cylinder(1.0);
  in.uv2 = PeriodicUV(0.0, kTwoPi, 0.5, 2.0);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  EXPECT_TRUE(out.curves.front().IsClosed());
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, BothDomainsDisagree) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(0.0, kTwoPi, 0.8, 1.2);
  in.surface2 = Cylinder(1.0);
  in.uv2 = PeriodicUV(0.0, kTwoPi, -2.0, -0.5);
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  ExpectNoCurves(out);
}

// Fragment near the 2*pi boundary: arcs at azimuth zero, points inside
// the domain after wrapping.
TEST(PartialUV, SphereUFragmentNearTwoPiWrap) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(5.5, 6.6, -kHalfPi, kHalfPi);
  in.surface2 = Cylinder(1.0);
  in.uv2 = CylinderUVFull();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  ExpectNoClosedCurves(out);
  ExpectAllPointsInDomains(in, out, 1e-6);
}

// Azimuthal fragment of the sphere intersecting neither of the two
// tilted-cylinder circles (their azimuths are 0.887..2.254 and 4.03..5.40).
TEST(PartialUV, SphereUFragmentDisjointAzimuth) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(2.4, 3.8, -kHalfPi, kHalfPi);
  in.surface2 = Cylinder(1.0);
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.61075197476191501, -0.7918219656743688};
  in.surface2.frame.axis_z = {0.0, 0.7918219656743688, 0.61075197476191501};
  in.uv2 = CylinderUVFull();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  ExpectNoCurves(out);
}

// Smooth lobe of the Viviani family (offset cylinder d = 1.5 > d* = 1,
// no node). The window u1 in [0, pi] keeps the half of the lobe with y >= 0:
// a "spike" (0.5,0,1.9365) -> (1.75,0.968,0) -> (0.5,0,-1.9365) of length
// 5.7958 with ends on the seam u1 = 0 == 2pi. The half with y < 0 lives in
// u1 in (5.55, 2pi) — outside the window, so a closed output is impossible.
// Regression: the test used to expect a closed curve of length 11.5916 —
// that was a "there-and-back" duplicate (an arc stitched to its reversed copy).
TEST(PartialUV, VivianiLobeKeptWholeInFragment) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(0.0, kPi, -kHalfPi, kHalfPi);
  in.surface2 = Cylinder(1.0);
  in.surface2.frame.origin = {1.5, 0.0, 0.0};
  in.uv2 = CylinderUVFull();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto& tc = out.curves[0];
  EXPECT_TRUE(std::holds_alternative<SampledCurveData>(tc.geometry))
      << "lobe must stay sampled";
  EXPECT_FALSE(tc.is_periodic);
  EXPECT_FALSE(tc.IsClosed());
  const auto pts = SampleCurve(tc);
  EXPECT_NEAR(CurveLength(pts), 5.7958, 0.01);
  // Ends on the seam u1 = 0 == 2pi: (0.5, 0, +-1.9365); order not fixed,
  // u1 == 0 is not asserted numerically (it may print as 6.2832).
  const double end_tol = 1e-3;
  auto is_seam_end = [&](const Vec3& p) {
    return std::abs(p[0] - 0.5) <= end_tol && std::abs(p[1]) <= end_tol &&
           std::abs(std::abs(p[2]) - 1.9364917) <= end_tol;
  };
  EXPECT_TRUE(is_seam_end(pts.front()));
  EXPECT_TRUE(is_seam_end(pts.back()));
  EXPECT_LT(pts.front()[2] * pts.back()[2], 0.0) << "ends must be opposite";
  // Spike tip (1.75, 0.968, 0) — the arc midpoint by polyline length.
  const Vec3 tip{1.75, 0.9682458, 0.0};
  size_t tip_idx = pts.size();
  for (size_t k = 0; k < pts.size(); ++k) {
    if (std::abs(pts[k][0] - tip[0]) <= end_tol &&
        std::abs(pts[k][1] - tip[1]) <= end_tol &&
        std::abs(pts[k][2] - tip[2]) <= end_tol) {
      tip_idx = k;
      break;
    }
  }
  ASSERT_LT(tip_idx, pts.size()) << "spike tip (1.75, 0.968, 0) not sampled";
  EXPECT_NEAR(CurveLength(std::vector<Vec3>(pts.begin(), pts.begin() + tip_idx + 1)),
              2.8979, 0.02);
  double min_y = pts.front()[1];
  for (const auto& p : pts) min_y = std::min(min_y, p[1]);
  EXPECT_GE(min_y, -1e-6) << "curve left the y >= 0 lobe";
  ExpectAllPointsInDomains(in, out, 1e-6);
}

// =============================================================================
// Pattern: a u-window on the periodic azimuth + arc breaks at the borders
// of pencil-member Delta domains. Regression on arc-fragment stitching
// (commit ac97f29): without MergeBranchPairs the curve count is inflated.
// =============================================================================

// Regression: user scene — sphere x tilted cylinder with the u-window
// [0, 3.282]; without stitching 3 curves arrived instead of 2.
TEST(PartialUV, CylinderUWindowTiltedRegression) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = SphereUVFull();
  in.surface2 = TiltedCylinder(1.0, 45.9);
  in.uv2 = PeriodicUV(0.0, 3.2820000648498535, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  ExpectNoClosedCurves(out);
  for (const auto& tc : out.curves) {
    EXPECT_NEAR(CurveLength(SampleCurve(tc)), 3.282, 0.01);
  }
  ExpectAllPointsInDomains(in, out, 1e-6);
}

// Coaxial cone and sphere: two circles r=sqrt(2) at latitudes v=+-pi/4;
// the window [0.5, 3.5] cuts each into an arc of length 3*sqrt(2).
TEST(PartialUV, ConeUWindowSphere) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = SphereUVFull();
  in.surface2 = Cone45();
  in.uv2 = PeriodicUV(0.5, 3.5, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  ExpectNoClosedCurves(out);
  for (const auto& tc : out.curves) {
    EXPECT_TRUE(std::holds_alternative<CircleData>(tc.geometry));
    EXPECT_NEAR(CurveLength(SampleCurve(tc)), 3.0 * std::sqrt(2.0), 0.01);
  }
  ExpectAllPointsInDomains(in, out, 1e-6);
}

// Coaxial cone and cylinder: two circles r=1 at z=+-1; the window [0.3, 3.1]
// cuts each into an arc of length 2.8.
TEST(PartialUV, CoaxialConeCylinderUWindow) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.uv1 = PeriodicUV(0.0, kTwoPi, -10.0, 10.0);
  in.surface2 = Cylinder(1.0);
  in.uv2 = PeriodicUV(0.3, 3.1, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  ExpectNoClosedCurves(out);
  for (const auto& tc : out.curves) {
    EXPECT_TRUE(std::holds_alternative<CircleData>(tc.geometry));
    EXPECT_NEAR(CurveLength(SampleCurve(tc)), 2.8, 0.01);
  }
  ExpectAllPointsInDomains(in, out, 1e-6);
}

// Plane through the sphere center: equator r=2; the longitude window [3.5, 5.1]
// keeps one arc of length 3.2 — catches oversplit without pair masking.
TEST(PartialUV, PlaneEquatorSphereUWindow) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.uv1 = BoxUV(-3.0, 3.0, -3.0, 3.0);
  in.surface2 = Sphere(2.0);
  in.uv2 = PeriodicUV(3.5, 5.1, -kHalfPi, kHalfPi);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  ExpectNoClosedCurves(out);
  for (const auto& tc : out.curves) {
    EXPECT_TRUE(std::holds_alternative<CircleData>(tc.geometry));
    EXPECT_NEAR(CurveLength(SampleCurve(tc)), 3.2, 0.01);
  }
  ExpectAllPointsInDomains(in, out, 1e-6);
}

// Pair of equal cylinders at 60 degrees (Steinmetz): the intersection splits
// into two planar ellipse arcs; lengths follow from elliptic integrals.
TEST(PartialUV, SteinmetzCylinderPairUWindow) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.uv1 = CylinderUVFull();
  in.surface2 = Cylinder(1.0);
  in.surface2.frame.axis_x = {0.5, 0.0, -0.8660254037844386};
  in.surface2.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface2.frame.axis_z = {0.8660254037844386, 0.0, 0.5};
  in.uv2 = PeriodicUV(2.1, 3.2, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  ExpectNoClosedCurves(out);
  std::vector<double> lens;
  for (const auto& tc : out.curves) {
    EXPECT_TRUE(std::holds_alternative<EllipseData>(tc.geometry));
    lens.push_back(CurveLength(SampleCurve(tc)));
  }
  std::sort(lens.begin(), lens.end());
  const std::vector<double> expected{1.1486348273, 1.4583416408};
  ASSERT_EQ(lens.size(), expected.size());
  for (size_t k = 0; k < expected.size(); ++k) {
    EXPECT_NEAR(lens[k], expected[k], 0.01);
  }
  ExpectAllPointsInDomains(in, out, 1e-6);
}

// Cone window across the 2*pi seam: [4.9, 7.9] equals
// [4.9, 2pi] + [0, 1.6168]; two circle arcs of length 3*sqrt(2).
TEST(PartialUV, ConeUWindowSphereWrap) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = SphereUVFull();
  in.surface2 = Cone45();
  in.uv2 = PeriodicUV(4.9, 7.9, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  ExpectNoClosedCurves(out);
  for (const auto& tc : out.curves) {
    EXPECT_TRUE(std::holds_alternative<CircleData>(tc.geometry));
    EXPECT_NEAR(CurveLength(SampleCurve(tc)), 3.0 * std::sqrt(2.0), 0.01);
  }
  ExpectAllPointsInDomains(in, out, 1e-6);
}

// Regression: user scene — sphere x cylinder R=1 with an offset tilted
// frame (d = 0.0551 < d* = 1 — two-loop mode). The windows
// u1 [0, 4.72] and u2 [2.751, 5.345] cut the loops into two arcs, 1.962 and 2.595.
// Three curves used to arrive instead of two: a "there-and-back" duplicate
// from one-sided stitching of a piece with its copy, plus surviving scraps
// from a skipped comparison in dedup when lmax > 10*lmin.
TEST(PartialUV, UserSceneOffsetTiltedCylinderTwoArcs) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.uv1 = PeriodicUV(0.0, 4.7199997901916504, -kHalfPi, kHalfPi);
  in.surface2 = Cylinder(1.0);
  in.surface2.frame.origin = {-1.1365952491760254, 0.0, 0.8784605860710144};
  in.surface2.frame.axis_x = {0.0, -1.0, 0.0};
  in.surface2.frame.axis_y = {-0.64144965200000148, 0.0, -0.76716513473246228};
  in.surface2.frame.axis_z = {0.76716513473246228, 0.0, -0.64144965200000148};
  in.uv2 = PeriodicUV(2.750999927520752, 5.3449997901916504, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  ExpectNoClosedCurves(out);
  std::vector<double> lens;
  for (const auto& tc : out.curves) {
    EXPECT_TRUE(std::holds_alternative<SampledCurveData>(tc.geometry));
    lens.push_back(CurveLength(SampleCurve(tc)));
  }
  std::sort(lens.begin(), lens.end());
  const std::vector<double> expected{1.96197, 2.59462};
  ASSERT_EQ(lens.size(), expected.size());
  for (size_t k = 0; k < expected.size(); ++k) {
    EXPECT_NEAR(lens[k], expected[k], 0.01);
  }
  ExpectAllPointsInDomains(in, out, 1e-6);
}


TEST(PartialUV, SteinmetzFourArcsByVBands) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.surface2 = Cylinder(2.0);
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.0, -1.0};
  in.surface2.frame.axis_z = {0.0, 1.0, 0.0};
  in.uv1 = PeriodicUV(0.0, kTwoPi, -1.9, 1.9);
  in.uv2 = PeriodicUV(0.0, kTwoPi, -1.9, 1.9);
  SolverConfig cfg = Config();
  cfg.recognize_analytic = false;
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 4u);
  ExpectNoClosedCurves(out);
  ExpectAllPointsInDomains(in, out, 1e-6);
}

TEST(PartialUV, ConeConeOffsetApexUFragment) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.surface2 = Cone45();
  in.surface2.frame.origin = {0.0, 0.0, 3.0};
  in.uv1 = PeriodicUV(4.0, 5.0, -10.0, 10.0);
  in.uv2 = PeriodicUV(0.0, kTwoPi, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  EXPECT_NEAR(circle->radius, 1.5, 1e-6);
  EXPECT_NEAR(out.curves.front().ParameterDomain[1]
      - out.curves.front().ParameterDomain[0], 1.0, 1e-3);
  ExpectNoClosedCurves(out);
  ExpectAllPointsInDomains(in, out, 1e-6);
}

}  // namespace levins_lib
