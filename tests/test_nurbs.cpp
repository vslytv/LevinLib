// =============================================================================
// levins_lib — NURBS conversion tests: exact conic-to-NURBS structure,
// evaluation and validity invariants, conversion of solver scene curves
// =============================================================================
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <variant>
#include <vector>

#include "levin_curves.h"
#include "levin_intersector.h"
#include "levin_nurbs.h"
#include "levin_surfaces.h"

namespace levins_lib {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2.0 * kPi;
constexpr double kResidualTol = 1e-11;

Vec3 VAdd(const Vec3& a, const Vec3& b) {
  return Vec3{a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

Vec3 VSub(const Vec3& a, const Vec3& b) {
  return Vec3{a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

Vec3 VScale(double s, const Vec3& a) {
  return Vec3{s * a[0], s * a[1], s * a[2]};
}

double VDot(const Vec3& a, const Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

Vec3 VCross(const Vec3& a, const Vec3& b) {
  return Vec3{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
              a[0] * b[1] - a[1] * b[0]};
}

double VDist(const Vec3& a, const Vec3& b) {
  const Vec3 d = VSub(a, b);
  return std::sqrt(VDot(d, d));
}

Vec3 EvalAt(const LineData& c, double t) {
  return VAdd(c.origin, VScale(t, c.direction));
}

Vec3 EvalAt(const CircleData& c, double t) {
  const Vec3 ay = VCross(c.normal, c.axis_x);
  return VAdd(c.center, VAdd(VScale(c.radius * std::cos(t), c.axis_x),
                             VScale(c.radius * std::sin(t), ay)));
}

Vec3 EvalAt(const EllipseData& c, double t) {
  return VAdd(c.center, VAdd(VScale(c.radius_x * std::cos(t), c.axis_x),
                             VScale(c.radius_y * std::sin(t), c.axis_y)));
}

Vec3 EvalAt(const ParabolaData& c, double t) {
  return VAdd(c.origin,
              VAdd(VScale(t, c.axis_x), VScale(c.a * t * t, c.axis_y)));
}

Vec3 EvalAt(const HyperbolaData& c, double t) {
  const double x = c.branch * c.a * std::cosh(t);
  return VAdd(c.center, VAdd(VScale(x, c.axis_x),
                             VScale(c.b * std::sinh(t), c.axis_y)));
}

double ResidualAt(const LineData& c, const Vec3& p) {
  const Vec3 d = VSub(p, c.origin);
  const Vec3 w = VCross(d, c.direction);
  return std::sqrt(VDot(w, w));
}

double ResidualAt(const CircleData& c, const Vec3& p) {
  return std::abs(VDist(p, c.center) - c.radius);
}

double ResidualAt(const EllipseData& c, const Vec3& p) {
  const Vec3 d = VSub(p, c.center);
  const double ex = VDot(d, c.axis_x) / c.radius_x;
  const double ey = VDot(d, c.axis_y) / c.radius_y;
  return std::abs(ex * ex + ey * ey - 1.0);
}

double ResidualAt(const ParabolaData& c, const Vec3& p) {
  const Vec3 d = VSub(p, c.origin);
  const double px = VDot(d, c.axis_x);
  const double py = VDot(d, c.axis_y);
  const double f = py - c.a * px * px;
  return std::abs(f) / (1.0 + std::abs(py) + std::abs(c.a * px * px));
}

double ResidualAt(const HyperbolaData& c, const Vec3& p) {
  const Vec3 d = VSub(p, c.center);
  const double px = VDot(d, c.axis_x);
  const double py = VDot(d, c.axis_y);
  return std::abs((px / c.a) * (px / c.a) - (py / c.b) * (py / c.b) - 1.0);
}

Vec3 NurbsPointOrDie(const NurbsCurveData& n, double u) {
  const auto p = EvaluateNurbsPoint(n, u);
  EXPECT_TRUE(p.has_value()) << "u=" << u;
  return p.value_or(Vec3{0.0, 0.0, 0.0});
}

void ExpectEndpointsMatch(const NurbsCurveData& n, const Vec3& t0,
                          const Vec3& t1, double scale = 1.0) {
  const Vec2 dom = n.ParameterDomain();
  const double tol = 1e-12 * std::max(1.0, scale);
  const Vec3 p0 = NurbsPointOrDie(n, dom[0]);
  const Vec3 p1 = NurbsPointOrDie(n, dom[1]);
  EXPECT_LE(VDist(p0, t0), tol);
  EXPECT_LE(VDist(p1, t1), tol);
}

template <typename T>
void ExpectConicResidualSmall(const NurbsCurveData& n, const T& analytic) {
  const Vec2 dom = n.ParameterDomain();
  double worst = 0.0;
  constexpr int kSamples = 2001;
  for (int i = 0; i < kSamples; ++i) {
    const double u = dom[0] + (dom[1] - dom[0]) * static_cast<double>(i)
        / static_cast<double>(kSamples - 1);
    worst = std::max(worst, ResidualAt(analytic, NurbsPointOrDie(n, u)));
  }
  EXPECT_LE(worst, kResidualTol) << "worst=" << worst;
}

void ExpectJointContinuity(const NurbsCurveData& n, std::size_t segments,
                           double scale) {
  const Vec2 dom = n.ParameterDomain();
  const double eps = 1e-9 * (dom[1] - dom[0]);
  for (std::size_t i = 1; i < segments; ++i) {
    const double u = dom[0] + (dom[1] - dom[0])
        * static_cast<double>(i) / static_cast<double>(segments);
    const double d = VDist(NurbsPointOrDie(n, u - eps),
                           NurbsPointOrDie(n, u + eps));
    EXPECT_LE(d, 1e-7 * scale) << "joint " << i << " d=" << d;
  }
}

QuadricSurface Plane(double offset = 0.0) {
  QuadricSurface s;
  s.type = SurfaceType::Plane;
  Mat4 m{};
  m(2, 3) = 0.5;
  m(3, 2) = 0.5;
  m(3, 3) = -offset;
  s.matrix = m;
  s.frame = LocalFrame::identity();
  return s;
}

QuadricSurface Sphere(double radius, Vec3 center = {0.0, 0.0, 0.0}) {
  QuadricSurface s;
  s.type = SurfaceType::Sphere;
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = 1.0;
  m(3, 3) = -radius * radius;
  s.matrix = m;
  s.frame = LocalFrame::identity();
  s.frame.origin = center;
  s.radius = radius;
  return s;
}

QuadricSurface Cylinder(double radius) {
  QuadricSurface s;
  s.type = SurfaceType::Cylinder;
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(3, 3) = -radius * radius;
  s.matrix = m;
  s.frame = LocalFrame::identity();
  s.radius = radius;
  return s;
}

QuadricSurface Cone(double half_angle) {
  QuadricSurface s;
  s.type = SurfaceType::Cone;
  const double t = std::tan(half_angle);
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = -t * t;
  s.matrix = m;
  s.frame = LocalFrame::identity();
  s.radius = 1.0;
  s.cone_half_angle = half_angle;
  return s;
}

UVDomain PlaneUV() {
  UVDomain d;
  d.u_range = {-20.0, 20.0};
  d.v_range = {-20.0, 20.0};
  return d;
}

UVDomain SphereUV() {
  UVDomain d;
  d.u_range = {0.0, kTwoPi};
  d.v_range = {-0.5 * kPi, 0.5 * kPi};
  d.u_periodic = true;
  return d;
}

UVDomain CylinderUV() {
  UVDomain d;
  d.u_range = {0.0, kTwoPi};
  d.v_range = {-20.0, 20.0};
  d.u_periodic = true;
  return d;
}

UVDomain ConeUV() {
  UVDomain d;
  d.u_range = {0.0, kTwoPi};
  d.v_range = {-10.0, 10.0};
  d.u_periodic = true;
  return d;
}

SolverConfig RecognitionConfig() {
  SolverConfig c;
  c.absolute_tolerance = 1e-9;
  c.relative_tolerance = 1e-9;
  c.sample_min_count = 64;
  c.sample_max_count = 2048;
  c.recognize_analytic = true;
  c.trim_by_uv = true;
  return c;
}

}  // namespace

// =============================================================================
// Structural invariants
// =============================================================================

TEST(NurbsConvert, CircleFullClosedStructure) {
  CircleData c;
  c.center = {0.0, 0.0, 0.0};
  c.normal = {0.0, 0.0, 1.0};
  c.axis_x = {1.0, 0.0, 0.0};
  c.radius = 2.0;
  TrimmedCurve tc;
  tc.geometry = c;
  tc.ParameterDomain = {0.0, kTwoPi};
  const auto nurbs = CurveToNurbs(tc);
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  EXPECT_EQ(nurbs->degree, 2);
  EXPECT_EQ(nurbs->control_points.size(), 9u);
  EXPECT_EQ(nurbs->weights.size(), 9u);
  EXPECT_EQ(nurbs->knots.size(), 12u);
  const double w = std::cos(0.25 * kPi);
  for (std::size_t i = 0; i < 9; ++i) {
    EXPECT_NEAR(nurbs->weights[i], (i % 2 == 0) ? 1.0 : w, 1e-15) << "i=" << i;
  }
  const double expected_knots[12] = {0.0, 0.0, 0.0, 0.25, 0.25, 0.5,
                                     0.5, 0.75, 0.75, 1.0, 1.0, 1.0};
  for (std::size_t i = 0; i < 12; ++i) {
    EXPECT_NEAR(nurbs->knots[i], expected_knots[i], 1e-15) << "i=" << i;
  }
  EXPECT_LE(VDist(nurbs->control_points.front(), nurbs->control_points.back()),
            1e-12);
  const Vec3 p0 = NurbsPointOrDie(*nurbs, 0.0);
  const Vec3 p1 = NurbsPointOrDie(*nurbs, 1.0);
  EXPECT_LE(VDist(p0, p1), 1e-12);
  const Vec3 mid = NurbsPointOrDie(*nurbs, 0.125);
  EXPECT_NEAR(mid[0], 2.0 * std::cos(0.25 * kPi), 1e-12);
  EXPECT_NEAR(mid[1], 2.0 * std::sin(0.25 * kPi), 1e-12);
  EXPECT_LE(ResidualAt(c, mid), kResidualTol);
}

TEST(NurbsConvert, CircleArcSplitsOverPi) {
  CircleData c;
  c.center = {1.0, 2.0, 3.0};
  c.normal = {0.0, 1.0, 0.0};
  c.axis_x = {0.0, 0.0, 1.0};
  c.radius = 5.0;
  TrimmedCurve tc;
  tc.geometry = c;
  tc.ParameterDomain = {0.2, 0.2 + 1.5 * kPi};
  const auto nurbs = CurveToNurbs(tc);
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  EXPECT_EQ(nurbs->control_points.size(), 7u);
  ExpectConicResidualSmall(*nurbs, c);
  ExpectEndpointsMatch(*nurbs, EvalAt(c, 0.2), EvalAt(c, 0.2 + 1.5 * kPi));
  ExpectJointContinuity(*nurbs, 3u, c.radius);
}

TEST(NurbsConvert, EllipseFullTurn) {
  EllipseData e;
  e.center = {0.5, -0.25, 1.0};
  e.axis_x = {1.0, 0.0, 0.0};
  e.axis_y = {0.0, 0.0, 1.0};
  e.radius_x = 2.5;
  e.radius_y = 1.25;
  TrimmedCurve tc;
  tc.geometry = e;
  tc.ParameterDomain = {-1.0, -1.0 + kTwoPi};
  const auto nurbs = CurveToNurbs(tc);
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  EXPECT_EQ(nurbs->control_points.size(), 9u);
  ExpectConicResidualSmall(*nurbs, e);
  ExpectEndpointsMatch(*nurbs, EvalAt(e, -1.0), EvalAt(e, -1.0 + kTwoPi));
  const Vec3 p0 = NurbsPointOrDie(*nurbs, tc.ParameterDomain[0]);
  const Vec3 p1 = NurbsPointOrDie(*nurbs, tc.ParameterDomain[1]);
  EXPECT_LE(VDist(p0, p1), 1e-12);
}

TEST(NurbsConvert, EllipseOpenArc) {
  EllipseData e;
  e.center = {0.0, 0.0, 0.0};
  e.axis_x = {0.0, 1.0, 0.0};
  e.axis_y = {1.0, 0.0, 0.0};
  e.radius_x = 3.0;
  e.radius_y = 0.75;
  TrimmedCurve tc;
  tc.geometry = e;
  tc.ParameterDomain = {0.75 * kPi, 2.1 * kPi};
  const auto nurbs = CurveToNurbs(tc);
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  EXPECT_EQ(nurbs->control_points.size(), 7u);
  ExpectConicResidualSmall(*nurbs, e);
  ExpectEndpointsMatch(*nurbs, EvalAt(e, 0.75 * kPi),
                       EvalAt(e, 2.1 * kPi));
  ExpectJointContinuity(*nurbs, 3u, std::max(e.radius_x, e.radius_y));
}

TEST(NurbsConvert, ParabolaExactQuadratic) {
  ParabolaData p;
  p.origin = {1.0, 0.0, 2.0};
  p.axis_x = {0.0, 1.0, 0.0};
  p.axis_y = {1.0, 0.0, 0.0};
  p.a = 0.5;
  TrimmedCurve tc;
  tc.geometry = p;
  tc.ParameterDomain = {-2.0, 3.0};
  const auto nurbs = CurveToNurbs(tc);
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  EXPECT_EQ(nurbs->degree, 2);
  EXPECT_EQ(nurbs->control_points.size(), 3u);
  for (const double w : nurbs->weights) EXPECT_NEAR(w, 1.0, 0.0);
  ExpectConicResidualSmall(*nurbs, p);
  ExpectEndpointsMatch(*nurbs, EvalAt(p, -2.0), EvalAt(p, 3.0));
}

TEST(NurbsConvert, HyperbolaSingleAndSplitSegments) {
  HyperbolaData h;
  h.center = {0.0, 0.0, 0.0};
  h.axis_x = {1.0, 0.0, 0.0};
  h.axis_y = {0.0, 1.0, 0.0};
  h.a = 1.0;
  h.b = 1.0;
  h.branch = 1.0;
  TrimmedCurve tc;
  tc.geometry = h;
  tc.ParameterDomain = {-2.0, 2.0};
  const auto single = CurveToNurbs(tc);
  ASSERT_TRUE(single.has_value());
  ASSERT_TRUE(single->IsValid());
  EXPECT_EQ(single->control_points.size(), 3u);
  ExpectConicResidualSmall(*single, h);
  ExpectEndpointsMatch(*single, EvalAt(h, -2.0), EvalAt(h, 2.0));
  const double w = single->weights[1];
  EXPECT_NEAR(w, std::cosh(2.0), 1e-12);

  tc.ParameterDomain = {-4.0, 4.0};
  const auto split = CurveToNurbs(tc);
  ASSERT_TRUE(split.has_value());
  ASSERT_TRUE(split->IsValid());
  EXPECT_EQ(split->control_points.size(), 5u);
  ExpectConicResidualSmall(*split, h);
  ExpectEndpointsMatch(*split, EvalAt(h, -4.0), EvalAt(h, 4.0));
  ExpectJointContinuity(*split, 2u, 1.0);
}

TEST(NurbsConvert, HyperbolaNegativeBranch) {
  HyperbolaData h;
  h.center = {0.0, 0.0, 0.0};
  h.axis_x = {1.0, 0.0, 0.0};
  h.axis_y = {0.0, 1.0, 0.0};
  h.a = 2.0;
  h.b = 0.5;
  h.branch = -1.0;
  TrimmedCurve tc;
  tc.geometry = h;
  tc.ParameterDomain = {-1.5, 1.5};
  const auto nurbs = CurveToNurbs(tc);
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  ExpectConicResidualSmall(*nurbs, h);
  ExpectEndpointsMatch(*nurbs, EvalAt(h, -1.5), EvalAt(h, 1.5));
  const Vec3 mid = NurbsPointOrDie(*nurbs, 0.5 * kPi);
  EXPECT_LT(VDot(VSub(mid, h.center), h.axis_x), 0.0)
      << "branch=-1 must trace the negative axis_x side";
}

TEST(NurbsConvert, LineExactLinear) {
  LineData l;
  l.origin = {1.0, 2.0, 3.0};
  l.direction = {1.0 / std::sqrt(2.0), 0.0, -1.0 / std::sqrt(2.0)};
  TrimmedCurve tc;
  tc.geometry = l;
  tc.ParameterDomain = {-4.0, 6.5};
  const auto nurbs = CurveToNurbs(tc);
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  EXPECT_EQ(nurbs->degree, 1);
  EXPECT_EQ(nurbs->control_points.size(), 2u);
  ExpectConicResidualSmall(*nurbs, l);
  ExpectEndpointsMatch(*nurbs, EvalAt(l, -4.0), EvalAt(l, 6.5));
}

TEST(NurbsConvert, ReversedOrientationReversesControlPoints) {
  CircleData c;
  c.center = {0.0, 0.0, 0.0};
  c.normal = {0.0, 0.0, 1.0};
  c.axis_x = {1.0, 0.0, 0.0};
  c.radius = 1.0;
  TrimmedCurve tc;
  tc.geometry = c;
  tc.ParameterDomain = {0.5, 0.5 + kPi};
  tc.orientation = CurveOrientation::Forward;
  const auto forward = CurveToNurbs(tc);
  tc.orientation = CurveOrientation::Reversed;
  const auto reversed = CurveToNurbs(tc);
  ASSERT_TRUE(forward.has_value());
  ASSERT_TRUE(reversed.has_value());
  ASSERT_EQ(forward->control_points.size(), reversed->control_points.size());
  const std::size_t n = forward->control_points.size();
  for (std::size_t i = 0; i < n; ++i) {
    EXPECT_EQ(forward->control_points[i], reversed->control_points[n - 1 - i]);
  }
  for (std::size_t i = 0; i < n; ++i) {
    EXPECT_EQ(forward->weights[i], reversed->weights[n - 1 - i]);
  }
}

TEST(NurbsConvert, RejectsSampledAndDegenerate) {
  SampledCurveData sampled;
  sampled.parameters = {0.0, 1.0};
  sampled.points = {Vec3{0.0, 0.0, 0.0}, Vec3{1.0, 0.0, 0.0}};
  TrimmedCurve tc;
  tc.geometry = sampled;
  tc.ParameterDomain = {0.0, 1.0};
  EXPECT_FALSE(CurveToNurbs(tc).has_value());

  RawLevinCurve raw;
  tc.geometry = raw;
  EXPECT_FALSE(CurveToNurbs(tc).has_value());

  CircleData c;
  c.center = {0.0, 0.0, 0.0};
  c.normal = {0.0, 0.0, 1.0};
  c.axis_x = {1.0, 0.0, 0.0};
  c.radius = 1.0;
  tc.geometry = c;
  tc.ParameterDomain = {2.0, 2.0};
  EXPECT_FALSE(CurveToNurbs(tc).has_value());

  tc.ParameterDomain = {0.0, std::numeric_limits<double>::infinity()};
  EXPECT_FALSE(CurveToNurbs(tc).has_value());
}

TEST(NurbsConvert, EvaluateClampsAndRejectsInvalid) {
  CircleData c;
  c.center = {0.0, 0.0, 0.0};
  c.normal = {0.0, 0.0, 1.0};
  c.axis_x = {1.0, 0.0, 0.0};
  c.radius = 1.0;
  TrimmedCurve tc;
  tc.geometry = c;
  tc.ParameterDomain = {0.0, kTwoPi};
  const auto nurbs = CurveToNurbs(tc);
  ASSERT_TRUE(nurbs.has_value());
  const Vec3 at_min = NurbsPointOrDie(*nurbs, -10.0);
  EXPECT_NEAR(at_min[0], 1.0, 1e-12);
  EXPECT_NEAR(at_min[1], 0.0, 1e-12);
  const Vec3 at_max = NurbsPointOrDie(*nurbs, 10.0);
  EXPECT_LE(VDist(at_max, at_min), 1e-12);

  NurbsCurveData broken;
  EXPECT_FALSE(EvaluateNurbsPoint(broken, 0.5).has_value());
}

// =============================================================================
// Integration scenes through IntersectQuadrics
// =============================================================================

TEST(NurbsFromScene, PlaneSphereCircle) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  const auto nurbs = CurveToNurbs(out.curves.front());
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  ExpectConicResidualSmall(*nurbs, *circle);
}

TEST(NurbsFromScene, PlaneCylinderEllipse) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  const double s = 1.0 / std::sqrt(2.0);
  in.surface1.frame.axis_x = {s, 0.0, s};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {-s, 0.0, s};
  in.surface2 = Cylinder(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = CylinderUV();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  const auto* ellipse = std::get_if<EllipseData>(&out.curves.front().geometry);
  ASSERT_NE(ellipse, nullptr);
  const auto nurbs = CurveToNurbs(out.curves.front());
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  ExpectConicResidualSmall(*nurbs, *ellipse);
}

TEST(NurbsFromScene, PlaneConeHyperbola) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.origin = {1.0, 0.0, 0.0};
  in.surface1.frame.axis_x = {0.0, 0.0, 1.0};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {1.0, 0.0, 0.0};
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = PlaneUV();
  in.uv2 = ConeUV();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  const auto* hyperbola =
      std::get_if<HyperbolaData>(&out.curves.front().geometry);
  ASSERT_NE(hyperbola, nullptr);
  const auto nurbs = CurveToNurbs(out.curves.front());
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  ExpectConicResidualSmall(*nurbs, *hyperbola);
  const Vec2 adom = out.curves.front().ParameterDomain;
  ExpectEndpointsMatch(*nurbs, EvalAt(*hyperbola, adom[0]),
                       EvalAt(*hyperbola, adom[1]));
}

TEST(NurbsFromScene, PlaneConeParabola) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  const double s = 1.0 / std::sqrt(2.0);
  in.surface1.frame.origin = {0.0, 0.0, 1.0};
  in.surface1.frame.axis_x = {s, 0.0, s};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {-s, 0.0, s};
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = PlaneUV();
  in.uv2 = ConeUV();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  const auto* parabola = std::get_if<ParabolaData>(&out.curves.front().geometry);
  ASSERT_NE(parabola, nullptr);
  const auto nurbs = CurveToNurbs(out.curves.front());
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  ExpectConicResidualSmall(*nurbs, *parabola);
  const Vec2 adom = out.curves.front().ParameterDomain;
  ExpectEndpointsMatch(*nurbs, EvalAt(*parabola, adom[0]),
                       EvalAt(*parabola, adom[1]));
}

// =============================================================================
// Negative structure invariants
// =============================================================================

NurbsCurveData MakeNurbs(int degree, std::vector<Vec3> points,
                         std::vector<double> weights,
                         std::vector<double> knots) {
  NurbsCurveData n;
  n.degree = degree;
  n.control_points = std::move(points);
  n.weights = std::move(weights);
  n.knots = std::move(knots);
  return n;
}

TEST(NurbsValidity, RejectsBrokenStructures) {
  const double nan_v = std::numeric_limits<double>::quiet_NaN();
  const std::vector<Vec3> pts3 = {
    {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}
  };
  const std::vector<Vec3> pts2 = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
  const std::vector<double> w3 = {1.0, 0.7071067811865476, 1.0};
  const std::vector<double> w2 = {1.0, 1.0};
  const std::vector<double> k6 = {0.0, 0.0, 1.0, 1.0, 2.0, 2.0};
  const std::vector<double> k4 = {0.0, 0.0, 1.0, 1.0};

  EXPECT_FALSE(MakeNurbs(0, pts3, w3, k6).IsValid());
  EXPECT_FALSE(MakeNurbs(2, pts3, {1.0, 1.0}, k6).IsValid());
  EXPECT_FALSE(MakeNurbs(2, pts3, w3, k4).IsValid());
  EXPECT_FALSE(MakeNurbs(2, {{0.0, 0.0, 0.0}}, {1.0}, {0.0, 0.0, 1.0, 1.0})
                   .IsValid());
  EXPECT_FALSE(MakeNurbs(2, pts3, {1.0, 0.0, 1.0}, k6).IsValid());
  EXPECT_FALSE(MakeNurbs(2, pts3, {1.0, -0.5, 1.0}, k6).IsValid());
  EXPECT_FALSE(MakeNurbs(2, pts3, {1.0, nan_v, 1.0}, k6).IsValid());
  EXPECT_FALSE(MakeNurbs(2, pts3, w3,
                         {0.0, 0.0, nan_v, 1.0, 2.0, 2.0}).IsValid());
  EXPECT_FALSE(MakeNurbs(2, pts3, w3,
                         {0.0, 0.0, 1.0, 0.5, 2.0, 2.0}).IsValid());
  EXPECT_FALSE(MakeNurbs(2, pts3, w3,
                         {0.0, 0.1, 0.5, 1.0, 2.0, 2.0}).IsValid());
  EXPECT_FALSE(
      MakeNurbs(2, pts3, w3, {0.0, 0.0, 0.5, 0.4, 1.0, 1.0}).IsValid());
  EXPECT_FALSE(MakeNurbs(2,
                         {{0.0, 0.0, 0.0}, {nan_v, 0.0, 0.0},
                          {1.0, 1.0, 0.0}},
                         w3, k6).IsValid());
  EXPECT_FALSE(MakeNurbs(1, pts2, w2, {0.0, 0.0, 1.0, 2.0}).IsValid());
  NurbsCurveData empty;
  EXPECT_FALSE(empty.IsValid());
}

TEST(NurbsValidity, EvaluatorRejectsBrokenStructures) {
  const std::vector<Vec3> pts3 = {
    {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}
  };
  const std::vector<double> k6 = {0.0, 0.0, 1.0, 1.0, 2.0, 2.0};
  const NurbsCurveData mismatched =
      MakeNurbs(2, pts3, {1.0, 1.0}, k6);
  EXPECT_FALSE(EvaluateNurbsPoint(mismatched, 0.5).has_value());
  const NurbsCurveData bad_knots =
      MakeNurbs(2, pts3, {1.0, 1.0, 1.0},
                {0.0, 0.0, 0.5, 0.4, 1.0, 1.0});
  EXPECT_FALSE(EvaluateNurbsPoint(bad_knots, 0.5).has_value());
  NurbsCurveData empty;
  EXPECT_FALSE(EvaluateNurbsPoint(empty, 0.5).has_value());
}

// =============================================================================
// Geometry edge cases
// =============================================================================

TEST(NurbsEdges, TinyArcsRemainExact) {
  CircleData c;
  c.center = {0.0, 0.0, 0.0};
  c.normal = {0.0, 0.0, 1.0};
  c.axis_x = {1.0, 0.0, 0.0};
  c.radius = 2.0;
  for (const double span : {1e-6, 1e-8}) {
    SCOPED_TRACE(std::string("span=") + std::to_string(span));
    TrimmedCurve tc;
    tc.geometry = c;
    tc.ParameterDomain = {0.5, 0.5 + span};
    const auto nurbs = CurveToNurbs(tc);
    ASSERT_TRUE(nurbs.has_value());
    ASSERT_TRUE(nurbs->IsValid());
    EXPECT_EQ(nurbs->control_points.size(), 3u);
    ExpectConicResidualSmall(*nurbs, c);
    ExpectEndpointsMatch(*nurbs, EvalAt(c, 0.5), EvalAt(c, 0.5 + span));
    const double u_mid = 0.5 * (nurbs->ParameterDomain()[0]
                                + nurbs->ParameterDomain()[1]);
    const Vec3 mid = NurbsPointOrDie(*nurbs, u_mid);
    EXPECT_TRUE(std::isfinite(mid[0]) && std::isfinite(mid[1])
                && std::isfinite(mid[2]));
  }
}

TEST(NurbsEdges, NonQuadrantAlignedDomain) {
  CircleData c;
  c.center = {0.0, 0.0, 0.0};
  c.normal = {0.0, 0.0, 1.0};
  c.axis_x = {1.0, 0.0, 0.0};
  c.radius = 3.0;
  TrimmedCurve tc;
  tc.geometry = c;
  const double t0 = 0.1;
  const double t1 = 0.1 + 1.1 * kPi;
  tc.ParameterDomain = {t0, t1};
  const auto nurbs = CurveToNurbs(tc);
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  EXPECT_EQ(nurbs->control_points.size(), 7u);
  ExpectConicResidualSmall(*nurbs, c);
  ExpectEndpointsMatch(*nurbs, EvalAt(c, t0), EvalAt(c, t1));
  ExpectJointContinuity(*nurbs, 3u, c.radius);
}

TEST(NurbsEdges, ExtremeCircleScales) {
  CircleData c;
  c.center = {0.0, 0.0, 0.0};
  c.normal = {0.0, 0.0, 1.0};
  c.axis_x = {1.0, 0.0, 0.0};
  for (const double radius : {1e6, 1e-6}) {
    SCOPED_TRACE(std::string("radius=") + std::to_string(radius));
    c.radius = radius;
    TrimmedCurve tc;
    tc.geometry = c;
    tc.ParameterDomain = {0.0, kTwoPi};
    const auto nurbs = CurveToNurbs(tc);
    ASSERT_TRUE(nurbs.has_value());
    ASSERT_TRUE(nurbs->IsValid());
    const Vec2 dom = nurbs->ParameterDomain();
    double worst = 0.0;
    for (int i = 0; i < 501; ++i) {
      const double u = dom[0]
          + (dom[1] - dom[0]) * static_cast<double>(i) / 500.0;
      worst = std::max(worst, ResidualAt(c, NurbsPointOrDie(*nurbs, u)));
    }
    EXPECT_LE(worst / radius, kResidualTol) << "worst=" << worst;
    ExpectEndpointsMatch(*nurbs, EvalAt(c, dom[0]), EvalAt(c, dom[0]),
                         radius);
  }
}

TEST(NurbsEdges, HyperbolaLongDomainJoints) {
  HyperbolaData h;
  h.center = {0.0, 0.0, 0.0};
  h.axis_x = {1.0, 0.0, 0.0};
  h.axis_y = {0.0, 1.0, 0.0};
  h.a = 1.0;
  h.b = 1.0;
  h.branch = 1.0;
  TrimmedCurve tc;
  tc.geometry = h;
  tc.ParameterDomain = {-12.0, 12.0};
  const auto nurbs = CurveToNurbs(tc);
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  EXPECT_EQ(nurbs->control_points.size(), 13u);
  {
    const Vec2 dom = nurbs->ParameterDomain();
    double worst = 0.0;
    for (int i = 0; i < 1001; ++i) {
      const double u = dom[0]
          + (dom[1] - dom[0]) * static_cast<double>(i) / 1000.0;
      const Vec3 p = NurbsPointOrDie(*nurbs, u);
      const Vec3 d = VSub(p, h.center);
      const double px = VDot(d, h.axis_x);
      const double py = VDot(d, h.axis_y);
      const double f = (px / h.a) * (px / h.a) - (py / h.b) * (py / h.b) - 1.0;
      worst = std::max(worst, std::abs(f) / (px * px + py * py));
    }
    EXPECT_LE(worst, kResidualTol) << "worst=" << worst;
  }
  ExpectEndpointsMatch(*nurbs, EvalAt(h, -12.0), EvalAt(h, 12.0),
                       std::cosh(12.0));
  const Vec2 dom = nurbs->ParameterDomain();
  const double eps = 1e-9 * (dom[1] - dom[0]);
  const double delta = 1e-4 * (dom[1] - dom[0]);
  for (std::size_t i = 1; i < 6; ++i) {
    const double u = dom[0]
        + (dom[1] - dom[0]) * static_cast<double>(i) / 6.0;
    const Vec3 a = NurbsPointOrDie(*nurbs, u - eps);
    const Vec3 b = NurbsPointOrDie(*nurbs, u + eps);
    const double speed = VDist(NurbsPointOrDie(*nurbs, u + delta),
                               NurbsPointOrDie(*nurbs, u - delta))
        / (2.0 * delta);
    EXPECT_LE(VDist(a, b), 4.0 * eps * speed + 1e-9 * std::cosh(6.0))
        << "joint " << i;
  }
}


TEST(NurbsFromScene, PlaneConeEllipse) {
  IntersectionInput in;
  const double cb = std::cos(kPi / 6.0);
  const double sb = std::sin(kPi / 6.0);
  in.surface1 = Plane(0.0);
  in.surface1.frame.origin = {0.0, 0.0, 2.0};
  in.surface1.frame.axis_x = {cb, 0.0, -sb};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {sb, 0.0, cb};
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = PlaneUV();
  in.uv2 = ConeUV();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* ellipse = std::get_if<EllipseData>(&out.curves.front().geometry);
  ASSERT_NE(ellipse, nullptr);
  const auto nurbs = CurveToNurbs(out.curves.front());
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  ExpectConicResidualSmall(*nurbs, *ellipse);
}

TEST(NurbsFromScene, SphereConeCircle) {
  IntersectionInput in;
  in.surface1 = Cone(0.25 * kPi);
  in.surface2 = Sphere(3.0);
  in.uv1 = ConeUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  const auto nurbs = CurveToNurbs(out.curves.front());
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  ExpectConicResidualSmall(*nurbs, *circle);
}

TEST(NurbsFromScene, CylinderConeCoaxialCircle) {
  IntersectionInput in;
  in.surface1 = Cone(0.25 * kPi);
  in.surface2 = Cylinder(1.0);
  in.uv1 = ConeUV();
  in.uv2 = CylinderUV();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  const auto nurbs = CurveToNurbs(out.curves.front());
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  ExpectConicResidualSmall(*nurbs, *circle);
}

TEST(NurbsFromScene, PlaneCylinderTangentLineFromScene) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.origin = {1.0, 0.0, 0.0};
  in.surface1.frame.axis_x = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_y = {0.0, 0.0, 1.0};
  in.surface1.frame.axis_z = {1.0, 0.0, 0.0};
  in.surface2 = Cylinder(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = CylinderUV();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  const auto* line = std::get_if<LineData>(&out.curves.front().geometry);
  ASSERT_NE(line, nullptr);
  const auto nurbs = CurveToNurbs(out.curves.front());
  ASSERT_TRUE(nurbs.has_value());
  ASSERT_TRUE(nurbs->IsValid());
  ExpectConicResidualSmall(*nurbs, *line);
}

}  // namespace levins_lib
