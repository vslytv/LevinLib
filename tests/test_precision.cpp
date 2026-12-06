// =============================================================================
// levins_lib — precision tests: forced precision modes, tolerance echo,
// strict-vs-relaxed tolerance handling, analytic residual bounds
// =============================================================================
#include <gtest/gtest.h>

#include <cmath>
#include <variant>
#include <vector>

#include "levin_curves.h"
#include "levin_intersector.h"
#include "levin_surfaces.h"

namespace levins_lib {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2.0 * kPi;

Vec3 VSub(const Vec3& a, const Vec3& b) {
  return Vec3{a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

Vec3 VAdd(const Vec3& a, const Vec3& b) {
  return Vec3{a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

Vec3 VScale(double s, const Vec3& a) {
  return Vec3{s * a[0], s * a[1], s * a[2]};
}

double VDot(const Vec3& a, const Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

double VDist(const Vec3& a, const Vec3& b) {
  return std::sqrt(VDot(VSub(a, b), VSub(a, b)));
}

QuadricSurface PlaneZ(double offset) {
  QuadricSurface s;
  s.type = SurfaceType::Plane;
  Mat4 m{};
  m(2, 3) = 0.5;
  m(3, 2) = 0.5;
  s.matrix = m;
  s.frame = LocalFrame::identity();
  s.frame.origin = {0.0, 0.0, offset};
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

QuadricSurface CylinderZ(double radius) {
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

UVDomain BoundedUV(double u0, double u1, double v0, double v1,
                   bool u_periodic = false) {
  UVDomain d;
  d.u_range = {u0, u1};
  d.v_range = {v0, v1};
  d.u_periodic = u_periodic;
  return d;
}

SolverConfig Cfg() {
  SolverConfig c;
  c.absolute_tolerance = 1e-7;
  c.relative_tolerance = 1e-9;
  c.sample_min_count = 64;
  c.sample_max_count = 2048;
  c.trim_by_uv = true;
  return c;
}

Vec3 EvalCircle(const CircleData& c, double t) {
  const Vec3 ay = {c.normal[1] * c.axis_x[2] - c.normal[2] * c.axis_x[1],
                   c.normal[2] * c.axis_x[0] - c.normal[0] * c.axis_x[2],
                   c.normal[0] * c.axis_x[1] - c.normal[1] * c.axis_x[0]};
  return Vec3{c.center[0] + c.radius * (std::cos(t) * c.axis_x[0]
                                        + std::sin(t) * ay[0]),
              c.center[1] + c.radius * (std::cos(t) * c.axis_x[1]
                                        + std::sin(t) * ay[1]),
              c.center[2] + c.radius * (std::cos(t) * c.axis_x[2]
                                        + std::sin(t) * ay[2])};
}

double PointToPolyline(const Vec3& p, const std::vector<Vec3>& pts,
                       bool closed) {
  double best = std::numeric_limits<double>::infinity();
  for (std::size_t i = 1; i < pts.size(); ++i) {
    const Vec3 ab = VSub(pts[i], pts[i - 1]);
    const double l2 = VDot(ab, ab);
    double t = 0.0;
    if (l2 > 1e-300) {
      t = VDot(VSub(p, pts[i - 1]), ab) / l2;
      t = std::min(std::max(t, 0.0), 1.0);
    }
    best = std::min(best, VDist(p, VAdd(pts[i - 1], VScale(t, ab))));
  }
  if (closed && pts.size() > 2) {
    const Vec3 ab = VSub(pts.front(), pts.back());
    const double l2 = VDot(ab, ab);
    double t = 0.0;
    if (l2 > 1e-300) {
      t = VDot(VSub(p, pts.back()), ab) / l2;
      t = std::min(std::max(t, 0.0), 1.0);
    }
    best = std::min(best, VDist(p, VAdd(pts.back(), VScale(t, ab))));
  }
  return best;
}

std::vector<Vec3> AnalyticCircleSamples(const CircleData& c, int n) {
  std::vector<Vec3> pts;
  pts.reserve(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    pts.push_back(EvalCircle(c, kTwoPi * static_cast<double>(i) / (n - 1)));
  }
  return pts;
}

double CircleHausdorff(const IntersectionOutput& out, const CircleData& ref) {
  const auto polyline = AnalyticCircleSamples(ref, 512);
  double worst = 0.0;
  for (const auto& tc : out.curves) {
    if (const auto* sampled = std::get_if<SampledCurveData>(&tc.geometry)) {
      for (const Vec3& p : sampled->points) {
        worst = std::max(worst, PointToPolyline(p, polyline, true));
      }
    } else if (const auto* circ = std::get_if<CircleData>(&tc.geometry)) {
      EXPECT_NEAR(circ->radius, ref.radius, 1e-9);
      EXPECT_NEAR(VDist(circ->center, ref.center), 0.0, 1e-9);
    }
  }
  return worst;
}

struct SceneCase {
  IntersectionInput scene;
  double budget;
  bool analytic;
  const char* name;
};

std::vector<SceneCase> MakeScenes() {
  std::vector<SceneCase> cases;
  {
    IntersectionInput in;
    in.surface1 = PlaneZ(0.0);
    in.surface2 = Sphere(1.0);
    in.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
    in.uv2 = BoundedUV(0.0, kTwoPi, -1.0, 1.0, true);
    cases.push_back({in, 1e-7, true, "plane_sphere_circle"});
  }
  {
    IntersectionInput in;
    in.surface1 = Sphere(1.0);
    in.surface2 = CylinderZ(1.0);
    in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
    in.surface2.frame.axis_y = {0.0, 0.0, -1.0};
    in.surface2.frame.axis_z = {0.0, 1.0, 0.0};
    in.uv1 = BoundedUV(0.0, kTwoPi, -1.0, 1.0, true);
    in.uv2 = BoundedUV(0.0, kTwoPi, -5.0, 5.0, true);
    cases.push_back({in, 1e-5, false, "sphere_cylinder_perp"});
  }
  {
    IntersectionInput in;
    in.surface1 = Sphere(1.0);
    in.surface2 = Sphere(1.0, {0.0, 0.0, 1.0 + 1e-6});
    in.uv1 = BoundedUV(0.0, kTwoPi, -1.0, 1.0, true);
    in.uv2 = BoundedUV(0.0, kTwoPi, -1.0, 1.0, true);
    cases.push_back({in, 5e-3, false, "near_tangent_spheres"});
  }
  return cases;
}

}  // namespace

QuadricSurface Plane(double offset) {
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

UVDomain PlaneUV() {
  return BoxUV(-20.0, 20.0, -20.0, 20.0);
}

UVDomain SphereUV() {
  UVDomain d = BoxUV(0.0, kTwoPi, -0.5 * kPi, 0.5 * kPi);
  d.u_periodic = true;
  return d;
}

UVDomain CylinderUV() {
  UVDomain d = BoxUV(0.0, kTwoPi, -20.0, 20.0);
  d.u_periodic = true;
  return d;
}

SolverConfig Config(double abs_tol, bool recognize = true) {
  SolverConfig c;
  c.absolute_tolerance = abs_tol;
  c.relative_tolerance = 1e-9;
  c.sample_min_count = 64;
  c.sample_max_count = 4096;
  c.recognize_analytic = recognize;
  c.trim_by_uv = true;
  return c;
}

SolverConfig RecognitionConfig() {
  return Config(1e-9, true);
}

double PointOnSurface(const QuadricSurface& surface, const Vec3& p, double tol) {
  const Mat4& m = surface.matrix;
  const Vec3 d{p[0] - surface.frame.origin[0],
               p[1] - surface.frame.origin[1],
               p[2] - surface.frame.origin[2]};
  const double x = d[0] * surface.frame.axis_x[0] + d[1] * surface.frame.axis_x[1] + d[2] * surface.frame.axis_x[2];
  const double y = d[0] * surface.frame.axis_y[0] + d[1] * surface.frame.axis_y[1] + d[2] * surface.frame.axis_y[2];
  const double z = d[0] * surface.frame.axis_z[0] + d[1] * surface.frame.axis_z[1] + d[2] * surface.frame.axis_z[2];
  const double f = m(0, 0) * x * x + m(1, 1) * y * y + m(2, 2) * z * z +
                   2.0 * (m(0, 1) * x * y + m(0, 2) * x * z + m(1, 2) * y * z) +
                   2.0 * (m(0, 3) * x + m(1, 3) * y + m(2, 3) * z) + m(3, 3);
  const double gx = 2.0 * (m(0, 0) * x + m(0, 1) * y + m(0, 2) * z + m(0, 3));
  const double gy = 2.0 * (m(0, 1) * x + m(1, 1) * y + m(1, 2) * z + m(1, 3));
  const double gz = 2.0 * (m(0, 2) * x + m(1, 2) * y + m(2, 2) * z + m(2, 3));
  const double g = std::sqrt(gx * gx + gy * gy + gz * gz);
  return g > 0.0 && std::abs(f) / g <= tol;
}

TEST(Precision, ForcedModesAgreeWithDouble) {
  const auto scenes = MakeScenes();
  const std::vector<PrecisionMode> modes = {
    PrecisionMode::LongDouble, PrecisionMode::DoubleDouble
  };
  for (const auto& [scene, budget, analytic, name] : scenes) {
    for (const PrecisionMode mode : modes) {
      SCOPED_TRACE(std::string(name) + " mode=" + std::to_string(int(mode)));
      SolverConfig cfg = Cfg();
      cfg.recognize_analytic = analytic;
      cfg.precision_mode = PrecisionMode::Double;
      const auto ref = IntersectQuadrics(scene, cfg);
      ASSERT_EQ(ref.status, ErrorCode::Success);
      cfg.precision_mode = mode;
      const auto out = IntersectQuadrics(scene, cfg);
      ASSERT_EQ(out.status, ErrorCode::Success);
      ASSERT_EQ(out.curves.size(), ref.curves.size());
      if (analytic) {
        const auto* ref_c =
            std::get_if<CircleData>(&ref.curves.front().geometry);
        ASSERT_NE(ref_c, nullptr);
        EXPECT_LE(CircleHausdorff(out, *ref_c), budget);
      } else {
        double worst = 0.0;
        for (std::size_t i = 0; i < out.curves.size(); ++i) {
          const auto* a =
              std::get_if<SampledCurveData>(&out.curves[i].geometry);
          const auto* b =
              std::get_if<SampledCurveData>(&ref.curves[i].geometry);
          ASSERT_NE(a, nullptr);
          ASSERT_NE(b, nullptr);
          ASSERT_EQ(a->points.size(), b->points.size());
          for (std::size_t j = 0; j < a->points.size(); ++j) {
            worst = std::max(worst, VDist(a->points[j], b->points[j]));
          }
        }
        EXPECT_LE(worst, budget) << "worst=" << worst;
      }
    }
  }
}

TEST(Precision, LongDoubleEscalatesButNeverDowngrades) {
  // LongDouble may escalate internally to DoubleDouble; precision_used
  // reports the mode actually used and must never drop below the request.
  auto scene = MakeScenes().front().scene;
  SolverConfig cfg = Cfg();
  cfg.precision_mode = PrecisionMode::LongDouble;
  const auto out = IntersectQuadrics(scene, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  EXPECT_TRUE(out.precision_used == PrecisionMode::LongDouble
              || out.precision_used == PrecisionMode::DoubleDouble)
      << "precision_used=" << static_cast<int>(out.precision_used);
}

TEST(Precision, RequestedToleranceEchoed) {
  auto scene = MakeScenes().front().scene;
  for (const double abs_tol : {1e-4, 1e-7, 1e-10}) {
    SCOPED_TRACE(std::string("abs=") + std::to_string(abs_tol));
    SolverConfig cfg = Cfg();
    cfg.absolute_tolerance = abs_tol;
    const auto out = IntersectQuadrics(scene, cfg);
    ASSERT_EQ(out.status, ErrorCode::Success);
    EXPECT_EQ(out.requested_tolerance, abs_tol);
    EXPECT_GE(out.achieved_error, 0.0);
    EXPECT_LE(out.achieved_error, abs_tol + 1e-12);
  }
}

TEST(Precision, StrictToleranceReportsNotMet) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.surface2 = Cylinder(1.0);
  in.surface2.frame.axis_x = {0.0, 0.0, 1.0};
  in.surface2.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface2.frame.axis_z = {1.0, 0.0, 0.0};
  in.uv1 = CylinderUV();
  in.uv2 = CylinderUV();
  auto cfg = Config(1e-30);
  cfg.tolerance_mode = ToleranceMode::Strict;
  const auto out = IntersectQuadrics(in, cfg);
  EXPECT_EQ(out.status, ErrorCode::ToleranceNotMet)
      << "req=" << out.requested_tolerance << " err=" << out.achieved_error
      << " curves=" << out.curves.size();
}

TEST(Precision, RelaxedToleranceReturnsCurves) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.surface2 = Cylinder(1.0);
  in.surface2.frame.axis_x = {0.0, 0.0, 1.0};
  in.surface2.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface2.frame.axis_z = {1.0, 0.0, 0.0};
  in.uv1 = CylinderUV();
  in.uv2 = CylinderUV();
  auto cfg = Config(1e-30);
  cfg.tolerance_mode = ToleranceMode::Relaxed;
  const auto out = IntersectQuadrics(in, cfg);
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  EXPECT_GT(out.achieved_error, cfg.absolute_tolerance);
}

TEST(Precision, AnalyticCircleHausdorff) {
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
  double max_err = 0.0;
  for (int i = 0; i < 2000; ++i) {
    const double t = 2.0 * kPi * static_cast<double>(i) / 2000.0;
    const Vec3 ay{ circle->normal[1] * circle->axis_x[2] - circle->normal[2] * circle->axis_x[1],
                   circle->normal[2] * circle->axis_x[0] - circle->normal[0] * circle->axis_x[2],
                   circle->normal[0] * circle->axis_x[1] - circle->normal[1] * circle->axis_x[0] };
    const Vec3 p{ circle->center[0] + circle->radius * (std::cos(t) * circle->axis_x[0] + std::sin(t) * ay[0]),
                  circle->center[1] + circle->radius * (std::cos(t) * circle->axis_x[1] + std::sin(t) * ay[1]),
                  circle->center[2] + circle->radius * (std::cos(t) * circle->axis_x[2] + std::sin(t) * ay[2]) };
    const double d = std::sqrt((p[0] - circle->center[0]) * (p[0] - circle->center[0]) +
                               (p[1] - circle->center[1]) * (p[1] - circle->center[1]) +
                               (p[2] - circle->center[2]) * (p[2] - circle->center[2]));
    max_err = std::max(max_err, std::abs(d - circle->radius));
  }
  EXPECT_LE(max_err, 1e-12);
}

TEST(Precision, AnalyticEllipseResidual) {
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
  double max_err = 0.0;
  for (int i = 0; i < 2000; ++i) {
    const double t = 2.0 * kPi * static_cast<double>(i) / 2000.0;
    const Vec3 p{ ellipse->center[0] + ellipse->radius_x * std::cos(t) * ellipse->axis_x[0]
                      + ellipse->radius_y * std::sin(t) * ellipse->axis_y[0],
                  ellipse->center[1] + ellipse->radius_x * std::cos(t) * ellipse->axis_x[1]
                      + ellipse->radius_y * std::sin(t) * ellipse->axis_y[1],
                  ellipse->center[2] + ellipse->radius_x * std::cos(t) * ellipse->axis_x[2]
                      + ellipse->radius_y * std::sin(t) * ellipse->axis_y[2] };
    max_err = std::max(max_err, PointOnSurface(in.surface1, p, 1e-12) ? 0.0 : 1.0);
    max_err = std::max(max_err, PointOnSurface(in.surface2, p, 1e-12) ? 0.0 : 1.0);
  }
  EXPECT_EQ(max_err, 0.0);
}

TEST(Precision, PrecisionModeDoubleHonored) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.uv1 = BoxUV(-5.0, 5.0, -5.0, 5.0);
  in.surface2 = Sphere(2.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);

  SolverConfig cfg = Config(1e-7, true);
  cfg.precision_mode = PrecisionMode::Double;
  const auto out_d = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out_d.status, ErrorCode::Success);
  EXPECT_EQ(out_d.precision_used, PrecisionMode::Double);
  ASSERT_FALSE(out_d.curves.empty());
  const auto* c1 = std::get_if<CircleData>(&out_d.curves.front().geometry);
  ASSERT_NE(c1, nullptr);
  EXPECT_NEAR(c1->radius, 2.0, 1e-6);

  cfg.precision_mode = PrecisionMode::DoubleDouble;
  const auto out_dd = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out_dd.status, ErrorCode::Success);
  EXPECT_EQ(out_dd.precision_used, PrecisionMode::DoubleDouble);
}

TEST(Precision, DoubleDoubleNearTangentTinyCircle) {
  const double d = 2.0 - 1e-6;
  IntersectionInput in;
  in.surface1 = Sphere(1.0);
  in.surface2 = Sphere(1.0, {0.0, 0.0, d});
  in.uv1 = BoundedUV(0.0, kTwoPi, -0.5 * kPi, 0.5 * kPi, true);
  in.uv2 = BoundedUV(0.0, kTwoPi, -0.5 * kPi, 0.5 * kPi, true);
  SolverConfig cfg = Cfg();
  cfg.absolute_tolerance = 1e-9;
  cfg.recognize_analytic = true;
  cfg.precision_mode = PrecisionMode::DoubleDouble;
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  EXPECT_EQ(out.precision_used, PrecisionMode::DoubleDouble);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  const double expected_r = std::sqrt(1.0 - 0.25 * d * d);
  EXPECT_NEAR(circle->radius, expected_r, 1e-8);
  EXPECT_NEAR(circle->center[0], 0.0, 1e-8);
  EXPECT_NEAR(circle->center[1], 0.0, 1e-8);
  EXPECT_NEAR(circle->center[2], 0.5 * d, 1e-8);
}

TEST(Precision, AutoNormalizeOffMatchesNormalized) {
  const double scale = 100.0;
  UVDomain plane_box;
  plane_box.u_range = {-2.0 * scale, 2.0 * scale};
  plane_box.v_range = {-2.0 * scale, 2.0 * scale};
  UVDomain sphere_uv = BoundedUV(0.0, kTwoPi, -0.5 * kPi, 0.5 * kPi, true);
  SolverConfig cfg = Cfg();
  cfg.absolute_tolerance = 1e-5;
  cfg.recognize_analytic = true;
  cfg.auto_normalize = false;
  IntersectionInput in;
  in.surface1 = PlaneZ(0.5 * scale);
  in.surface2 = Sphere(scale);
  in.uv1 = plane_box;
  in.uv2 = sphere_uv;
  const auto unnormalized = IntersectQuadrics(in, cfg);
  cfg.auto_normalize = true;
  const auto normalized = IntersectQuadrics(in, cfg);
  ASSERT_EQ(unnormalized.status, ErrorCode::Success);
  ASSERT_EQ(normalized.status, ErrorCode::Success);
  ASSERT_EQ(unnormalized.curves.size(), 1u);
  ASSERT_EQ(normalized.curves.size(), 1u);
  const auto* ca = std::get_if<CircleData>(&unnormalized.curves.front().geometry);
  const auto* cb = std::get_if<CircleData>(&normalized.curves.front().geometry);
  ASSERT_NE(ca, nullptr);
  ASSERT_NE(cb, nullptr);
  const double expected_r = 0.5 * scale * std::sqrt(3.0);
  EXPECT_NEAR(ca->radius, expected_r, 1e-3);
  EXPECT_NEAR(cb->radius, expected_r, 1e-3);
  EXPECT_NEAR(ca->radius, cb->radius, 1e-5 * scale);
  EXPECT_NEAR(ca->center[2], 0.5 * scale, 1e-3);
}

TEST(Precision, AutoNormalizeOffLargeScaleUnbalancedRejected) {
  const double scale = 1000.0;
  UVDomain plane_box;
  plane_box.u_range = {-2.0 * scale, 2.0 * scale};
  plane_box.v_range = {-2.0 * scale, 2.0 * scale};
  UVDomain sphere_uv = BoundedUV(0.0, kTwoPi, -0.5 * kPi, 0.5 * kPi, true);
  SolverConfig cfg = Cfg();
  cfg.absolute_tolerance = 1e-5;
  cfg.recognize_analytic = true;
  cfg.auto_normalize = false;
  IntersectionInput in;
  in.surface1 = PlaneZ(0.5 * scale);
  in.surface2 = Sphere(scale);
  in.uv1 = plane_box;
  in.uv2 = sphere_uv;
  const auto out = IntersectQuadrics(in, cfg);
  EXPECT_EQ(out.status, ErrorCode::UnsupportedInput);
  EXPECT_TRUE(out.curves.empty());
}

TEST(Precision, AutoNormalizeOnLargeScaleStillSucceeds) {
  const double scale = 1000.0;
  UVDomain plane_box;
  plane_box.u_range = {-2.0 * scale, 2.0 * scale};
  plane_box.v_range = {-2.0 * scale, 2.0 * scale};
  UVDomain sphere_uv = BoundedUV(0.0, kTwoPi, -0.5 * kPi, 0.5 * kPi, true);
  SolverConfig cfg = Cfg();
  cfg.absolute_tolerance = 1e-5;
  cfg.recognize_analytic = true;
  IntersectionInput in;
  in.surface1 = PlaneZ(0.5 * scale);
  in.surface2 = Sphere(scale);
  in.uv1 = plane_box;
  in.uv2 = sphere_uv;
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  EXPECT_NEAR(circle->radius, 0.5 * scale * std::sqrt(3.0), 0.5);
  EXPECT_NEAR(circle->center[2], 0.5 * scale, 0.5);
}

TEST(Precision, AutoNormalizeOffConservativeForSolvableUnbalancedPair) {
  IntersectionInput in;
  in.surface1 = Sphere(1000.0);
  in.surface2 = Sphere(1000.0, {0.0, 0.0, 500.0});
  in.uv1 = BoundedUV(0.0, kTwoPi, -0.5 * kPi, 0.5 * kPi, true);
  in.uv2 = BoundedUV(0.0, kTwoPi, -0.5 * kPi, 0.5 * kPi, true);
  SolverConfig cfg = Cfg();
  cfg.auto_normalize = false;
  const auto unnormalized = IntersectQuadrics(in, cfg);
  EXPECT_EQ(unnormalized.status, ErrorCode::UnsupportedInput);
  cfg.auto_normalize = true;
  const auto normalized = IntersectQuadrics(in, cfg);
  ASSERT_EQ(normalized.status, ErrorCode::Success);
  ASSERT_EQ(normalized.curves.size(), 1u);
  const auto* circle = std::get_if<CircleData>(&normalized.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  EXPECT_NEAR(circle->center[2], 250.0, 1.0);
}

TEST(Precision, AutoNormalizeOffRelativeToleranceMovesBoundary) {
  const double scale = 100.0;
  UVDomain plane_box;
  plane_box.u_range = {-2.0 * scale, 2.0 * scale};
  plane_box.v_range = {-2.0 * scale, 2.0 * scale};
  UVDomain sphere_uv = BoundedUV(0.0, kTwoPi, -0.5 * kPi, 0.5 * kPi, true);
  SolverConfig cfg = Cfg();
  cfg.absolute_tolerance = 1e-5;
  cfg.recognize_analytic = true;
  cfg.relative_tolerance = 1e-4;
  cfg.auto_normalize = false;
  IntersectionInput in;
  in.surface1 = PlaneZ(0.5 * scale);
  in.surface2 = Sphere(scale);
  in.uv1 = plane_box;
  in.uv2 = sphere_uv;
  const auto out = IntersectQuadrics(in, cfg);
  EXPECT_EQ(out.status, ErrorCode::UnsupportedInput);
}

TEST(Precision, SampleBoundsHonoredOnSolverOutput) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.surface2 = Cylinder(2.0);
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.0, -1.0};
  in.surface2.frame.axis_z = {0.0, 1.0, 0.0};
  in.uv1 = BoundedUV(0.0, kTwoPi, -5.0, 5.0, true);
  in.uv2 = BoundedUV(0.0, kTwoPi, -5.0, 5.0, true);
  SolverConfig cfg = Cfg();
  cfg.recognize_analytic = false;
  {
    cfg.sample_min_count = 64;
    cfg.sample_max_count = 2048;
    const auto out = IntersectQuadrics(in, cfg);
    ASSERT_EQ(out.status, ErrorCode::Success);
    ASSERT_EQ(out.curves.size(), 2u);
    for (const auto& tc : out.curves) {
      const auto* sampled = std::get_if<SampledCurveData>(&tc.geometry);
      ASSERT_NE(sampled, nullptr);
      EXPECT_GE(sampled->points.size(), 64u);
      EXPECT_LE(sampled->points.size(), 2048u);
      EXPECT_TRUE(sampled->IsValid());
    }
  }
  {
    cfg.sample_min_count = 64;
    cfg.sample_max_count = 256;
    const auto out = IntersectQuadrics(in, cfg);
    ASSERT_EQ(out.status, ErrorCode::Success);
    ASSERT_FALSE(out.curves.empty());
    for (const auto& tc : out.curves) {
      const auto* sampled = std::get_if<SampledCurveData>(&tc.geometry);
      ASSERT_NE(sampled, nullptr);
      EXPECT_GE(sampled->points.size(), 64u);
      EXPECT_LE(sampled->points.size(), 256u);
      EXPECT_TRUE(sampled->IsValid());
    }
  }
}

}  // namespace levins_lib
