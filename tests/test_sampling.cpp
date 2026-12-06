// =============================================================================
// levins_lib — sampling tests: public uniform sampler contract, raw Levin
// curve evaluation and derivatives, sampler behavior on solver curves
// =============================================================================
#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <optional>
#include <vector>

#include "levin_curves.h"
#include "levin_intersector.h"

namespace levins_lib {
namespace {

constexpr double kPi = 3.14159265358979323846;

RawLevinCurve MakeLineLevinCurve(double t0, double t1) {
  RawLevinCurve curve;
  curve.C1 = Mat4::zero();
  curve.C1(3, 0) = 1.0;
  curve.C1(0, 1) = 1.0;
  curve.C2 = Mat4::zero();
  curve.discriminant_poly = {0.0};
  curve.domain = {t0, t1};
  curve.is_positive_branch = true;
  return curve;
}

RawLevinCurve MakeCircleLevinCurve(double t0, double t1) {
  RawLevinCurve curve;
  curve.C1 = Mat4::zero();
  curve.C1(0, 0) = 1.0;
  curve.C1(0, 2) = -1.0;
  curve.C1(1, 1) = 2.0;
  curve.C1(3, 0) = 1.0;
  curve.C1(3, 2) = 1.0;
  curve.C2 = Mat4::zero();
  curve.discriminant_poly = {1.0};
  curve.domain = {t0, t1};
  curve.is_positive_branch = true;
  return curve;
}

RawLevinCurve MakeClosedLoopLevinCurve() {
  RawLevinCurve curve;
  curve.C1 = Mat4::zero();
  curve.C1(0, 1) = 1.0;
  curve.C1(0, 2) = -1.0;
  curve.C1(3, 0) = 1.0;
  curve.C2 = Mat4::zero();
  curve.discriminant_poly = {1.0};
  curve.domain = {0.0, 1.0};
  curve.is_positive_branch = true;
  return curve;
}

double VecNorm(const Vec3& v) {
  return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

double VecDist(const Vec3& a, const Vec3& b) {
  return VecNorm(Vec3{a[0] - b[0], a[1] - b[1], a[2] - b[2]});
}

}  // namespace

double PolylineLength(const SampledCurveData& d) {
  double L = 0.0;
  for (std::size_t i = 1; i < d.points.size(); ++i) {
    const Vec3& p = d.points[i - 1];
    const Vec3& q = d.points[i];
    L += std::sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) +
                   (p[2] - q[2]) * (p[2] - q[2]));
  }
  return L;
}

TEST(SampleLevinCurve, LineCountMatchesMinCount) {
  SolverConfig cfg;
  cfg.sample_min_count = 128;
  const auto data = SampleLevinCurve(MakeLineLevinCurve(0.0, 10.0), cfg);
  ASSERT_EQ(data.points.size(), 128u);
  ASSERT_EQ(data.parameters.size(), 128u);
  EXPECT_TRUE(data.IsValid());
  EXPECT_FALSE(data.is_periodic);
  double length = 0.0;
  for (std::size_t i = 1; i < data.points.size(); ++i) {
    length += VecDist(data.points[i - 1], data.points[i]);
  }
  EXPECT_NEAR(length, 10.0, 1e-6);
  for (std::size_t i = 1; i < data.parameters.size(); ++i) {
    EXPECT_GT(data.parameters[i], data.parameters[i - 1]);
  }
}

TEST(SampleLevinCurve, DegenerateDomainGivesEmpty) {
  SolverConfig cfg;
  const auto data = SampleLevinCurve(MakeLineLevinCurve(2.0, 2.0), cfg);
  EXPECT_TRUE(data.points.empty());
  EXPECT_FALSE(data.is_periodic);
  EXPECT_FALSE(data.IsValid());
}

TEST(SampleLevinCurve, ClosedEndpointsMarkedPeriodic) {
  SolverConfig cfg;
  cfg.sample_min_count = 16;
  const auto data = SampleLevinCurve(MakeClosedLoopLevinCurve(), cfg);
  ASSERT_EQ(data.points.size(), 16u);
  EXPECT_LT(VecDist(data.points.front(), data.points.back()), 1e-12);
  EXPECT_TRUE(data.is_periodic);
}

TEST(SampleLevinCurve, TangentsOptionalAndNormalized) {
  SolverConfig cfg;
  cfg.sample_min_count = 32;
  cfg.sample_with_tangents = true;
  const auto with_t = SampleLevinCurve(MakeLineLevinCurve(0.0, 5.0), cfg);
  ASSERT_EQ(with_t.tangents.size(), with_t.points.size());
  for (const auto& t : with_t.tangents) {
    EXPECT_NEAR(VecNorm(t), 1.0, 1e-12);
  }
  cfg.sample_with_tangents = false;
  const auto no_t = SampleLevinCurve(MakeLineLevinCurve(0.0, 5.0), cfg);
  EXPECT_TRUE(no_t.tangents.empty());
  EXPECT_EQ(no_t.points.size(), with_t.points.size());
}

TEST(EvaluateLevinCurve, DomainIsInclusiveAndClosedOutside) {
  const auto curve = MakeLineLevinCurve(0.0, 1.0);
  EXPECT_FALSE(EvaluateLevinCurve(curve, -0.1).has_value());
  EXPECT_FALSE(EvaluateLevinCurve(curve, 1.1).has_value());
  const auto p0 = EvaluateLevinCurve(curve, 0.0);
  const auto p1 = EvaluateLevinCurve(curve, 1.0);
  ASSERT_TRUE(p0.has_value());
  ASSERT_TRUE(p1.has_value());
  EXPECT_NEAR((*p0)[0], 0.0, 1e-15);
  EXPECT_NEAR((*p1)[0], 1.0, 1e-15);
  const auto mid = EvaluateLevinCurve(curve, 0.5);
  ASSERT_TRUE(mid.has_value());
  EXPECT_NEAR((*mid)[0], 0.5, 1e-15);
  EXPECT_NEAR((*mid)[1], 0.0, 1e-15);
}

TEST(EvaluateLevinCurve, NegativeDiscriminantRejected) {
  auto curve = MakeLineLevinCurve(0.0, 1.0);
  curve.discriminant_poly = {-1.0};
  EXPECT_FALSE(EvaluateLevinCurve(curve, 0.5).has_value());
  EXPECT_FALSE(EvaluateLevinCurveDerivative(curve, 0.5).has_value());
}

TEST(EvaluateLevinCurve, ZeroHomogeneousWeightRejected) {
  RawLevinCurve curve;
  curve.C1 = Mat4::zero();
  curve.C2 = Mat4::zero();
  curve.discriminant_poly = {1.0};
  curve.domain = {0.0, 1.0};
  EXPECT_FALSE(EvaluateLevinCurve(curve, 0.5).has_value());
  EXPECT_FALSE(EvaluateLevinCurveDerivative(curve, 0.5).has_value());
}

TEST(EvaluateLevinCurve, RationalCircleMatchesExactValues) {
  // Rational unit-circle parametrization x=(1-t^2)/(1+t^2), y=2t/(1+t^2):
  // t=0 maps to (1,0), t=1 to (0,1), hence (0.6, 0.8) at t=0.5.
  const auto curve = MakeCircleLevinCurve(0.0, 1.0);
  const auto mid = EvaluateLevinCurve(curve, 0.5);
  ASSERT_TRUE(mid.has_value());
  EXPECT_NEAR((*mid)[0], 0.6, 1e-15);
  EXPECT_NEAR((*mid)[1], 0.8, 1e-15);
  double worst = 0.0;
  for (int i = 0; i <= 100; ++i) {
    const double t = static_cast<double>(i) / 100.0;
    const auto p = EvaluateLevinCurve(curve, t);
    ASSERT_TRUE(p.has_value());
    worst = std::max(worst, std::abs(VecNorm(*p) - 1.0));
  }
  EXPECT_LE(worst, 1e-12);
}

TEST(EvaluateLevinCurve, TangentMatchesFiniteDifference) {
  const auto curve = MakeCircleLevinCurve(0.0, 1.0);
  const double t = 0.5;
  const auto tangent = EvaluateLevinCurveDerivative(curve, t);
  ASSERT_TRUE(tangent.has_value());
  EXPECT_NEAR(VecNorm(*tangent), 1.0, 1e-12);
  const double h = 1e-6;
  const auto p_plus = EvaluateLevinCurve(curve, t + h);
  const auto p_minus = EvaluateLevinCurve(curve, t - h);
  ASSERT_TRUE(p_plus.has_value());
  ASSERT_TRUE(p_minus.has_value());
  Vec3 fd{};
  for (int i = 0; i < 3; ++i) {
    fd[i] = ((*p_plus)[i] - (*p_minus)[i]) / (2.0 * h);
  }
  const double n = VecNorm(fd);
  ASSERT_GT(n, 0.0);
  double dot = 0.0;
  for (int i = 0; i < 3; ++i) {
    dot += (*tangent)[i] * fd[i] / n;
  }
  EXPECT_NEAR(std::abs(dot), 1.0, 1e-6);
}

TEST(EvaluateLevinCurve, DerivativeRejectedOutsideDomain) {
  const auto curve = MakeCircleLevinCurve(0.0, 1.0);
  EXPECT_FALSE(EvaluateLevinCurveDerivative(curve, -0.01).has_value());
  EXPECT_FALSE(EvaluateLevinCurveDerivative(curve, 1.01).has_value());
  EXPECT_TRUE(EvaluateLevinCurveDerivative(curve, 1.0).has_value());
}

TEST(SampleLevinCurve, SampleShortArcNotPeriodic) {
  SolverConfig cfg;
  const auto data = SampleLevinCurve(MakeLineLevinCurve(0.0, 5e-9), cfg);
  ASSERT_EQ(data.points.size(), cfg.sample_min_count);
  EXPECT_FALSE(data.is_periodic);
}

TEST(SampleLevinCurve, SampleRegularArcNotPeriodic) {
  SolverConfig cfg;
  const auto data = SampleLevinCurve(MakeLineLevinCurve(0.0, 10.0), cfg);
  ASSERT_EQ(data.points.size(), cfg.sample_min_count);
  EXPECT_FALSE(data.is_periodic);
  EXPECT_NEAR(PolylineLength(data), 10.0, 1e-6);
}

QuadricSurface TestPlane() {
  QuadricSurface s;
  s.type = SurfaceType::Plane;
  Mat4 m{};
  m(2, 3) = 0.5;
  m(3, 2) = 0.5;
  s.matrix = m;
  s.frame = LocalFrame::identity();
  return s;
}

QuadricSurface TestSphere(double radius) {
  QuadricSurface s;
  s.type = SurfaceType::Sphere;
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = 1.0;
  m(3, 3) = -radius * radius;
  s.matrix = m;
  s.frame = LocalFrame::identity();
  s.radius = radius;
  return s;
}

QuadricSurface TestCylinder(double radius) {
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

UVDomain TestBoxUV(double umin, double umax, double vmin, double vmax) {
  UVDomain d;
  d.u_range = {umin, umax};
  d.v_range = {vmin, vmax};
  return d;
}

UVDomain TestPeriodicUV(double umin, double umax, double vmin, double vmax) {
  UVDomain d = TestBoxUV(umin, umax, vmin, vmax);
  d.u_periodic = true;
  return d;
}

SolverConfig TestCfg(double abs_tol, bool recognize, bool tangents) {
  SolverConfig c;
  c.absolute_tolerance = abs_tol;
  c.relative_tolerance = 1e-9;
  c.sample_min_count = 64;
  c.sample_max_count = 4096;
  c.recognize_analytic = recognize;
  c.trim_by_uv = true;
  c.sample_with_tangents = tangents;
  return c;
}

IntersectionInput SteinmetzInput() {
  IntersectionInput in;
  in.surface1 = TestCylinder(1.0);
  in.surface2 = TestCylinder(2.0);
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.0, -1.0};
  in.surface2.frame.axis_z = {0.0, 1.0, 0.0};
  in.uv1 = TestPeriodicUV(0.0, 2.0 * kPi, -5.0, 5.0);
  in.uv2 = TestPeriodicUV(0.0, 2.0 * kPi, -5.0, 5.0);
  return in;
}

IntersectionInput CircleInput(const UVDomain& sphere_uv) {
  IntersectionInput in;
  in.surface1 = TestPlane();
  in.surface2 = TestSphere(1.0);
  in.uv1 = TestBoxUV(-20.0, 20.0, -20.0, 20.0);
  in.uv2 = sphere_uv;
  return in;
}

IntersectionInput HyperbolaInput() {
  IntersectionInput in;
  const double cb = std::cos(kPi / 3.0);
  const double sb = std::sin(kPi / 3.0);
  QuadricSurface plane;
  plane.type = SurfaceType::Plane;
  Mat4 pm{};
  pm(2, 3) = 0.5;
  pm(3, 2) = 0.5;
  plane.matrix = pm;
  plane.frame = LocalFrame::identity();
  plane.frame.axis_x = {cb, 0.0, -sb};
  plane.frame.axis_y = {0.0, 1.0, 0.0};
  plane.frame.axis_z = {sb, 0.0, cb};
  in.surface1 = plane;
  in.surface2 = TestCylinder(1.0);
  in.surface2.type = SurfaceType::Cone;
  Mat4 cm{};
  cm(0, 0) = 1.0;
  cm(1, 1) = 1.0;
  cm(2, 2) = -1.0;
  in.surface2.matrix = cm;
  in.surface2.frame = LocalFrame::identity();
  in.surface2.frame.origin = {0.0, 0.0, 3.0};
  in.surface2.radius = 1.0;
  in.surface2.cone_half_angle = 0.25 * kPi;
  in.uv1 = TestBoxUV(-20.0, 20.0, -20.0, 20.0);
  in.uv2 = TestPeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  return in;
}

double VDist(const Vec3& a, const Vec3& b) {
  const double dx = a[0] - b[0];
  const double dy = a[1] - b[1];
  const double dz = a[2] - b[2];
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

TEST(SampleLevinCurve, SteinmetzCurvesPeriodicEndpointsMeet) {
  const auto in = SteinmetzInput();
  const auto out = IntersectQuadrics(in, TestCfg(1e-7, false, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  for (const auto& tc : out.curves) {
    const auto* sampled = std::get_if<SampledCurveData>(&tc.geometry);
    ASSERT_NE(sampled, nullptr);
    EXPECT_TRUE(tc.is_periodic);
    EXPECT_TRUE(sampled->IsValid());
    double max_step = 0.0;
    for (std::size_t i = 1; i < sampled->points.size(); ++i) {
      const Vec3& p = sampled->points[i - 1];
      const Vec3& q = sampled->points[i];
      max_step = std::max(max_step, VDist(p, q));
    }
    EXPECT_LE(VDist(sampled->points.front(), sampled->points.back()),
              2.0 * max_step);
  }
}

TEST(SampleLevinCurve, HyperbolaBranchesNonPeriodic) {
  const auto in = HyperbolaInput();
  const auto out = IntersectQuadrics(in, TestCfg(1e-9, true, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  for (const auto& tc : out.curves) {
    EXPECT_FALSE(tc.is_periodic);
    EXPECT_FALSE(tc.IsClosed());
    if (const auto* sampled = std::get_if<SampledCurveData>(&tc.geometry)) {
      EXPECT_GE(sampled->points.size(), 2u);
    }
  }
}

TEST(SampleLevinCurve, SampleWithTangentsOffNoTangentVectors) {
  const auto in = SteinmetzInput();
  const auto without = IntersectQuadrics(in, TestCfg(1e-7, false, false));
  ASSERT_EQ(without.status, ErrorCode::Success);
  ASSERT_EQ(without.curves.size(), 2u);
  for (const auto& tc : without.curves) {
    const auto* sampled = std::get_if<SampledCurveData>(&tc.geometry);
    ASSERT_NE(sampled, nullptr);
    EXPECT_TRUE(sampled->tangents.empty());
  }
  const auto with = IntersectQuadrics(in, TestCfg(1e-7, false, true));
  ASSERT_EQ(with.status, ErrorCode::Success);
  for (const auto& tc : with.curves) {
    const auto* sampled = std::get_if<SampledCurveData>(&tc.geometry);
    ASSERT_NE(sampled, nullptr);
    ASSERT_EQ(sampled->tangents.size(), sampled->points.size());
    for (const auto& t : sampled->tangents) {
      const double m = std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
      EXPECT_NEAR(m, 1.0, 1e-9);
    }
  }
}

TEST(SampleLevinCurve, MinCountRespectedOnSolverCurves) {
  auto in = CircleInput(TestPeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi));
  SolverConfig cfg = TestCfg(1e-7, false, true);
  cfg.sample_min_count = 128;
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* sampled = std::get_if<SampledCurveData>(&out.curves.front().geometry);
  ASSERT_NE(sampled, nullptr);
  EXPECT_GE(sampled->points.size(), 128u);
}

TEST(SampleLevinCurve, TangentsOrthogonalToRadiusOnCircleArc) {
  auto in = CircleInput(TestPeriodicUV(0.0, 0.5 * kPi, -0.5 * kPi, 0.5 * kPi));
  const auto out = IntersectQuadrics(in, TestCfg(1e-7, false, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* sampled = std::get_if<SampledCurveData>(&out.curves.front().geometry);
  ASSERT_NE(sampled, nullptr);
  ASSERT_FALSE(sampled->tangents.empty());
  const std::size_t n = sampled->points.size();
  for (std::size_t i = 0; i < n; ++i) {
    const Vec3& p = sampled->points[i];
    const Vec3& t = sampled->tangents[i];
    const double m = std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
    ASSERT_NEAR(m, 1.0, 1e-9);
    const double dot = t[0] * p[0] + t[1] * p[1] + t[2] * p[2];
    if (i == 0 || i == n - 1) {
      // The ruling rule makes endpoint tangents exact at the junctions,
      // and the interior formula is exactly orthogonal on a centered
      // circle, so the FD-accuracy relaxation is no longer needed.
      EXPECT_LE(std::abs(dot), 1e-6)
          << "endpoint tangent must stay tangential";
    } else {
      EXPECT_NEAR(std::abs(dot), 0.0, 1e-6);
    }
  }
}

}  // namespace levins_lib
