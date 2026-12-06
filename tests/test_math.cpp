// =============================================================================
// levins_lib — white-box tests of the math core: root pipeline, DD
// arithmetic, Sturm sequences, pencil members, DL curves, direct recognition
// =============================================================================
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "levin_internal.h"
#include "levin_intersector.h"
#include "levin_surfaces.h"

namespace levins_lib {
namespace {

constexpr double kPi = 3.14159265358979323846;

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

Mat4 ConeMatrix45() {
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = -1.0;
  return m;
}

Mat4 CylinderMatrix(double radius) {
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(3, 3) = -radius * radius;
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

QuadricSurface Cone45() {
  QuadricSurface s;
  s.type = SurfaceType::Cone;
  s.matrix = ConeMatrix45();
  s.frame = LocalFrame::identity();
  s.radius = 1.0;
  s.cone_half_angle = 0.25 * kPi;
  return s;
}

double PointSurfaceError(const QuadricSurface& surface, const Vec3& p) {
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
  return (g > 0.0) ? std::abs(f) / g : std::abs(f);
}

}  // namespace

TEST(Math, QuadrupleRootRecovered) {
  const std::vector<double> coefs = {16.0, -32.0, 24.0, -8.0, 1.0};  // (x-2)^4
  const auto roots = internal::math::RealRootsWithMultiplicity(coefs, 1e-9);
  ASSERT_EQ(roots.size(), 1u);
  EXPECT_NEAR(roots[0].value, 2.0, 1e-6);
  EXPECT_EQ(roots[0].multiplicity, 4);
}

TEST(Math, TripleRootMultiplicity) {
  const std::vector<double> coefs = {-2.0, 5.0, -3.0, -1.0, 1.0};  // (x-1)^3 (x+2)
  const auto roots = internal::math::RealRootsWithMultiplicity(coefs, 1e-9);
  ASSERT_EQ(roots.size(), 2u);
  EXPECT_NEAR(roots[0].value, -2.0, 1e-6);
  EXPECT_EQ(roots[0].multiplicity, 1);
  EXPECT_NEAR(roots[1].value, 1.0, 1e-5);
  EXPECT_EQ(roots[1].multiplicity, 3);
}

TEST(Math, FalseComplexPairRejected) {
  // x^2 - x + 0.25 + 1e-12: complex pair with Im ~ 1e-6, no real roots.
  const std::vector<double> coefs = {0.25 + 1e-12, -1.0, 1.0};
  const auto roots = internal::math::RealRootsWithMultiplicity(coefs, 1e-9);
  EXPECT_TRUE(roots.empty());
}

TEST(Math, TinyComplexPairRejected) {
  // x^2 + 1e-10: pair +-1e-5*i. The imaginary-part threshold lets the
  // candidate through; the DD residual (P(0) ~ 1e-10 relative) must reject it.
  const std::vector<double> coefs = {1e-10, 0.0, 1.0};
  const auto roots = internal::math::RealRootsWithMultiplicity(coefs, 1e-9);
  EXPECT_TRUE(roots.empty());
}

TEST(Math, TrueDoubleRootKept) {
  const std::vector<double> coefs = {0.0, 0.0, 1.0};  // x^2
  const auto roots = internal::math::RealRootsWithMultiplicity(coefs, 1e-9);
  ASSERT_EQ(roots.size(), 1u);
  EXPECT_NEAR(roots[0].value, 0.0, 1e-12);
  EXPECT_EQ(roots[0].multiplicity, 2);
}

TEST(Math, NearDoubleRealRootsKept) {
  // (x-0.5)^2 - 1e-12: two REAL roots 0.5 +- 1e-6.
  const std::vector<double> coefs = {0.25 - 1e-12, -1.0, 1.0};
  const auto roots = internal::math::RealRootsWithMultiplicity(coefs, 1e-9);
  ASSERT_EQ(roots.size(), 2u);
  EXPECT_NEAR(std::abs(roots[0].value - 0.5), 1e-6, 2e-7);
  EXPECT_NEAR(std::abs(roots[1].value - 0.5), 1e-6, 2e-7);
}

TEST(Math, DistinctRootsUnchanged) {
  const std::vector<double> coefs = {24.0, -50.0, 35.0, -10.0, 1.0};  // (x-1)..(x-4)
  const auto roots = internal::math::RealRootsWithMultiplicity(coefs, 1e-9);
  ASSERT_EQ(roots.size(), 4u);
  const double expected[] = {1.0, 2.0, 3.0, 4.0};
  for (size_t i = 0; i < roots.size(); ++i) {
    EXPECT_NEAR(roots[i].value, expected[i], 1e-9);
    EXPECT_EQ(roots[i].multiplicity, 1);
  }
}

TEST(Math, RootScaleInvariance) {
  const std::vector<double> base = {24.0, -50.0, 35.0, -10.0, 1.0};
  for (double scale : {1e-6, 1.0, 1e6}) {
    std::vector<double> scaled = base;
    for (double& c : scaled) c *= scale;
    const auto roots = internal::math::RealRootsWithMultiplicity(scaled, 1e-9);
    ASSERT_EQ(roots.size(), 4u) << "scale=" << scale;
    const double expected[] = {1.0, 2.0, 3.0, 4.0};
    for (size_t i = 0; i < roots.size(); ++i)
      EXPECT_NEAR(roots[i].value, expected[i], 1e-8) << "scale=" << scale;
  }
}

TEST(Math, SturmCountsKnownRoots) {
  const std::vector<double> coefs = {-6.0, 11.0, -6.0, 1.0};  // (x-1)(x-2)(x-3)
  EXPECT_EQ(internal::math::CountRealRootsOnInterval(coefs, 0.0, 4.0, 1e-9).value_or(-1), 3);
  EXPECT_EQ(internal::math::CountRealRootsOnInterval(coefs, 1.5, 2.5, 1e-9).value_or(-1), 1);
  EXPECT_EQ(internal::math::CountRealRootsOnInterval(coefs, 4.0, 5.0, 1e-9).value_or(-1), 0);
}

TEST(Math, SturmDistinctCountQuadrupleRoot) {
  const std::vector<double> coefs = {16.0, -32.0, 24.0, -8.0, 1.0};  // (x-2)^4
  EXPECT_EQ(internal::math::CountRealRootsOnInterval(coefs, -10.0, 10.0, 1e-9).value_or(-1), 1);
}

TEST(Math, DdDivZeroGuard) {
  using internal::DdAdd;
  using internal::DdDiv;
  using internal::DdFromDouble;
  using internal::DdToDouble;
  const internal::DD zero = DdDiv(internal::DD{0.0, 0.0}, internal::DD{0.0, 0.0});
  EXPECT_EQ(DdToDouble(zero), 0.0);
  const internal::DD inf_pos = DdDiv(DdFromDouble(1.0), internal::DD{0.0, 0.0});
  EXPECT_FALSE(std::isnan(DdToDouble(inf_pos)));
  EXPECT_TRUE(std::isinf(DdToDouble(inf_pos)));
  const internal::DD inf_neg = DdDiv(DdFromDouble(-1.0), internal::DD{0.0, 0.0});
  EXPECT_TRUE(std::isinf(DdToDouble(inf_neg)));
  EXPECT_LT(DdToDouble(inf_neg), 0.0);
  const internal::DD normal = DdDiv(DdFromDouble(1.0), DdFromDouble(2.0));
  EXPECT_NEAR(DdToDouble(normal), 0.5, 1e-30);
}

TEST(Math, DdArithmeticPrecision) {
  using internal::DdAbs;
  using internal::DdFromDouble;
  using internal::DdMul;
  using internal::DdSqrt;
  using internal::DdToDouble;
  const internal::DD s2 = DdSqrt(DdFromDouble(2.0));
  const internal::DD s2sq = DdMul(s2, s2);
  EXPECT_LT(DdAbs(internal::DdSub(s2sq, DdFromDouble(2.0))), 1e-28);
}

TEST(Math, PencilPolynomialMatchesDeterminant) {
  internal::EMat4 S;
  internal::EMat4 T;
  S << 2.0, 0.3, -0.1, 0.5,
       0.3, -1.0, 0.2, 0.7,
       -0.1, 0.2, 3.0, -0.4,
       0.5, 0.7, -0.4, -2.0;
  T << 1.0, 0.1, 0.0, -0.3,
       0.1, 2.0, -0.2, 0.1,
       0.0, -0.2, -1.5, 0.6,
       -0.3, 0.1, 0.6, 0.5;
  std::vector<double> coefs;
  internal::math::ComputePencilPolynomial(S, T, coefs);
  for (double lam : {-2.0, -0.5, 0.3, 1.7}) {
    const internal::EMat4 M = lam * S - T;
    const double det = M.determinant();
    const double poly = internal::math::HornerEval(coefs, lam);
    const double denom = std::max(1.0, std::abs(det));
    EXPECT_NEAR(poly, det, 1e-9 * denom) << "lambda=" << lam;
  }
}

TEST(Math, DdPolishRefinesCoarseRoot) {
  // (lambda - 0.5)^2 * (lambda + 2) = lambda^3 + lambda^2 - 1.75 lambda + 0.5
  std::vector<internal::DD> coefs;
  for (double c : {0.5, -1.75, 1.0, 1.0}) coefs.push_back(internal::DdFromDouble(c));
  const double polished = internal::math::PolishRootDd(coefs, 0.5 + 1e-4, 1e-15);
  EXPECT_NEAR(polished, 0.5, 1e-9);
}

TEST(Math, NegativeConeMemberBuildsCurves) {
  internal::EMat4 M = internal::EMat4::Zero();
  M(0, 0) = -1.0;
  M(1, 1) = -1.0;
  M(2, 2) = 1.0;

  internal::PencilQuadricData q;
  ASSERT_EQ(internal::inertia::ComputeEigendecomposition(M, q.eigenvalues, q.eigenvectors),
            ErrorCode::Success);
  q.zero_tol = 1e-12;
  q.inertia = internal::inertia::ClassifyInertia(q.eigenvalues, 1e-9);
  ASSERT_EQ(q.inertia, internal::InertiaType::Inertia21);

  const internal::EMat4 S = internal::ToEigen(SphereMatrix(1.0));
  const internal::EMat4 T = internal::ToEigen(PlaneMatrix(0.0));
  const auto curves = internal::intersector::BuildCurvesFromRuledQuadric(q, S, T, 1e-8);
  ASSERT_FALSE(curves.empty());

  bool on_both = false;
  for (const auto& c : curves) {
    Vec3 p;
    const double um = 0.5 * (c.u_domain[0] + c.u_domain[1]);
    if (!internal::intersector::EvaluateDl3d(c, um, p)) continue;
    const double e_sphere = PointSurfaceError(Sphere(1.0), p);
    const double e_cone = PointSurfaceError(Cone45(), p);
    if (e_sphere < 1e-9 && e_cone < 1e-9) on_both = true;
  }
  EXPECT_TRUE(on_both);
}

TEST(Math, PositiveConeMemberBuildsCurves) {
  internal::EMat4 M = internal::EMat4::Zero();
  M(0, 0) = 1.0;
  M(1, 1) = 1.0;
  M(2, 2) = -1.0;

  internal::PencilQuadricData q;
  ASSERT_EQ(internal::inertia::ComputeEigendecomposition(M, q.eigenvalues, q.eigenvectors),
            ErrorCode::Success);
  q.zero_tol = 1e-12;
  q.inertia = internal::inertia::ClassifyInertia(q.eigenvalues, 1e-9);
  ASSERT_EQ(q.inertia, internal::InertiaType::Inertia21);

  const internal::EMat4 S = internal::ToEigen(SphereMatrix(1.0));
  const internal::EMat4 T = internal::ToEigen(PlaneMatrix(0.0));
  const auto curves = internal::intersector::BuildCurvesFromRuledQuadric(q, S, T, 1e-8);
  EXPECT_FALSE(curves.empty());
}

TEST(Math, PencilCoversIntervalsForCommonPairs) {
  struct Pair {
    internal::EMat4 S;
    internal::EMat4 T;
  };
  Mat4 cone45 = ConeMatrix45();
  std::vector<Pair> pairs;
  pairs.push_back({internal::ToEigen(SphereMatrix(2.0)),
                   internal::ToEigen(PlaneMatrix(0.5))});
  pairs.push_back({internal::ToEigen(CylinderMatrix(1.0)),
                   internal::ToEigen(PlaneMatrix(0.0))});
  pairs.push_back({internal::ToEigen(cone45),
                   internal::ToEigen(PlaneMatrix(1.0))});
  for (const auto& pr : pairs) {
    const auto members = internal::inertia::BuildPencil(pr.S, pr.T, 1e-9, true);
    bool found = false;
    for (const auto& m : members) {
      using IT = internal::InertiaType;
      if (m.inertia == IT::Inertia22 || m.inertia == IT::Inertia21 ||
          m.inertia == IT::Inertia11 || m.inertia == IT::Inertia10) {
        found = true;
      }
    }
    EXPECT_TRUE(found);
  }
}

TEST(Math, TangentSpheresPencilSingularMember) {
  // Pencil of tangent spheres: every member is a sphere (Inertia40) plus the
  // doubled radical plane (Inertia11) at the double root of det. No ruled
  // (2,2) members exist in such a pencil: tangency gives a point, not a curve.
  internal::EMat4 S = internal::ToEigen(SphereMatrix(2.0));
  QuadricSurface s2 = Sphere(2.0, {4.0, 0.0, 0.0});
  internal::EMat4 T = internal::ToEigen(internal::intersector::ApplyFrameToMatrix(
      s2.matrix, s2.frame));
  const auto members = internal::inertia::BuildPencil(S, T, 1e-9, true);
  bool singular = false;
  for (const auto& m : members) {
    using IT = internal::InertiaType;
    if (m.inertia == IT::Inertia11 || m.inertia == IT::Inertia21 ||
        m.inertia == IT::Inertia20 || m.inertia == IT::Inertia10) {
      singular = true;
    }
  }
  EXPECT_TRUE(singular);
}

TEST(Math, DlTangentAtBranchPoint) {
  // a = 1, b = -2, c = u^2: v^2 - 2v + u^2 = 0; D = 4(1 - u^2), branch points at u = +-1.
  // Branch points are FINITE (w = 2). Plus branch: v = (2 + sqrt(D)) / 2.
  internal::DupontLazardCurve c;
  for (auto& b : c.base_coefs) b.setZero();
  for (auto& d : c.dir_coefs) d.setZero();
  c.base_coefs[0] = internal::EVec4(1.0, 0.0, 1.0, 0.0);
  c.base_coefs[1] = internal::EVec4(0.0, 2.0, 0.0, 0.0);
  c.base_coefs[2] = internal::EVec4(-1.0, 0.0, 1.0, 0.0);
  c.dir_coefs[0] = internal::EVec4(0.0, -1.0, 0.0, 1.0);
  c.dir_coefs[1] = internal::EVec4(2.0, 0.0, 0.0, 0.0);
  c.dir_coefs[2] = internal::EVec4(0.0, 1.0, 0.0, 1.0);
  c.a_poly = {1.0};
  c.b_poly = {-2.0};
  c.c_poly = {0.0, 0.0, 1.0};
  c.discr = {4.0, 0.0, -4.0};
  c.u_domain = {-1.0, 1.0};
  c.is_positive_branch = true;
  c.kind = internal::ParamKind::TwoBranches;
  c.P = internal::EMat4::Identity();

  const Vec3 kLeftExpected{ 0.0, 0.70710678118654752, -0.70710678118654752 };
  const Vec3 kRightExpected{ 0.0, 0.70710678118654752, 0.70710678118654752 };
  for (double u : {-1.0, 1.0}) {
    Vec3 p;
    ASSERT_TRUE(internal::intersector::EvaluateDl3d(c, u, p)) << "u=" << u;
    Vec3 t;
    ASSERT_TRUE(internal::intersector::EvaluateDlTangent(c, u, t)) << "u=" << u;
    const double m = std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
    EXPECT_NEAR(m, 1.0, 1e-12) << "u=" << u;
    for (int k = 0; k < 3; ++k) EXPECT_TRUE(std::isfinite(t[k])) << "u=" << u;
    // At a simple discriminant root the branch leaves along the ruling
    // X1(+-1); the expected directions are its projections, oriented
    // along increasing u.
    const Vec3& expected = (u < 0.0) ? kLeftExpected : kRightExpected;
    EXPECT_NEAR(t[0] * expected[0] + t[1] * expected[1] + t[2] * expected[2],
        1.0, 1e-9) << "u=" << u;
  }
  Vec3 p1;
  ASSERT_TRUE(internal::intersector::EvaluateDl3d(c, 1.0, p1));
  EXPECT_NEAR(p1[0], 1.0, 1e-12);
  EXPECT_NEAR(p1[1], 1.0, 1e-12);
  EXPECT_NEAR(p1[2], 1.0, 1e-12);
}

TEST(Math, DlTangentAtFoldWithDriftingRoot) {
  // Same parameterization space as DlTangentAtBranchPoint, but a = 1,
  // b = u, c = (2u^2 - 1)/4: Delta = 1 - u^2 with b' = 1, so the
  // fold-locus slope dv = -(db*a - b*da)/(2a^2) = -u/2 differs from the
  // ruling direction by construction. The branch tangent must follow the
  // ruling; the reference is a one-sided secant of the curve itself.
  internal::DupontLazardCurve c;
  for (auto& b : c.base_coefs) b.setZero();
  for (auto& d : c.dir_coefs) d.setZero();
  c.base_coefs[0] = internal::EVec4(1.0, 0.0, 1.0, 0.0);
  c.base_coefs[1] = internal::EVec4(0.0, 2.0, 0.0, 0.0);
  c.base_coefs[2] = internal::EVec4(-1.0, 0.0, 1.0, 0.0);
  c.dir_coefs[0] = internal::EVec4(0.0, -1.0, 0.0, 1.0);
  c.dir_coefs[1] = internal::EVec4(2.0, 0.0, 0.0, 0.0);
  c.dir_coefs[2] = internal::EVec4(0.0, 1.0, 0.0, 1.0);
  c.a_poly = {1.0};
  c.b_poly = {0.0, 1.0};
  c.c_poly = {-0.25, 0.0, 0.5};
  c.discr = {1.0, 0.0, -1.0};
  c.u_domain = {-1.0, 1.0};
  c.is_positive_branch = true;
  c.kind = internal::ParamKind::TwoBranches;
  c.P = internal::EMat4::Identity();

  const double h = 1e-7;
  for (double u : {-1.0, 1.0}) {
    const double sgn = (u < 0.0) ? 1.0 : -1.0;
    Vec3 p;
    ASSERT_TRUE(internal::intersector::EvaluateDl3d(c, u, p)) << "u=" << u;
    const double up = u + sgn * h;
    Vec3 p1;
    ASSERT_TRUE(internal::intersector::EvaluateDl3d(c, up, p1)) << "u=" << u;
    Vec3 s{ p1[0] - p[0], p1[1] - p[1], p1[2] - p[2] };
    const double sm = std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
    ASSERT_GT(sm, 0.0) << "u=" << u;
    s = { s[0] / sm, s[1] / sm, s[2] / sm };
    Vec3 t;
    ASSERT_TRUE(internal::intersector::EvaluateDlTangent(c, u, t)) << "u=" << u;
    // The tangent is oriented along increasing u: it agrees with the
    // into-domain secant at the left edge and opposes it at the right
    // edge, and it follows the ruling in both cases.
    EXPECT_NEAR(t[0] * s[0] + t[1] * s[1] + t[2] * s[2], sgn, 1e-6) << "u=" << u;
  }
}

TEST(Math, RecognitionCollinearPointsDirect) {
  const Vec3 dir{1.0, 2.0, 3.0};
  const double n = std::sqrt(14.0);
  std::vector<Vec3> pts;
  for (int i = 0; i <= 50; ++i) {
    const double t = 1e4 * 0.5 * static_cast<double>(i);
    pts.push_back({t * dir[0] / n, t * dir[1] / n, t * dir[2] / n});
  }
  SolverConfig cfg;
  const auto rec = internal::recognize::RecognizeCurve(pts, cfg);
  ASSERT_TRUE(rec.recognized);
  EXPECT_EQ(rec.type, internal::recognize::RecognizedType::Line);
}

TEST(Math, RecognitionRejectsNonplanarPerturbation) {
  const Vec3 dir{1.0, 2.0, 3.0};
  const double n = std::sqrt(14.0);
  std::vector<Vec3> pts;
  for (int i = 0; i <= 50; ++i) {
    const double t = 1e4 * 0.5 * static_cast<double>(i);
    const double wobble = (i % 2 == 0) ? 1.0 : -1.0;
    pts.push_back({t * dir[0] / n + wobble, t * dir[1] / n,
                   t * dir[2] / n + wobble});
  }
  SolverConfig cfg;
  const auto rec = internal::recognize::RecognizeCurve(pts, cfg);
  EXPECT_FALSE(rec.recognized);
}

}  // namespace levins_lib
