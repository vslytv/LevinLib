// =============================================================================
// levins_lib — end-to-end intersection tests: canonical quadric pairs,
// degenerate cases, analytic recognition, cone-plane through-apex scenes
// =============================================================================
#include <gtest/gtest.h>

#include <cmath>
#include <vector>

#include "levin_intersector.h"
#include "levin_surfaces.h"

namespace levins_lib {
namespace {

constexpr double kPi = 3.14159265358979323846;

Mat4 PlaneMatrix(double offset) {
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

QuadricSurface Plane(double offset) {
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

QuadricSurface Cylinder(double radius, Vec3 center = {0.0, 0.0, 0.0}) {
  QuadricSurface s;
  s.type = SurfaceType::Cylinder;
  s.matrix = CylinderMatrix(radius);
  s.frame = LocalFrame::identity();
  s.frame.origin = center;
  s.radius = radius;
  return s;
}

QuadricSurface Cone(double half_angle, Vec3 apex = {0.0, 0.0, 0.0}) {
  QuadricSurface s;
  s.type = SurfaceType::Cone;
  s.matrix = ConeMatrix(half_angle);
  s.frame = LocalFrame::identity();
  s.frame.origin = apex;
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
  d.u_range = {0.0, 2.0 * kPi};
  d.v_range = {-0.5 * kPi, 0.5 * kPi};
  d.u_periodic = true;
  return d;
}

UVDomain CylinderUV() {
  UVDomain d;
  d.u_range = {0.0, 2.0 * kPi};
  d.v_range = {-20.0, 20.0};
  d.u_periodic = true;
  return d;
}

UVDomain ConeUV() {
  UVDomain d;
  d.u_range = {0.0, 2.0 * kPi};
  d.v_range = {-10.0, 10.0};
  d.u_periodic = true;
  return d;
}

SolverConfig Config(double abs_tol = 1e-7) {
  SolverConfig c;
  c.absolute_tolerance = abs_tol;
  c.relative_tolerance = 1e-9;
  c.sample_min_count = 64;
  c.sample_max_count = 2048;
  c.recognize_analytic = false;
  c.trim_by_uv = true;
  return c;
}

bool PointOnSurface(const QuadricSurface& surface, const Vec3& p, double tol) {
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

void ExpectCurvePointsOnBoth(const IntersectionOutput& out,
                             const QuadricSurface& s1,
                             const QuadricSurface& s2,
                             double tol) {
  for (const auto& c : out.curves) {
    const auto* sampled = std::get_if<SampledCurveData>(&c.geometry);
    if (sampled == nullptr) continue;
    for (const auto& p : sampled->points) {
      EXPECT_TRUE(PointOnSurface(s1, p, tol));
      EXPECT_TRUE(PointOnSurface(s2, p, tol));
    }
  }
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

SolverConfig Cfg(double abs_tol, bool recognize) {
  SolverConfig c;
  c.absolute_tolerance = abs_tol;
  c.relative_tolerance = 1e-9;
  c.sample_min_count = 64;
  c.sample_max_count = 4096;
  c.recognize_analytic = recognize;
  c.trim_by_uv = true;
  return c;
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

double CurveLen(const SampledCurveData& d) {
  double L = 0.0;
  for (size_t i = 1; i < d.points.size(); ++i) {
    const Vec3& p = d.points[i - 1];
    const Vec3& q = d.points[i];
    L += std::sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) +
                   (p[2] - q[2]) * (p[2] - q[2]));
  }
  return L;
}

IntersectionInput PlaneConeEllipseScene() {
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
  return in;
}

IntersectionInput PlaneConeHyperbolaScene() {
  IntersectionInput in;
  const double cb = std::cos(kPi / 3.0);
  const double sb = std::sin(kPi / 3.0);
  in.surface1 = Plane(0.0);
  in.surface1.frame.axis_x = {cb, 0.0, -sb};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {sb, 0.0, cb};
  in.surface2 = Cone(0.25 * kPi, {0.0, 0.0, 3.0});
  in.uv1 = PlaneUV();
  in.uv2 = ConeUV();
  return in;
}

Vec3 EvalAnalytic(const TrimmedCurve& tc, double t) {
  if (const auto* l = std::get_if<LineData>(&tc.geometry)) {
    return {l->origin[0] + t * l->direction[0],
            l->origin[1] + t * l->direction[1],
            l->origin[2] + t * l->direction[2]};
  }
  if (const auto* c = std::get_if<CircleData>(&tc.geometry)) {
    const Vec3 ay = {c->normal[1] * c->axis_x[2] - c->normal[2] * c->axis_x[1],
                     c->normal[2] * c->axis_x[0] - c->normal[0] * c->axis_x[2],
                     c->normal[0] * c->axis_x[1] - c->normal[1] * c->axis_x[0]};
    const double ct = std::cos(t);
    const double st = std::sin(t);
    return {c->center[0] + c->radius * (ct * c->axis_x[0] + st * ay[0]),
            c->center[1] + c->radius * (ct * c->axis_x[1] + st * ay[1]),
            c->center[2] + c->radius * (ct * c->axis_x[2] + st * ay[2])};
  }
  if (const auto* e = std::get_if<EllipseData>(&tc.geometry)) {
    const double ct = std::cos(t);
    const double st = std::sin(t);
    return {e->center[0] + e->radius_x * ct * e->axis_x[0] + e->radius_y * st * e->axis_y[0],
            e->center[1] + e->radius_x * ct * e->axis_x[1] + e->radius_y * st * e->axis_y[1],
            e->center[2] + e->radius_x * ct * e->axis_x[2] + e->radius_y * st * e->axis_y[2]};
  }
  if (const auto* p = std::get_if<ParabolaData>(&tc.geometry)) {
    return {p->origin[0] + t * p->axis_x[0] + p->a * t * t * p->axis_y[0],
            p->origin[1] + t * p->axis_x[1] + p->a * t * t * p->axis_y[1],
            p->origin[2] + t * p->axis_x[2] + p->a * t * t * p->axis_y[2]};
  }
  if (const auto* h = std::get_if<HyperbolaData>(&tc.geometry)) {
    const double ch = std::cosh(t);
    const double sh = std::sinh(t);
    return {h->center[0] + h->branch * h->a * ch * h->axis_x[0] + h->b * sh * h->axis_y[0],
            h->center[1] + h->branch * h->a * ch * h->axis_x[1] + h->b * sh * h->axis_y[1],
            h->center[2] + h->branch * h->a * ch * h->axis_x[2] + h->b * sh * h->axis_y[2]};
  }
  return {0.0, 0.0, 0.0};
}

void ExpectAnalyticOnSurfaces(const TrimmedCurve& tc,
                              const QuadricSurface& s1,
                              const QuadricSurface& s2,
                              double tol) {
  ASSERT_TRUE(tc.IsAnalytic());
  const Vec2 domain = tc.ParameterDomain;
  for (int i = 0; i <= 16; ++i) {
    const double t = domain[0] + (domain[1] - domain[0]) * i / 16.0;
    const Vec3 p = EvalAnalytic(tc, t);
    EXPECT_LE(PointSurfaceError(s1, p), tol);
    EXPECT_LE(PointSurfaceError(s2, p), tol);
  }
}

struct ApexLineExpectation {
  Vec3 direction;
  double t_min;
  double t_max;
};

// Checks the output of the "plane through the cone apex" scene: exactly
// expected.size() lines through the apex, directions match by |dot|
// (sign is arbitrary), domains are the exact bounds from the plane UV box.
void ExpectLinesThroughApex(const IntersectionOutput& out, const Vec3& apex,
                            const std::vector<ApexLineExpectation>& expected,
                            double domain_tol) {
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), expected.size());
  ASSERT_EQ(out.singular_points.size(), 1u);
  EXPECT_NEAR(out.singular_points.front()[0], apex[0], 1e-6);
  EXPECT_NEAR(out.singular_points.front()[1], apex[1], 1e-6);
  EXPECT_NEAR(out.singular_points.front()[2], apex[2], 1e-6);
  std::vector<char> matched(expected.size(), 0);
  for (const auto& tc : out.curves) {
    const auto* line = std::get_if<LineData>(&tc.geometry);
    ASSERT_NE(line, nullptr);
    EXPECT_FALSE(tc.is_periodic);
    EXPECT_FALSE(tc.IsClosed());
    EXPECT_NEAR(line->origin[0], apex[0], 1e-6);
    EXPECT_NEAR(line->origin[1], apex[1], 1e-6);
    EXPECT_NEAR(line->origin[2], apex[2], 1e-6);
    const double norm = std::sqrt(line->direction[0] * line->direction[0]
        + line->direction[1] * line->direction[1]
        + line->direction[2] * line->direction[2]);
    EXPECT_NEAR(norm, 1.0, 1e-6);
    std::size_t best = expected.size();
    double best_dot = 0.0;
    for (std::size_t i = 0; i < expected.size(); ++i) {
      if (matched[i]) continue;
      const Vec3& d = expected[i].direction;
      const double dot = std::abs(line->direction[0] * d[0]
          + line->direction[1] * d[1] + line->direction[2] * d[2]);
      if (dot > best_dot) {
        best_dot = dot;
        best = i;
      }
    }
    ASSERT_LT(best, expected.size());
    ASSERT_NEAR(best_dot, 1.0, 1e-6);
    matched[best] = 1;
    EXPECT_NEAR(tc.ParameterDomain[0], expected[best].t_min, domain_tol);
    EXPECT_NEAR(tc.ParameterDomain[1], expected[best].t_max, domain_tol);
  }
}

TEST(Intersections, PlaneSphereCircle) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}

TEST(Intersections, PlaneSphereDisjoint) {
  IntersectionInput in;
  in.surface1 = Plane(2.0);
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  EXPECT_TRUE(out.curves.empty());
  EXPECT_TRUE(out.singular_points.empty());
}

TEST(Intersections, PlaneSphereTangentPoint) {
  IntersectionInput in;
  in.surface1 = Plane(1.0);
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_TRUE(out.status == ErrorCode::Success ||
              out.status == ErrorCode::NoIntersection);
  EXPECT_FALSE(out.singular_points.empty());
}

TEST(Intersections, SphereSphereCircle) {
  IntersectionInput in;
  in.surface1 = Sphere(1.0);
  in.surface2 = Sphere(1.0, {0.0, 0.0, 1.0});
  in.uv1 = SphereUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}

TEST(Intersections, CoincidentProportional) {
  IntersectionInput in;
  in.surface1 = Sphere(1.0);
  in.surface2 = Sphere(1.0);
  in.surface2.matrix.data[0] *= 2.0;
  in.surface2.matrix.data[5] *= 2.0;
  in.surface2.matrix.data[10] *= 2.0;
  in.surface2.matrix.data[15] *= 2.0;
  in.uv1 = SphereUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::SurfacesCoincident);
  EXPECT_TRUE(out.is_overlapped);
}

TEST(Intersections, CylinderPlaneCircle) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Cylinder(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = CylinderUV();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}

TEST(Intersections, CylinderPlaneTwoLines) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Cylinder(1.0);
  in.surface1.frame.axis_x = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_y = {0.0, 0.0, 1.0};
  in.surface1.frame.axis_z = {1.0, 0.0, 0.0};
  in.uv1 = PlaneUV();
  in.uv2 = CylinderUV();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}

TEST(Intersections, ConePlaneCircle) {
  IntersectionInput in;
  in.surface1 = Plane(1.0);
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = PlaneUV();
  in.uv2 = ConeUV();
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}


TEST(Intersections, PlaneSphereHighPrecision) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, Config(1e-12));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  EXPECT_LE(out.achieved_error, 1e-12);
}

TEST(Intersections, SphereSphereHighPrecision) {
  IntersectionInput in;
  in.surface1 = Sphere(1.0);
  in.surface2 = Sphere(1.0, {0.0, 0.0, 1.0});
  in.uv1 = SphereUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, Config(1e-12));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  EXPECT_LE(out.achieved_error, 1e-12);
}

TEST(Intersections, CylinderCylinderParallel) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.surface2 = Cylinder(1.0, {1.0, 0.0, 0.0});
  in.uv1 = CylinderUV();
  in.uv2 = CylinderUV();
  const auto out = IntersectQuadrics(in, Config(1e-9));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}

TEST(Intersections, CylinderCylinderPerpendicular) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.surface2 = Cylinder(1.0);
  in.surface2.frame.axis_x = {0.0, 0.0, 1.0};
  in.surface2.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface2.frame.axis_z = {1.0, 0.0, 0.0};
  in.uv1 = CylinderUV();
  in.uv2 = CylinderUV();
  const auto out = IntersectQuadrics(in, Config(1e-7));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-5);
}

TEST(Intersections, PlanePlaneLine) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Plane(0.0);
  in.surface2.frame.axis_x = {0.0, 1.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.0, 1.0};
  in.surface2.frame.axis_z = {1.0, 0.0, 0.0};
  in.uv1 = PlaneUV();
  in.uv2 = PlaneUV();
  const auto out = IntersectQuadrics(in, Config(1e-9));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}

TEST(Intersections, PlaneCylinderTangentLine) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.axis_x = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_y = {0.0, 0.0, 1.0};
  in.surface1.frame.axis_z = {1.0, 0.0, 0.0};
  in.surface1.frame.origin = {1.0, 0.0, 0.0};
  in.surface2 = Cylinder(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = CylinderUV();
  const auto out = IntersectQuadrics(in, Config(1e-9));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}

TEST(Intersections, SphereCylinderTangentCircle) {
  IntersectionInput in;
  in.surface1 = Sphere(1.0);
  in.surface2 = Cylinder(1.0);
  in.uv1 = SphereUV();
  in.uv2 = CylinderUV();
  const auto out = IntersectQuadrics(in, Config(1e-9));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}

TEST(Intersections, ScaleDisparitySpheres) {
  IntersectionInput in;
  in.surface1 = Sphere(10.0);
  in.surface2 = Sphere(0.001, {0.0, 0.0, 10.0});
  in.uv1 = SphereUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, Config(1e-12));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-9);
}

TEST(Intersections, NearTangentNoFalseCurve) {
  IntersectionInput in;
  in.surface1 = Plane(1.0 + 1e-6);
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, Config(1e-9));
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  EXPECT_TRUE(out.curves.empty());
}

TEST(Intersections, PartialSphereUV) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = SphereUV();
  in.uv2.u_range = {0.0, kPi};
  const auto out = IntersectQuadrics(in, Config(1e-9));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_FALSE(out.curves.empty());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}

TEST(Intersections, CheckIntersectionConsistency) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = SphereUV();
  bool hit = false;
  EXPECT_EQ(CheckIntersection(hit, in, Config(1e-9)), ErrorCode::Success);
  EXPECT_TRUE(hit);

  in.surface1 = Plane(2.0);
  EXPECT_EQ(CheckIntersection(hit, in, Config(1e-9)), ErrorCode::NoIntersection);
  EXPECT_FALSE(hit);
}


SolverConfig RecognitionConfig() {
  SolverConfig c = Config(1e-9);
  c.recognize_analytic = true;
  return c;
}

TEST(Recognition, PlaneSphereCircle) {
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
  EXPECT_NEAR(circle->radius, 1.0, 1e-6);
  EXPECT_NEAR(circle->center[0], 0.0, 1e-6);
  EXPECT_NEAR(circle->center[1], 0.0, 1e-6);
  EXPECT_NEAR(circle->center[2], 0.0, 1e-6);
  EXPECT_NEAR(std::abs(circle->normal[2]), 1.0, 1e-6);
}

TEST(Recognition, PlaneCylinderEllipse) {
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
  const double rmin = std::min(ellipse->radius_x, ellipse->radius_y);
  const double rmax = std::max(ellipse->radius_x, ellipse->radius_y);
  EXPECT_NEAR(rmin, 1.0, 1e-5);
  EXPECT_NEAR(rmax, std::sqrt(2.0), 1e-5);
}

TEST(Recognition, PlaneConeHyperbola) {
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
  const auto* hyperbola = std::get_if<HyperbolaData>(&out.curves.front().geometry);
  ASSERT_NE(hyperbola, nullptr);
  EXPECT_NEAR(hyperbola->a, 1.0, 1e-5);
  EXPECT_NEAR(hyperbola->b, 1.0, 1e-5);
}

TEST(Recognition, PlaneConeParabola) {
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
  EXPECT_GT(std::abs(parabola->a), 0.0);
}

TEST(Recognition, PlaneCylinderTangentLine) {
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
  EXPECT_TRUE(std::holds_alternative<LineData>(out.curves.front().geometry));
}


TEST(Recognition, FullCircleIsClosed) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = SphereUV();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  EXPECT_TRUE(out.curves.front().IsClosed());
}

TEST(Recognition, PartialCircleNotClosed) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = SphereUV();
  in.uv2.u_range = {0.0, kPi};
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  EXPECT_FALSE(out.curves.front().IsClosed());
}

TEST(Recognition, PlaneConeEllipseRecognized) {
  const auto in = PlaneConeEllipseScene();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* ellipse = std::get_if<EllipseData>(&out.curves.front().geometry);
  ASSERT_NE(ellipse, nullptr);
  EXPECT_TRUE(out.curves.front().IsClosed());
  const double a = 2.0 * std::sqrt(3.0);
  const double b = std::sqrt(6.0);
  const double rmin = std::min(ellipse->radius_x, ellipse->radius_y);
  const double rmax = std::max(ellipse->radius_x, ellipse->radius_y);
  EXPECT_NEAR(rmax, a, 1e-4);
  EXPECT_NEAR(rmin, b, 1e-4);
  EXPECT_NEAR(ellipse->center[0], -std::sqrt(3.0), 1e-4);
  EXPECT_NEAR(ellipse->center[1], 0.0, 1e-4);
  EXPECT_NEAR(ellipse->center[2], 3.0, 1e-4);
  ExpectAnalyticOnSurfaces(out.curves.front(), in.surface1, in.surface2, 1e-6);
}

TEST(Recognition, PlaneConeParabolaRotatedFrame) {
  IntersectionInput in;
  const double s = 1.0 / std::sqrt(2.0);
  in.surface1 = Plane(2.0);
  in.surface2 = Cone(0.25 * kPi);
  in.surface2.frame.axis_x = {s, 0.0, -s};
  in.surface2.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface2.frame.axis_z = {s, 0.0, s};
  in.uv1 = PlaneUV();
  in.uv2 = ConeUV();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* parabola = std::get_if<ParabolaData>(&out.curves.front().geometry);
  ASSERT_NE(parabola, nullptr);
  EXPECT_GT(std::abs(parabola->a), 0.0);
  ExpectAnalyticOnSurfaces(out.curves.front(), in.surface1, in.surface2, 1e-6);
}

TEST(Degenerate, PlanePlaneParallel) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Plane(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = PlaneUV();
  const auto out = IntersectQuadrics(in, Config(1e-9));
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
}

TEST(Degenerate, PlanePlaneCoincident) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface2 = Plane(0.0);
  in.surface2.matrix.data[5] *= 2.0;
  in.surface2.matrix.data[11] *= 2.0;
  in.surface2.matrix.data[14] *= 2.0;
  in.surface2.matrix.data[15] *= 2.0;
  in.uv1 = PlaneUV();
  in.uv2 = PlaneUV();
  const auto out = IntersectQuadrics(in, Config(1e-9));
  EXPECT_EQ(out.status, ErrorCode::SurfacesCoincident);
}

TEST(Degenerate, ConeBothNappes) {
  for (double h : {1.0, -1.0}) {
    IntersectionInput in;
    in.surface1 = Plane(h);
    in.surface2 = Cone(0.25 * kPi);
    in.uv1 = PlaneUV();
    in.uv2 = ConeUV();
    const auto out = IntersectQuadrics(in, Config(1e-9));
    EXPECT_EQ(out.status, ErrorCode::Success);
    EXPECT_FALSE(out.curves.empty());
    ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
  }
}
TEST(Intersections, ConeSignFlipSameResult) {
  IntersectionInput in;
  in.surface1 = Plane(2.0);
  in.surface2 = Cone45();
  in.uv1 = BoxUV(-10.0, 10.0, -10.0, 10.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);

  IntersectionInput flipped = in;
  for (int i = 0; i < 16; ++i) flipped.surface2.matrix.data[i] *= -1.0;

  const auto out1 = IntersectQuadrics(in, Cfg(1e-7, true));
  const auto out2 = IntersectQuadrics(flipped, Cfg(1e-7, true));
  ASSERT_EQ(out1.status, ErrorCode::Success);
  ASSERT_EQ(out2.status, ErrorCode::Success);
  ASSERT_EQ(out1.curves.size(), out2.curves.size());
  ASSERT_FALSE(out1.curves.empty());
  const auto* c1 = std::get_if<CircleData>(&out1.curves.front().geometry);
  const auto* c2 = std::get_if<CircleData>(&out2.curves.front().geometry);
  ASSERT_NE(c1, nullptr);
  ASSERT_NE(c2, nullptr);
  EXPECT_NEAR(c1->radius, 2.0, 1e-6);
  EXPECT_NEAR(c2->radius, 2.0, 1e-6);
}

TEST(Intersections, PlaneCylinderEllipseSingleCurve) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  const double s = 1.0 / std::sqrt(2.0);
  in.surface1.frame.axis_x = {s, 0.0, s};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {-s, 0.0, s};
  in.uv1 = BoxUV(-10.0, 10.0, -10.0, 10.0);
  in.surface2 = Cylinder(1.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);

  SolverConfig cfg = Cfg(1e-7, false);
  cfg.trim_by_uv = false;
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  EXPECT_EQ(out.curves.size(), 1u);
}

TEST(Intersections, SphereConeTangentCircleSingleCurve) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -5.0, 5.0);
  in.surface2 = Sphere(1.0, {0.0, 0.0, std::sqrt(2.0)});
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);

  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  EXPECT_NEAR(circle->radius, 1.0 / std::sqrt(2.0), 1e-6);
  EXPECT_NEAR(circle->center[2], 1.0 / std::sqrt(2.0), 1e-6);
}

TEST(Intersections, OsculatingSphereCylinderSingleCurve) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -5.0, 5.0);
  in.surface2 = Sphere(1.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);

  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  EXPECT_NEAR(circle->radius, 1.0, 1e-6);
}

TEST(Intersections, PerpendicularCylindersTwoClosedCurves) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -5.0, 5.0);
  in.surface2 = Cylinder(2.0);
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.0, -1.0};
  in.surface2.frame.axis_z = {0.0, 1.0, 0.0};
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -5.0, 5.0);

  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  for (const auto& tc : out.curves) {
    EXPECT_TRUE(tc.IsClosed());
    if (auto* sd = std::get_if<SampledCurveData>(&tc.geometry)) {
      for (const auto& t : sd->tangents) {
        const double m = std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
        EXPECT_NEAR(m, 1.0, 1e-9);
      }
    }
  }
}

TEST(Intersections, SphereCylinderCircleRadiusCheck) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -5.0, 5.0);
  in.surface2 = Sphere(2.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  // Curve order in the output is not a contract: find the circles
  // by the sign of center[2].
  const CircleData* plus = nullptr;
  const CircleData* minus = nullptr;
  for (const auto& tc : out.curves) {
    const auto* circle = std::get_if<CircleData>(&tc.geometry);
    ASSERT_NE(circle, nullptr);
    EXPECT_NEAR(circle->radius, 1.0, 1e-6);
    if (circle->center[2] > 0.0) plus = circle;
    else minus = circle;
  }
  ASSERT_NE(plus, nullptr);
  ASSERT_NE(minus, nullptr);
  EXPECT_NEAR(plus->center[2], std::sqrt(3.0), 1e-6);
  EXPECT_NEAR(minus->center[2], -std::sqrt(3.0), 1e-6);
}

TEST(Intersections, PlaneSphereCircleScaleInvariance) {
  for (double scale : {1e-3, 1.0, 1e3}) {
    IntersectionInput in;
    in.surface1 = Plane(0.0);
    in.uv1 = BoxUV(-5.0 * scale, 5.0 * scale, -5.0 * scale, 5.0 * scale);
    in.surface2 = Sphere(2.0 * scale);
    in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
    const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
    ASSERT_EQ(out.status, ErrorCode::Success) << "scale=" << scale;
    ASSERT_EQ(out.curves.size(), 1u) << "scale=" << scale;
    const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
    ASSERT_NE(circle, nullptr) << "scale=" << scale;
    EXPECT_NEAR(circle->radius, 2.0 * scale, 1e-6 * scale) << "scale=" << scale;
  }
}

TEST(Intersections, DlEvaluationDomainConsistency) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -5.0, 5.0);
  in.surface2 = Plane(0.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, false));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  for (const auto& tc : out.curves) {
    const auto* sd = std::get_if<SampledCurveData>(&tc.geometry);
    ASSERT_NE(sd, nullptr);
    EXPECT_GE(sd->points.size(), 2u);
    EXPECT_EQ(sd->points.size(), sd->parameters.size());
    for (size_t i = 1; i < sd->parameters.size(); ++i)
      EXPECT_GE(sd->parameters[i], sd->parameters[i - 1]);
    EXPECT_TRUE(sd->IsValid());
    for (const auto& p : sd->points) {
      EXPECT_LE(PointSurfaceError(in.surface1, p), 1e-6);
      EXPECT_LE(PointSurfaceError(in.surface2, p), 1e-6);
    }
  }
}

TEST(Intersections, ConeSphereApexInsideSphereTwoArcs) {
  IntersectionInput in;
  in.surface1 = Cone45();
  in.surface1.frame.axis_x = {0.0, -1.0, 0.0};
  in.surface1.frame.axis_y = {-0.25544576115429857, 0.0, -0.96682338775409293};
  in.surface1.frame.axis_z = {0.96682338775409293, 0.0, -0.25544576115429857};
  in.uv1 = PeriodicUV(1.5, 6.2829999923706055, -10.0, 10.0);
  in.surface2 = Sphere(9.130000114440918, {5.4699997901916504, 0.0, 0.0});
  in.surface2.frame.axis_x = {0.0, 1.0, 0.0};
  in.surface2.frame.axis_y = {-1.0, 0.0, 0.0};
  in.surface2.frame.axis_z = {0.0, 0.0, 1.0};
  in.uv2 = PeriodicUV(0.0, 3.187999963760376,
                      -1.5707963705062866, 1.5707963705062866);

  const Vec3 upper_start{5.319465602938, -0.528475914814, -9.113449114118};
  const Vec3 upper_end{5.469999790192, 2.577415717697, -8.758643177334};
  const Vec3 lower_start{-3.437206323533, -0.199027942491, -1.994735374787};
  const Vec3 lower_end{-3.056801414760, -3.161850526476, 0.808247826564};

  struct RefArc {
    Vec3 start;
    Vec3 end;
    double length;
  };
  const RefArc arcs[2] = {
      {upper_start, upper_end, 3.147816041},
      {lower_start, lower_end, 15.669616825},
  };

  for (const bool trim : {true, false}) {
    SolverConfig cfg = Cfg(1e-7, true);
    cfg.trim_by_uv = trim;
    const auto out = IntersectQuadrics(in, cfg);
    ASSERT_EQ(out.status, ErrorCode::Success) << "trim=" << trim;
    ASSERT_EQ(out.curves.size(), 2u) << "trim=" << trim;
    EXPECT_TRUE(out.singular_points.empty()) << "trim=" << trim;
    std::vector<char> matched(2u, 0);
    for (const auto& tc : out.curves) {
      const auto* sd = std::get_if<SampledCurveData>(&tc.geometry);
      ASSERT_NE(sd, nullptr) << "trim=" << trim;
      for (const auto& p : sd->points) {
        EXPECT_LE(PointSurfaceError(in.surface1, p), 1e-6) << "trim=" << trim;
        EXPECT_LE(PointSurfaceError(in.surface2, p), 1e-6) << "trim=" << trim;
      }
      std::size_t best = 2u;
      double best_d = 0.0;
      for (std::size_t i = 0; i < 2u; ++i) {
        if (matched[i]) continue;
        const Vec3& f = sd->points.front();
        const Vec3& l = sd->points.back();
        const double d1 = std::sqrt((f[0] - arcs[i].start[0]) * (f[0] - arcs[i].start[0])
            + (f[1] - arcs[i].start[1]) * (f[1] - arcs[i].start[1])
            + (f[2] - arcs[i].start[2]) * (f[2] - arcs[i].start[2]));
        const double d2 = std::sqrt((l[0] - arcs[i].end[0]) * (l[0] - arcs[i].end[0])
            + (l[1] - arcs[i].end[1]) * (l[1] - arcs[i].end[1])
            + (l[2] - arcs[i].end[2]) * (l[2] - arcs[i].end[2]));
        const double d = std::max(d1, d2);
        if (best == 2u || d < best_d) {
          best_d = d;
          best = i;
        }
      }
      ASSERT_LT(best, 2u) << "trim=" << trim;
      EXPECT_LT(best_d, 1e-3) << "trim=" << trim;
      matched[best] = 1;
      EXPECT_NEAR(CurveLen(*sd), arcs[best].length, 5e-3) << "trim=" << trim;
    }
  }
}

TEST(Degenerate, TangentPlaneSphereNoCurveSinglePoint) {
  IntersectionInput in;
  in.surface1 = Plane(1.0);
  in.uv1 = BoxUV(-5.0, 5.0, -5.0, 5.0);
  in.surface2 = Sphere(1.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);

  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_TRUE(out.curves.empty());
  ASSERT_EQ(out.singular_points.size(), 1u);
  EXPECT_NEAR(out.singular_points[0][0], 0.0, 1e-9);
  EXPECT_NEAR(out.singular_points[0][1], 0.0, 1e-9);
  EXPECT_NEAR(out.singular_points[0][2], 1.0, 1e-9);
}

TEST(Recognition, RecognitionLineAtLargeOffset) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface1.frame.axis_y = {0.0, 0.0, 1.0};
  in.surface1.frame.axis_z = {0.0, 1.0, 0.0};
  in.uv1 = BoxUV(1e5 - 10.0, 1e5 + 10.0, -10.0, 10.0);
  // Intersection: x = 1e5, y = 0, direction along the world z axis.
  in.surface2 = Plane(0.0);
  in.surface2.frame.origin = {1e5, 0.0, 0.0};
  in.surface2.frame.axis_x = {0.0, 1.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.0, 1.0};
  in.surface2.frame.axis_z = {1.0, 0.0, 0.0};
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);

  SolverConfig cfg = Cfg(1e-6, true);
  cfg.use_reference_origin = true;
  cfg.reference_origin = {1e5, 0.0, 0.0};
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* line = std::get_if<LineData>(&out.curves.front().geometry);
  ASSERT_NE(line, nullptr);
  EXPECT_NEAR(std::abs(line->direction[2]), 1.0, 1e-9);
  EXPECT_NEAR(line->origin[0], 1e5, 1e-6);
  EXPECT_NEAR(line->origin[1], 0.0, 1e-6);
}

TEST(Recognition, RecognitionCircleAtLargeOffset) {
  const double off = 1e5;
  IntersectionInput in;
  in.surface1 = Sphere(10.0, {off, 0.0, off});
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  in.surface2 = Plane(0.0);
  in.surface2.frame.origin = {off, 0.0, off + 5.0};
  in.uv2 = BoxUV(-20.0, 20.0, -20.0, 20.0);

  SolverConfig cfg = Cfg(1e-6, true);
  cfg.use_reference_origin = true;
  cfg.reference_origin = {off, 0.0, off};
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  const double expected_r = std::sqrt(100.0 - 25.0);
  EXPECT_NEAR(circle->radius, expected_r, 1e-4);
  EXPECT_NEAR(circle->center[0], off, 1e-4);
  EXPECT_NEAR(circle->center[2], off + 5.0, 1e-4);
}

TEST(ConePlane, ConePlaneThroughApexTwoLines) {
  const double half_len = 14.0697379089;
  const double dx = 0.710745293531808;
  const double dy = 0.703449449301358;

  IntersectionInput in;
  in.surface1 = Cone45();
  in.surface1.frame.axis_x = {0.0, -1.0, 0.0};
  in.surface1.frame.axis_y = {0.10105630049485584, 0.0, -0.99488070849237675};
  in.surface1.frame.axis_z = {0.99488070849237675, 0.0, 0.10105630049485584};
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  in.surface2 = Plane(0.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);

  for (const bool trim : {true, false}) {
    SolverConfig cfg = Cfg(1e-7, true);
    cfg.trim_by_uv = trim;
    const auto out = IntersectQuadrics(in, cfg);
    ASSERT_EQ(out.status, ErrorCode::Success) << "trim=" << trim;
    ASSERT_EQ(out.curves.size(), 2u) << "trim=" << trim;
    ASSERT_EQ(out.singular_points.size(), 1u);
    EXPECT_NEAR(out.singular_points.front()[0], 0.0, 1e-6);
    EXPECT_NEAR(out.singular_points.front()[1], 0.0, 1e-6);
    EXPECT_NEAR(out.singular_points.front()[2], 0.0, 1e-6);
    int matched = 0;
    for (const auto& tc : out.curves) {
      const auto* line = std::get_if<LineData>(&tc.geometry);
      ASSERT_NE(line, nullptr) << "trim=" << trim;
      EXPECT_FALSE(tc.is_periodic) << "trim=" << trim;
      EXPECT_FALSE(tc.IsClosed()) << "trim=" << trim;
      EXPECT_NEAR(std::abs(line->direction[2]), 0.0, 1e-9) << "trim=" << trim;
      EXPECT_NEAR(line->origin[0], 0.0, 1e-6) << "trim=" << trim;
      EXPECT_NEAR(line->origin[1], 0.0, 1e-6) << "trim=" << trim;
      EXPECT_NEAR(line->origin[2], 0.0, 1e-6) << "trim=" << trim;
      const Vec3 dplus{dx, dy, 0.0};
      const Vec3 dminus{dx, -dy, 0.0};
      const double dp = std::abs(line->direction[0] * dplus[0]
          + line->direction[1] * dplus[1] + line->direction[2] * dplus[2]);
      const double dm = std::abs(line->direction[0] * dminus[0]
          + line->direction[1] * dminus[1] + line->direction[2] * dminus[2]);
      ASSERT_NEAR(std::abs(line->direction[0]) * (dx + dy), dx * (dx + dy), 1e-6);
      if (dp > 1.0 - 1e-9 || dm > 1.0 - 1e-9) ++matched;
      EXPECT_NEAR(tc.ParameterDomain[0], -half_len, 1e-4) << "trim=" << trim;
      EXPECT_NEAR(tc.ParameterDomain[1], half_len, 1e-4) << "trim=" << trim;
    }
    EXPECT_EQ(matched, 2) << "trim=" << trim;
  }
}

TEST(ConePlane, ConePlaneThroughApexRotated90) {
  const double dx = 0.703449449301358;
  const double dy = 0.710745293531808;
  const double half_len = 14.06973790893273;
  const std::vector<ApexLineExpectation> expected{
      {{-dx, dy, 0.0}, -half_len, half_len},
      {{dx, dy, 0.0}, -half_len, half_len}};

  IntersectionInput in;
  in.surface1 = Cone45();
  in.surface1.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface1.frame.axis_y = {0.0, 0.10105630049485584, -0.99488070849237675};
  in.surface1.frame.axis_z = {0.0, 0.99488070849237675, 0.10105630049485584};
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  in.surface2 = Plane(0.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);

  for (const bool trim : {true, false}) {
    SolverConfig cfg = Cfg(1e-7, true);
    cfg.trim_by_uv = trim;
    SCOPED_TRACE(trim ? "trim_by_uv" : "no_trim");
    ExpectLinesThroughApex(IntersectQuadrics(in, cfg), {0.0, 0.0, 0.0},
                           expected, 1e-4);
  }
}

TEST(ConePlane, ConePlaneContainsAxisPerpendicularLines) {
  const double s = 0.70710678118654752;
  const double half_len = 14.142135623730951;
  const std::vector<ApexLineExpectation> expected{
      {{s, s, 0.0}, -half_len, half_len},
      {{s, -s, 0.0}, -half_len, half_len}};

  IntersectionInput in;
  in.surface1 = Cone45();
  in.surface1.frame.axis_x = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_y = {0.0, 0.0, 1.0};
  in.surface1.frame.axis_z = {1.0, 0.0, 0.0};
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  in.surface2 = Plane(0.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);

  for (const bool trim : {true, false}) {
    SolverConfig cfg = Cfg(1e-7, true);
    cfg.trim_by_uv = trim;
    SCOPED_TRACE(trim ? "trim_by_uv" : "no_trim");
    ExpectLinesThroughApex(IntersectQuadrics(in, cfg), {0.0, 0.0, 0.0},
                           expected, 1e-4);
  }
}

TEST(ConePlane, ConePlaneThroughApexMirrorTilt) {
  const double dx = 0.710745293531808;
  const double dy = 0.703449449301358;
  const double half_len = 14.06973790893273;
  const std::vector<ApexLineExpectation> expected{
      {{dx, dy, 0.0}, -half_len, half_len},
      {{dx, -dy, 0.0}, -half_len, half_len}};

  IntersectionInput in;
  in.surface1 = Cone45();
  in.surface1.frame.axis_x = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_y = {0.10105630049485584, 0.0, 0.99488070849237675};
  in.surface1.frame.axis_z = {0.99488070849237675, 0.0, -0.10105630049485584};
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  in.surface2 = Plane(0.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);

  for (const bool trim : {true, false}) {
    SolverConfig cfg = Cfg(1e-7, true);
    cfg.trim_by_uv = trim;
    SCOPED_TRACE(trim ? "trim_by_uv" : "no_trim");
    ExpectLinesThroughApex(IntersectQuadrics(in, cfg), {0.0, 0.0, 0.0},
                           expected, 1e-4);
  }
}

TEST(ConePlane, ConePlaneThroughApexSteeperTilt) {
  const double dx = 0.816496580927726;
  const double dy = 0.577350269189626;
  const double half_len = 12.247448713915892;
  const std::vector<ApexLineExpectation> expected{
      {{dx, dy, 0.0}, -half_len, half_len},
      {{dx, -dy, 0.0}, -half_len, half_len}};

  IntersectionInput in;
  in.surface1 = Cone45();
  in.surface1.frame.axis_x = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_y = {-0.5, 0.0, 0.86602540378443865};
  in.surface1.frame.axis_z = {0.86602540378443865, 0.0, 0.5};
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  in.surface2 = Plane(0.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);

  for (const bool trim : {true, false}) {
    SolverConfig cfg = Cfg(1e-7, true);
    cfg.trim_by_uv = trim;
    SCOPED_TRACE(trim ? "trim_by_uv" : "no_trim");
    ExpectLinesThroughApex(IntersectQuadrics(in, cfg), {0.0, 0.0, 0.0},
                           expected, 1e-4);
  }
}

TEST(ConePlane, ConePlaneThroughApexTranslatedApex) {
  const double dx = 0.710745293531808;
  const double dy = 0.703449449301358;
  const double t_cone = 10.0 * std::sqrt(2.0);
  const double lo_plus = std::max({-11.0 / dx, -12.0 / dy, -t_cone});
  const double hi_plus = std::min({9.0 / dx, 8.0 / dy, t_cone});
  const double lo_minus = std::max({-11.0 / dx, -8.0 / dy, -t_cone});
  const double hi_minus = std::min({9.0 / dx, 12.0 / dy, t_cone});
  const Vec3 apex{1.0, 2.0, 0.0};

  IntersectionInput in;
  in.surface1 = Cone45();
  in.surface1.frame.axis_x = {0.0, -1.0, 0.0};
  in.surface1.frame.axis_y = {0.10105630049485584, 0.0, -0.99488070849237675};
  in.surface1.frame.axis_z = {0.99488070849237675, 0.0, 0.10105630049485584};
  in.surface1.frame.origin = apex;
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  in.surface2 = Plane(0.0);
  in.uv2 = BoxUV(-10.0, 10.0, -10.0, 10.0);

  for (const bool trim : {true, false}) {
    SolverConfig cfg = Cfg(1e-7, true);
    cfg.trim_by_uv = trim;
    SCOPED_TRACE(trim ? "trim_by_uv" : "no_trim");
    const auto out = IntersectQuadrics(in, cfg);
    ASSERT_EQ(out.status, ErrorCode::Success);
    ASSERT_EQ(out.curves.size(), 2u);
    ASSERT_EQ(out.singular_points.size(), 1u);
    EXPECT_NEAR(out.singular_points.front()[0], apex[0], 1e-6);
    EXPECT_NEAR(out.singular_points.front()[1], apex[1], 1e-6);
    EXPECT_NEAR(out.singular_points.front()[2], apex[2], 1e-6);
    int seen_plus = 0;
    int seen_minus = 0;
    for (const auto& tc : out.curves) {
      const auto* line = std::get_if<LineData>(&tc.geometry);
      ASSERT_NE(line, nullptr);
      EXPECT_FALSE(tc.is_periodic);
      EXPECT_FALSE(tc.IsClosed());
      Vec3 d = line->direction;
      if (d[0] < 0.0) d = {-d[0], -d[1], -d[2]};
      const Vec3 rel{apex[0] - line->origin[0], apex[1] - line->origin[1],
                     apex[2] - line->origin[2]};
      const double t0 = rel[0] * d[0] + rel[1] * d[1] + rel[2] * d[2];
      const Vec3 perp{rel[0] - t0 * d[0], rel[1] - t0 * d[1], rel[2] - t0 * d[2]};
      EXPECT_LT(std::sqrt(perp[0] * perp[0] + perp[1] * perp[1]
              + perp[2] * perp[2]), 1e-6);
      EXPECT_GE(t0, tc.ParameterDomain[0] - 1e-6);
      EXPECT_LE(t0, tc.ParameterDomain[1] + 1e-6);
      const double s_lo = tc.ParameterDomain[0] - t0;
      const double s_hi = tc.ParameterDomain[1] - t0;
      if (d[1] > 0.0) {
        ++seen_plus;
        EXPECT_NEAR(d[0], dx, 1e-6);
        EXPECT_NEAR(d[1], dy, 1e-6);
        EXPECT_NEAR(d[2], 0.0, 1e-9);
        EXPECT_NEAR(s_lo, lo_plus, 1e-3);
        EXPECT_NEAR(s_hi, hi_plus, 1e-3);
      } else {
        ++seen_minus;
        EXPECT_NEAR(d[0], dx, 1e-6);
        EXPECT_NEAR(d[1], -dy, 1e-6);
        EXPECT_NEAR(d[2], 0.0, 1e-9);
        EXPECT_NEAR(s_lo, lo_minus, 1e-3);
        EXPECT_NEAR(s_hi, hi_minus, 1e-3);
      }
    }
    EXPECT_EQ(seen_plus, 1);
    EXPECT_EQ(seen_minus, 1);
  }
}

TEST(ConePlane, PlaneConeEllipseTiltLessThanHalfAngle) {
  const auto in = PlaneConeEllipseScene();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  EXPECT_TRUE(out.curves.front().is_periodic);
  EXPECT_TRUE(out.curves.front().IsClosed());
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}

TEST(ConePlane, PlaneConeEllipseTrimOffSameGeometry) {
  const auto scene = PlaneConeEllipseScene();
  IntersectionInput untrimmed = scene;
  untrimmed.uv1 = BoxUV(-100.0, 100.0, -100.0, 100.0);
  untrimmed.uv2 = PeriodicUV(0.0, 2.0 * kPi, -100.0, 100.0);
  SolverConfig cfg = Cfg(1e-7, true);
  cfg.trim_by_uv = false;
  const auto untrimmed_out = IntersectQuadrics(untrimmed, cfg);
  const auto trimmed_out = IntersectQuadrics(scene, Cfg(1e-7, true));
  ASSERT_EQ(untrimmed_out.status, ErrorCode::Success);
  ASSERT_EQ(trimmed_out.status, ErrorCode::Success);
  ASSERT_EQ(untrimmed_out.curves.size(), 1u);
  ASSERT_EQ(trimmed_out.curves.size(), 1u);
  const auto* ea = std::get_if<EllipseData>(&untrimmed_out.curves.front().geometry);
  const auto* eb = std::get_if<EllipseData>(&trimmed_out.curves.front().geometry);
  ASSERT_NE(ea, nullptr);
  ASSERT_NE(eb, nullptr);
  EXPECT_NEAR(ea->radius_x, eb->radius_x, 1e-9);
  EXPECT_NEAR(ea->radius_y, eb->radius_y, 1e-9);
  EXPECT_NEAR(ea->center[0], eb->center[0], 1e-9);
  EXPECT_NEAR(ea->center[1], eb->center[1], 1e-9);
  EXPECT_NEAR(ea->center[2], eb->center[2], 1e-9);
  EXPECT_TRUE(trimmed_out.curves.front().IsClosed());
}

TEST(ConePlane, PlaneConeTangentPlaneThroughApexSingleLine) {
  IntersectionInput in;
  const double s = 1.0 / std::sqrt(2.0);
  in.surface1 = Plane(0.0);
  in.surface1.frame.axis_x = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_y = {s, 0.0, s};
  in.surface1.frame.axis_z = {s, 0.0, -s};
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = PlaneUV();
  in.uv2 = ConeUV();
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  const double t_cone = 10.0 * std::sqrt(2.0);
  ExpectLinesThroughApex(out, {0.0, 0.0, 0.0},
                         {{Vec3{s, 0.0, s}, -t_cone, t_cone}}, 1e-3);
}

TEST(ConePlane, PlaneConeCircleLowerNappeExactRadius) {
  IntersectionInput in;
  in.surface1 = Plane(-3.0);
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = PlaneUV();
  in.uv2 = ConeUV();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  EXPECT_NEAR(circle->radius, 3.0, 1e-6);
  EXPECT_NEAR(circle->center[0], 0.0, 1e-6);
  EXPECT_NEAR(circle->center[1], 0.0, 1e-6);
  EXPECT_NEAR(circle->center[2], -3.0, 1e-6);
  EXPECT_TRUE(out.curves.front().IsClosed());
}

TEST(ConePlane, PlaneConeHyperbolaObliqueApexAboveExact) {
  const auto in = PlaneConeHyperbolaScene();
  const auto out = IntersectQuadrics(in, RecognitionConfig());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  const double ax_x = 0.5;
  const double ax_z = -std::sqrt(3.0) / 2.0;
  const double a = 3.0;
  const double b = 3.0 / std::sqrt(2.0);
  int seen_lower = 0;
  int seen_upper = 0;
  for (const auto& tc : out.curves) {
    const auto* h = std::get_if<HyperbolaData>(&tc.geometry);
    ASSERT_NE(h, nullptr);
    EXPECT_NEAR(h->a, a, 1e-4);
    EXPECT_NEAR(h->b, b, 1e-4);
    EXPECT_NEAR(h->center[0], -1.5 * std::sqrt(3.0), 1e-4);
    EXPECT_NEAR(h->center[1], 0.0, 1e-4);
    EXPECT_NEAR(h->center[2], 4.5, 1e-4);
    const double dot = h->axis_x[0] * ax_x + h->axis_x[2] * ax_z;
    EXPECT_NEAR(std::abs(dot), 1.0, 1e-6);
    const double ray_z = h->center[2] + h->branch * h->a * h->axis_x[2];
    if (ray_z < 3.0) {
      ++seen_lower;
    } else {
      ++seen_upper;
      EXPECT_GT(ray_z, 3.0);
    }
    ExpectAnalyticOnSurfaces(tc, in.surface1, in.surface2, 1e-6);
  }
  EXPECT_EQ(seen_lower, 1);
  EXPECT_EQ(seen_upper, 1);
}

TEST(ConePlane, PlaneConeHyperbolaBranchesSampledDisjoint) {
  const auto in = PlaneConeHyperbolaScene();
  const auto out = IntersectQuadrics(in, Config());
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  double min_cross = 1e30;
  for (const auto& tc : out.curves) {
    EXPECT_FALSE(tc.is_periodic);
    const auto* sampled = std::get_if<SampledCurveData>(&tc.geometry);
    ASSERT_NE(sampled, nullptr);
  }
  for (const auto& p : std::get<SampledCurveData>(out.curves[0].geometry).points) {
    for (const auto& q : std::get<SampledCurveData>(out.curves[1].geometry).points) {
      const Vec3 d{p[0] - q[0], p[1] - q[1], p[2] - q[2]};
      min_cross = std::min(min_cross, std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]));
    }
  }
  EXPECT_GT(min_cross, 2.0);
  ExpectCurvePointsOnBoth(out, in.surface1, in.surface2, 1e-6);
}







TEST(Degenerate, SphereSphereExternalTangencyPoint) {
  IntersectionInput in;
  in.surface1 = Sphere(1.0);
  in.surface2 = Sphere(1.0, {0.0, 0.0, 2.0});
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_TRUE(out.curves.empty());
  ASSERT_EQ(out.singular_points.size(), 1u);
  EXPECT_NEAR(out.singular_points[0][0], 0.0, 1e-6);
  EXPECT_NEAR(out.singular_points[0][1], 0.0, 1e-6);
  EXPECT_NEAR(out.singular_points[0][2], 1.0, 1e-6);
}

TEST(Degenerate, SphereSphereInternalTangencyPoint) {
  IntersectionInput in;
  in.surface1 = Sphere(2.0);
  in.surface2 = Sphere(1.0, {0.0, 0.0, 1.0});
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_TRUE(out.curves.empty());
  ASSERT_EQ(out.singular_points.size(), 1u);
  EXPECT_NEAR(out.singular_points[0][0], 0.0, 1e-6);
  EXPECT_NEAR(out.singular_points[0][1], 0.0, 1e-6);
  EXPECT_NEAR(out.singular_points[0][2], 2.0, 1e-6);
}

TEST(Degenerate, SphereSphereConcentricNoIntersection) {
  IntersectionInput in;
  in.surface1 = Sphere(1.0);
  in.surface2 = Sphere(2.0);
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  EXPECT_TRUE(out.curves.empty());
  EXPECT_TRUE(out.singular_points.empty());
}

TEST(Degenerate, CylinderCylinderCoaxialCoincident) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.surface2 = Cylinder(1.0);
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  EXPECT_EQ(out.status, ErrorCode::SurfacesCoincident);
  EXPECT_TRUE(out.is_overlapped);
}

TEST(Degenerate, SphereConeThroughApexCirclePlusApexPoint) {
  IntersectionInput in;
  in.surface1 = Cone(0.25 * kPi);
  in.surface2 = Sphere(2.0, {0.0, 0.0, 2.0});
  in.uv1 = ConeUV();
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  EXPECT_NEAR(circle->radius, 2.0, 1e-6);
  EXPECT_NEAR(circle->center[0], 0.0, 1e-6);
  EXPECT_NEAR(circle->center[1], 0.0, 1e-6);
  EXPECT_NEAR(circle->center[2], 2.0, 1e-6);
  EXPECT_TRUE(out.curves.front().IsClosed());
  ASSERT_EQ(out.singular_points.size(), 1u);
  EXPECT_NEAR(out.singular_points[0][0], 0.0, 1e-6);
  EXPECT_NEAR(out.singular_points[0][1], 0.0, 1e-6);
  EXPECT_NEAR(out.singular_points[0][2], 0.0, 1e-6);
}

TEST(Degenerate, ConeThroughSphereCenterTwoCirclesExact) {
  IntersectionInput in;
  in.surface1 = Cone(0.25 * kPi);
  in.surface2 = Sphere(3.0);
  in.uv1 = ConeUV();
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  const double r = 3.0 / std::sqrt(2.0);
  int seen_upper = 0;
  int seen_lower = 0;
  for (const auto& tc : out.curves) {
    const auto* circle = std::get_if<CircleData>(&tc.geometry);
    ASSERT_NE(circle, nullptr);
    EXPECT_NEAR(circle->radius, r, 1e-6);
    EXPECT_NEAR(circle->center[0], 0.0, 1e-6);
    EXPECT_NEAR(circle->center[1], 0.0, 1e-6);
    EXPECT_TRUE(tc.IsClosed());
    if (circle->center[2] > 0.0) {
      ++seen_upper;
      EXPECT_NEAR(circle->center[2], r, 1e-6);
    } else {
      ++seen_lower;
      EXPECT_NEAR(circle->center[2], -r, 1e-6);
    }
  }
  EXPECT_EQ(seen_upper, 1);
  EXPECT_EQ(seen_lower, 1);
}


TEST(Intersections, CylinderCylinderCoaxialDifferentRadiiNoIntersection) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.surface2 = Cylinder(2.0);
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  EXPECT_EQ(out.status, ErrorCode::NoIntersection);
  EXPECT_TRUE(out.curves.empty());
  EXPECT_TRUE(out.singular_points.empty());
}

TEST(Intersections, CylinderCylinderExternalTangencyLine) {
  IntersectionInput in;
  in.surface1 = Cylinder(1.0, {-1.0, 0.0, 0.0});
  in.surface2 = Cylinder(1.0, {1.0, 0.0, 0.0});
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* line = std::get_if<LineData>(&out.curves.front().geometry);
  ASSERT_NE(line, nullptr);
  EXPECT_NEAR(line->origin[0], 0.0, 1e-6);
  EXPECT_NEAR(line->origin[1], 0.0, 1e-6);
  EXPECT_NEAR(line->origin[2], 0.0, 1e-6);
  EXPECT_NEAR(std::abs(line->direction[2]), 1.0, 1e-9);
  EXPECT_NEAR(out.curves.front().ParameterDomain[0], -10.0, 1e-3);
  EXPECT_NEAR(out.curves.front().ParameterDomain[1], 10.0, 1e-3);
}

TEST(Intersections, CylinderCylinderInternalTangencyLine) {
  IntersectionInput in;
  in.surface1 = Cylinder(2.0);
  in.surface2 = Cylinder(1.0, {1.0, 0.0, 0.0});
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* line = std::get_if<LineData>(&out.curves.front().geometry);
  ASSERT_NE(line, nullptr);
  EXPECT_NEAR(line->origin[0], 2.0, 1e-6);
  EXPECT_NEAR(line->origin[1], 0.0, 1e-6);
  EXPECT_NEAR(line->origin[2], 0.0, 1e-6);
  EXPECT_NEAR(std::abs(line->direction[2]), 1.0, 1e-9);
}

TEST(Intersections, CylinderConeCoaxialTwoCirclesExact) {
  IntersectionInput in;
  in.surface1 = Cone(0.25 * kPi);
  in.surface2 = Cylinder(1.0);
  in.uv1 = ConeUV();
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  int seen_upper = 0;
  int seen_lower = 0;
  for (const auto& tc : out.curves) {
    const auto* circle = std::get_if<CircleData>(&tc.geometry);
    ASSERT_NE(circle, nullptr);
    EXPECT_NEAR(circle->radius, 1.0, 1e-6);
    EXPECT_NEAR(circle->center[0], 0.0, 1e-6);
    EXPECT_NEAR(circle->center[1], 0.0, 1e-6);
    EXPECT_TRUE(tc.IsClosed());
    if (circle->center[2] > 0.0) {
      ++seen_upper;
      EXPECT_NEAR(circle->center[2], 1.0, 1e-6);
    } else {
      ++seen_lower;
      EXPECT_NEAR(circle->center[2], -1.0, 1e-6);
    }
  }
  EXPECT_EQ(seen_upper, 1);
  EXPECT_EQ(seen_lower, 1);
}

// Regression for BUG-0013: a closed conic carries a tan-like parameter whose
// finite domain cap leaves an unsampled arc at the pole. With a UV wedge that
// contains the pole the band split used to emit two overlapping arcs of the
// upper circle (one reversed) instead of a single arc.
TEST(Intersections, CylinderConeCoaxialWedgeTwoArcs) {
  const double kWedgedU = 1.609;
  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.surface2 = Cone45();
  in.uv1 = PeriodicUV(0.0, kWedgedU, -10.0, 10.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  int seen_upper = 0;
  int seen_lower = 0;
  for (const auto& tc : out.curves) {
    const auto* circle = std::get_if<CircleData>(&tc.geometry);
    ASSERT_NE(circle, nullptr);
    EXPECT_NEAR(circle->radius, 1.0, 1e-6);
    EXPECT_NEAR(circle->center[0], 0.0, 1e-6);
    EXPECT_NEAR(circle->center[1], 0.0, 1e-6);
    EXPECT_FALSE(tc.IsClosed());
    const double span = tc.ParameterDomain[1] - tc.ParameterDomain[0];
    EXPECT_NEAR(span, kWedgedU, 1e-6);
    if (circle->center[2] > 0.0) {
      ++seen_upper;
      EXPECT_NEAR(circle->center[2], 1.0, 1e-6);
    } else {
      ++seen_lower;
      EXPECT_NEAR(circle->center[2], -1.0, 1e-6);
    }
  }
  EXPECT_EQ(seen_upper, 1);
  EXPECT_EQ(seen_lower, 1);

  IntersectionInput swapped = in;
  std::swap(swapped.surface1, swapped.surface2);
  std::swap(swapped.uv1, swapped.uv2);
  const auto out2 = IntersectQuadrics(swapped, Cfg(1e-7, true));
  ASSERT_EQ(out2.status, ErrorCode::Success);
  ASSERT_EQ(out2.curves.size(), 2u);
  for (const auto& tc : out2.curves) {
    const auto* circle = std::get_if<CircleData>(&tc.geometry);
    ASSERT_NE(circle, nullptr);
    const double span = tc.ParameterDomain[1] - tc.ParameterDomain[0];
    EXPECT_NEAR(span, kWedgedU, 1e-6);
  }
}

// Regression for the BUG-0013 follow-up: the same cylinder wedge against a
// cone with tilted axes. The quartic loops are trimmed to the wedge, and the
// pole-tail endpoints of member conics must not block the dedup of partial
// duplicate pieces: exactly two curves survive.
TEST(Intersections, CylinderConeTiltedWedgeTwoCurves) {
  const double kWedgeU = 1.609;
  const Vec3 kCylX = {0.0, -1.0, 0.0};
  const Vec3 kCylY = {0.78152048903373716, 0.0, -0.62387957589623699};
  const Vec3 kCylZ = {0.62387957589623699, 0.0, 0.78152048903373716};
  const Vec3 kConeY = {0.54024033168304875, 0.0, -0.8415107747515711};
  const Vec3 kConeZ = {0.8415107747515711, 0.0, 0.54024033168304875};

  IntersectionInput in;
  in.surface1 = Cylinder(1.0);
  in.surface1.frame.axis_x = kCylX;
  in.surface1.frame.axis_y = kCylY;
  in.surface1.frame.axis_z = kCylZ;
  in.surface2 = Cone(0.25 * kPi);
  in.surface2.frame.axis_x = kCylX;
  in.surface2.frame.axis_y = kConeY;
  in.surface2.frame.axis_z = kConeZ;
  in.uv1 = PeriodicUV(0.0, kWedgeU, -10.0, 10.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -10.0, 10.0);

  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);

  const double expected_span[2] = {1.7624904239586159, 1.8838301112603888};
  for (size_t k = 0; k < out.curves.size(); ++k) {
    const auto& tc = out.curves[k];
    const auto* d = std::get_if<SampledCurveData>(&tc.geometry);
    ASSERT_NE(d, nullptr);
    EXPECT_FALSE(tc.IsClosed());
    const double span = tc.ParameterDomain[1] - tc.ParameterDomain[0];
    EXPECT_NEAR(span, expected_span[k], 1e-3);
  }
}

TEST(Intersections, ConeConeCoaxialCommonApexApexOnly) {
  IntersectionInput in;
  in.surface1 = Cone(0.25 * kPi);
  in.surface2 = Cone(kPi / 6.0);
  in.uv1 = ConeUV();
  in.uv2 = ConeUV();
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  EXPECT_EQ(out.status, ErrorCode::Success);
  EXPECT_TRUE(out.curves.empty());
  ASSERT_EQ(out.singular_points.size(), 1u);
  EXPECT_NEAR(out.singular_points[0][0], 0.0, 1e-6);
  EXPECT_NEAR(out.singular_points[0][1], 0.0, 1e-6);
  EXPECT_NEAR(out.singular_points[0][2], 0.0, 1e-6);
}

TEST(Intersections, ConeConeCoaxialDifferentApexCircles) {
  IntersectionInput in;
  in.surface1 = Cone(0.25 * kPi);
  in.surface2 = Cone(0.25 * kPi, {0.0, 0.0, 3.0});
  in.uv1 = ConeUV();
  in.uv2 = ConeUV();
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  EXPECT_NEAR(circle->radius, 1.5, 1e-6);
  EXPECT_NEAR(circle->center[0], 0.0, 1e-6);
  EXPECT_NEAR(circle->center[1], 0.0, 1e-6);
  EXPECT_NEAR(circle->center[2], 1.5, 1e-6);
  EXPECT_TRUE(out.curves.front().IsClosed());
}

TEST(Intersections, SphereConeTinyCircleNearApex) {
  IntersectionInput in;
  const double rho = 0.3;
  const double h = 0.35;
  in.surface1 = Cone(0.25 * kPi);
  in.surface2 = Sphere(rho, {0.0, 0.0, h});
  in.uv1 = ConeUV();
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const double d = std::sqrt(2.0 * rho * rho - h * h);
  const double z_small = 0.5 * (h - d);
  const double z_large = 0.5 * (h + d);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 2u);
  int seen_small = 0;
  int seen_large = 0;
  for (const auto& tc : out.curves) {
    const auto* circle = std::get_if<CircleData>(&tc.geometry);
    ASSERT_NE(circle, nullptr);
    EXPECT_NEAR(circle->center[0], 0.0, 1e-6);
    EXPECT_NEAR(circle->center[1], 0.0, 1e-6);
    EXPECT_NEAR(circle->radius, circle->center[2], 1e-6);
    if (circle->radius < 0.5 * z_large) {
      ++seen_small;
      EXPECT_NEAR(circle->radius, z_small, 1e-6);
    } else {
      ++seen_large;
      EXPECT_NEAR(circle->radius, z_large, 1e-6);
    }
  }
  EXPECT_EQ(seen_small, 1);
  EXPECT_EQ(seen_large, 1);
}

QuadricSurface DoublePlane(int axis_index) {
  QuadricSurface s;
  s.type = SurfaceType::Plane;
  s.matrix = Mat4::zero();
  s.matrix(axis_index, axis_index) = 1.0;
  s.frame = LocalFrame::identity();
  return s;
}

TEST(Degenerate, DoublePlaneZ2Unsupported) {
  IntersectionInput in;
  in.surface1 = DoublePlane(2);
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const auto out = IntersectQuadrics(in, Config(1e-7));
  EXPECT_EQ(out.status, ErrorCode::UnsupportedInput);
  EXPECT_TRUE(out.curves.empty());
}

TEST(Degenerate, DoublePlaneX2Unsupported) {
  IntersectionInput in;
  in.surface1 = Sphere(1.0);
  in.surface2 = DoublePlane(0);
  in.uv1 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  in.uv2 = PlaneUV();
  const auto out = IntersectQuadrics(in, Config(1e-7));
  EXPECT_EQ(out.status, ErrorCode::UnsupportedInput);
  EXPECT_TRUE(out.curves.empty());
}

TEST(Degenerate, DoublePlaneObliqueUnsupported) {
  QuadricSurface s;
  s.type = SurfaceType::Plane;
  s.matrix = Mat4::zero();
  s.matrix(0, 0) = 1.0;
  s.matrix(0, 1) = 1.0;
  s.matrix(1, 0) = 1.0;
  s.matrix(1, 1) = 1.0;
  s.frame = LocalFrame::identity();
  IntersectionInput in;
  in.surface1 = s;
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const auto out = IntersectQuadrics(in, Config(1e-7));
  EXPECT_EQ(out.status, ErrorCode::UnsupportedInput);
  EXPECT_TRUE(out.curves.empty());
}

TEST(Degenerate, ZeroMatrixUnsupported) {
  IntersectionInput in;
  in.surface1.type = SurfaceType::Plane;
  in.surface1.matrix = Mat4::zero();
  in.surface1.frame = LocalFrame::identity();
  in.surface2 = Sphere(1.0);
  in.uv1 = PlaneUV();
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const auto out = IntersectQuadrics(in, Config(1e-7));
  EXPECT_EQ(out.status, ErrorCode::UnsupportedInput);
}

TEST(Degenerate, NearDegenerateDoublePlaneEpsilonUnsupported) {
  for (const double eps : {1e-300, 1e-12, 1e-6}) {
    QuadricSurface s;
    s.type = SurfaceType::Plane;
    s.matrix = Mat4::zero();
    s.matrix(2, 2) = eps;
    s.frame = LocalFrame::identity();
    IntersectionInput in;
    in.surface1 = s;
    in.surface2 = Sphere(1.0);
    in.uv1 = PlaneUV();
    in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
    const auto out = IntersectQuadrics(in, Config(1e-7));
    EXPECT_EQ(out.status, ErrorCode::UnsupportedInput) << "eps = " << eps;
    EXPECT_TRUE(out.curves.empty()) << "eps = " << eps;
  }
}

TEST(Degenerate, LinearPlaneZwStillReturnsCircle) {
  QuadricSurface s;
  s.type = SurfaceType::Plane;
  s.matrix = Mat4::zero();
  s.matrix(2, 3) = 0.5;
  s.matrix(3, 2) = 0.5;
  s.frame = LocalFrame::identity();
  IntersectionInput in;
  in.surface1 = s;
  in.surface2 = Sphere(1.0);
  in.uv1.u_range = {-2.0, 2.0};
  in.uv1.v_range = {-2.0, 2.0};
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const auto out = IntersectQuadrics(in, Cfg(1e-7, true));
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  const auto* circle = std::get_if<CircleData>(&out.curves.front().geometry);
  ASSERT_NE(circle, nullptr);
  EXPECT_NEAR(circle->radius, 1.0, 1e-6);
  EXPECT_NEAR(circle->center[2], 0.0, 1e-6);
  EXPECT_LT(out.achieved_error, 1e-9);
}

}  // namespace
}  // namespace levins_lib
