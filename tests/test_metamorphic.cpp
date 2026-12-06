// =============================================================================
// levins_lib — metamorphic tests: scale and rigid-motion invariance,
// reference-origin consistency, trimming and recognition invariants
// =============================================================================
#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <limits>
#include <variant>
#include <vector>

#include "levin_curves.h"
#include "levin_intersector.h"
#include "levin_surfaces.h"

namespace levins_lib {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2.0 * kPi;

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
  return std::sqrt(VDot(VSub(a, b), VSub(a, b)));
}

Vec3 Rotate(const Vec3& v, const Vec3& k, double angle) {
  const double c = std::cos(angle);
  const double s = std::sin(angle);
  return VAdd(VAdd(VScale(c, v), VScale(s, VCross(k, v))),
              VScale((1.0 - c) * VDot(k, v), k));
}

Vec3 TransformPoint(const Vec3& v, const Vec3& k, double angle,
                    const Vec3& shift) {
  return VAdd(Rotate(v, k, angle), shift);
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

UVDomain BoundedUV(double u0, double u1, double v0, double v1,
                   bool u_periodic = false) {
  UVDomain d;
  d.u_range = {u0, u1};
  d.v_range = {v0, v1};
  d.u_periodic = u_periodic;
  return d;
}

SolverConfig BaseCfg() {
  SolverConfig c;
  c.absolute_tolerance = 1e-7;
  c.relative_tolerance = 1e-9;
  c.sample_min_count = 64;
  c.sample_max_count = 2048;
  c.trim_by_uv = true;
  return c;
}

std::vector<Vec3> SampleGeometry(const CurveGeometry& g, Vec2 domain,
                                 bool closed, int n) {
  std::vector<Vec3> pts;
  if (closed) domain = {0.0, kTwoPi};
  if (!(domain[1] > domain[0])) domain = {-1.0, 1.0};
  pts.reserve(static_cast<std::size_t>(n));
  auto eval = [&](double t) -> Vec3 {
    return std::visit([&](const auto& c) -> Vec3 {
      using T = std::decay_t<decltype(c)>;
      if constexpr (std::is_same_v<T, LineData>) {
        return VAdd(c.origin, VScale(t, c.direction));
      } else if constexpr (std::is_same_v<T, CircleData>) {
        const Vec3 ay = VCross(c.normal, c.axis_x);
        return VAdd(c.center,
                    VAdd(VScale(c.radius * std::cos(t), c.axis_x),
                         VScale(c.radius * std::sin(t), ay)));
      } else if constexpr (std::is_same_v<T, EllipseData>) {
        return VAdd(c.center,
                    VAdd(VScale(c.radius_x * std::cos(t), c.axis_x),
                         VScale(c.radius_y * std::sin(t), c.axis_y)));
      } else if constexpr (std::is_same_v<T, ParabolaData>) {
        return VAdd(c.origin,
                    VAdd(VScale(t, c.axis_x), VScale(c.a * t * t, c.axis_y)));
      } else if constexpr (std::is_same_v<T, HyperbolaData>) {
        const double x = c.branch * c.a * std::cosh(t);
        return VAdd(c.center,
                    VAdd(VScale(x, c.axis_x),
                         VScale(c.b * std::sinh(t), c.axis_y)));
      } else {
        return Vec3{0.0, 0.0, 0.0};
      }
    }, g);
  };
  for (int i = 0; i < n; ++i) {
    const double t = domain[0]
        + (domain[1] - domain[0]) * static_cast<double>(i) / (n - 1);
    pts.push_back(eval(t));
  }
  return pts;
}

double PointToPolyline(const Vec3& p, const std::vector<Vec3>& pts,
                       bool closed) {
  auto SegDist = [](const Vec3& point, const Vec3& a, const Vec3& b) {
    const Vec3 ab = VSub(b, a);
    const double l2 = VDot(ab, ab);
    if (l2 < 1e-300) return VDist(point, a);
    double t = VDot(VSub(point, a), ab) / l2;
    t = std::min(std::max(t, 0.0), 1.0);
    return VDist(point, VAdd(a, VScale(t, ab)));
  };
  double best = std::numeric_limits<double>::infinity();
  for (std::size_t i = 1; i < pts.size(); ++i) {
    best = std::min(best, SegDist(p, pts[i - 1], pts[i]));
  }
  if (closed && pts.size() > 2) {
    best = std::min(best, SegDist(p, pts.back(), pts.front()));
  }
  return best;
}

double OneSidedFamilyPolyline(const std::vector<std::vector<Vec3>>& from,
                              const std::vector<std::vector<Vec3>>& to,
                              const std::vector<bool>& to_closed) {
  double worst = 0.0;
  for (const auto& set : from) {
    for (const Vec3& p : set) {
      double best = std::numeric_limits<double>::infinity();
      for (std::size_t j = 0; j < to.size(); ++j) {
        best = std::min(best, PointToPolyline(p, to[j],
                                              j < to_closed.size()
                                                  ? to_closed[j] : false));
      }
      worst = std::max(worst, best);
    }
  }
  return worst;
}

struct PolySet {
  std::vector<std::vector<Vec3>> curves;
  std::vector<bool> closed;
};

PolySet MakePolySet(const IntersectionOutput& out, int n = 256) {
  PolySet ps;
  for (const auto& tc : out.curves) {
    if (const auto* sampled = std::get_if<SampledCurveData>(&tc.geometry)) {
      const std::size_t total = sampled->points.size();
      if (total == 0) continue;
      const std::size_t stride = std::max<std::size_t>(
          1, total / static_cast<std::size_t>(n));
      std::vector<Vec3> pts;
      for (std::size_t i = 0; i < total; i += stride) {
        pts.push_back(sampled->points[i]);
      }
      if (pts.back() != sampled->points.back()) {
        pts.push_back(sampled->points.back());
      }
      ps.curves.push_back(std::move(pts));
      ps.closed.push_back(sampled->is_periodic);
    } else {
      ps.curves.push_back(SampleGeometry(tc.geometry, tc.ParameterDomain,
                                         tc.IsClosed(), n));
      ps.closed.push_back(tc.IsClosed());
    }
  }
  return ps;
}

double PolyHausdorff(const PolySet& a, const PolySet& b) {
  return std::max(OneSidedFamilyPolyline(a.curves, b.curves, b.closed),
                  OneSidedFamilyPolyline(b.curves, a.curves, a.closed));
}

void ScaleMatrix(Mat4* m, double s) {
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j < 4; ++j) {
      const double wi = (i == 3) ? 1.0 : 1.0 / s;
      const double wj = (j == 3) ? 1.0 : 1.0 / s;
      m->data[i * 4 + j] *= wi * wj;
    }
  }
}

void ScaleUvDomain(SurfaceType type, UVDomain* uv, double s) {
  if (type == SurfaceType::Plane) {
    uv->u_range = {uv->u_range[0] * s, uv->u_range[1] * s};
    uv->v_range = {uv->v_range[0] * s, uv->v_range[1] * s};
  } else if (type == SurfaceType::Cylinder || type == SurfaceType::Cone) {
    if (!uv->v_periodic) {
      uv->v_range = {uv->v_range[0] * s, uv->v_range[1] * s};
    }
  }
}

void ScaleScene(IntersectionInput* in, double s) {
  ScaleMatrix(&in->surface1.matrix, s);
  ScaleMatrix(&in->surface2.matrix, s);
  in->surface1.frame.origin = VScale(s, in->surface1.frame.origin);
  in->surface2.frame.origin = VScale(s, in->surface2.frame.origin);
  in->surface1.radius *= s;
  in->surface2.radius *= s;
  ScaleUvDomain(in->surface1.type, &in->uv1, s);
  ScaleUvDomain(in->surface2.type, &in->uv2, s);
}

struct SceneCase {
  const char* name;
  IntersectionInput scene;
};

std::vector<SceneCase> MakeScenes() {
  std::vector<SceneCase> cases;
  {
    IntersectionInput in;
    in.surface1 = PlaneZ(0.0);
    in.surface2 = Sphere(1.0);
    in.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
    in.uv2 = BoundedUV(0.0, kTwoPi, -1.0, 1.0, true);
    cases.push_back({"plane_sphere_circle", in});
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
    cases.push_back({"sphere_cylinder_perp", in});
  }
  {
    IntersectionInput in;
    in.surface1 = PlaneZ(0.5);
    in.surface2 = Cone(0.25 * kPi);
    in.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
    in.uv2 = BoundedUV(0.0, kTwoPi, -10.0, 10.0, true);
    cases.push_back({"plane_cone_circle", in});
  }
  {
    IntersectionInput in;
    in.surface1 = PlaneZ(0.0);
    in.surface2 = Sphere(1.0, {0.0, 0.0, 0.5});
    in.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
    in.uv2 = BoundedUV(0.0, kTwoPi, -1.0, 1.0, true);
    cases.push_back({"two_spheres_circle", in});
  }
  return cases;
}

IntersectionInput HyperbolaScene() {
  IntersectionInput in;
  in.surface1 = PlaneZ(0.0);
  in.surface1.frame.origin = {1.0, 0.0, 0.0};
  in.surface1.frame.axis_x = {0.0, 0.0, 1.0};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {1.0, 0.0, 0.0};
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
  in.uv2 = BoundedUV(0.0, kTwoPi, -10.0, 10.0, true);
  return in;
}

IntersectionInput ParabolaScene() {
  IntersectionInput in;
  in.surface1 = PlaneZ(0.0);
  const double s = 1.0 / std::sqrt(2.0);
  in.surface1.frame.origin = {0.0, 0.0, 1.0};
  in.surface1.frame.axis_x = {s, 0.0, s};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {-s, 0.0, s};
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
  in.uv2 = BoundedUV(0.0, kTwoPi, -10.0, 10.0, true);
  return in;
}

CurveGeometry TransformGeometry(const CurveGeometry& g, const Vec3& k,
                                double angle, const Vec3& shift) {
  auto tp = [&](const Vec3& v) { return TransformPoint(v, k, angle, shift); };
  return std::visit([&](const auto& c) -> CurveGeometry {
    using T = std::decay_t<decltype(c)>;
    if constexpr (std::is_same_v<T, LineData>) {
      LineData r;
      r.origin = tp(c.origin);
      r.direction = Rotate(c.direction, k, angle);
      return r;
    } else if constexpr (std::is_same_v<T, CircleData>) {
      CircleData r;
      r.center = tp(c.center);
      r.normal = Rotate(c.normal, k, angle);
      r.axis_x = Rotate(c.axis_x, k, angle);
      r.radius = c.radius;
      return r;
    } else if constexpr (std::is_same_v<T, EllipseData>) {
      EllipseData r;
      r.center = tp(c.center);
      r.axis_x = Rotate(c.axis_x, k, angle);
      r.axis_y = Rotate(c.axis_y, k, angle);
      r.radius_x = c.radius_x;
      r.radius_y = c.radius_y;
      return r;
    } else if constexpr (std::is_same_v<T, ParabolaData>) {
      ParabolaData r;
      r.origin = tp(c.origin);
      r.axis_x = Rotate(c.axis_x, k, angle);
      r.axis_y = Rotate(c.axis_y, k, angle);
      r.a = c.a;
      return r;
    } else if constexpr (std::is_same_v<T, HyperbolaData>) {
      HyperbolaData r;
      r.center = tp(c.center);
      r.axis_x = Rotate(c.axis_x, k, angle);
      r.axis_y = Rotate(c.axis_y, k, angle);
      r.a = c.a;
      r.b = c.b;
      r.branch = c.branch;
      return r;
    } else {
      return g;
    }
  }, g);
}

IntersectionInput TransformScene(const IntersectionInput& in, const Vec3& k,
                                 double angle, const Vec3& shift) {
  IntersectionInput r = in;
  for (QuadricSurface* s : {&r.surface1, &r.surface2}) {
    s->frame.origin = TransformPoint(s->frame.origin, k, angle, shift);
    s->frame.axis_x = Rotate(s->frame.axis_x, k, angle);
    s->frame.axis_y = Rotate(s->frame.axis_y, k, angle);
    s->frame.axis_z = Rotate(s->frame.axis_z, k, angle);
  }
  return r;
}

}  // namespace

TEST(MetamorphicScale, ScenesAreScaleInvariant) {
  const auto scenes = MakeScenes();
  const std::vector<double> scales = {1e-3, 1e3};
  for (const auto& [name, scene] : scenes) {
    for (const double s : scales) {
      SCOPED_TRACE(std::string(name) + " scale=" + std::to_string(s));
      SolverConfig cfg = BaseCfg();
      cfg.recognize_analytic = false;
      cfg.absolute_tolerance = 1e-7 * s;
      const auto ref = IntersectQuadrics(scene, cfg);
      ASSERT_EQ(ref.status, ErrorCode::Success);
      ASSERT_FALSE(ref.curves.empty());
      auto scaled_scene = scene;
      ScaleScene(&scaled_scene, s);
      const auto out = IntersectQuadrics(scaled_scene, cfg);
      ASSERT_EQ(out.status, ref.status);
      ASSERT_EQ(out.curves.size(), ref.curves.size());
      const PolySet ref_set = MakePolySet(ref);
      const PolySet out_set = MakePolySet(out);
      ASSERT_EQ(ref_set.curves.size(), out_set.curves.size());
      double worst = 0.0;
      for (std::size_t i = 0; i < ref_set.curves.size(); ++i) {
        std::vector<Vec3> scaled_ref = ref_set.curves[i];
        for (Vec3& p : scaled_ref) p = VScale(s, p);
        worst = std::max(worst,
                         std::max(OneSidedFamilyPolyline(
                             {scaled_ref}, {out_set.curves[i]},
                             {out_set.closed[i]}),
                             OneSidedFamilyPolyline(
                             {out_set.curves[i]}, {scaled_ref},
                             {ref_set.closed[i]})));
      }
      const double tol = std::max(1e-2 * s, 3.125e-4 * s * s);
      EXPECT_LE(worst, tol) << "hausdorff=" << worst;
    }
  }
}

TEST(MetamorphicRigid, RotatedSceneGivesTransformedCurves) {
  const auto scene = HyperbolaScene();
  SolverConfig cfg = BaseCfg();
  cfg.absolute_tolerance = 1e-9;
  const Vec3 k = {1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0),
                  1.0 / std::sqrt(3.0)};
  const double angle = 0.7;
  const Vec3 shift = {5.0, -3.0, 2.0};
  const auto ref = IntersectQuadrics(scene, cfg);
  ASSERT_EQ(ref.status, ErrorCode::Success);
  ASSERT_FALSE(ref.curves.empty());
  const auto moved = IntersectQuadrics(TransformScene(scene, k, angle, shift),
                                       cfg);
  ASSERT_EQ(moved.status, ErrorCode::Success);
  ASSERT_EQ(moved.curves.size(), ref.curves.size());
  double worst = 0.0;
  for (std::size_t i = 0; i < ref.curves.size(); ++i) {
    const Vec2 dom = ref.curves[i].ParameterDomain;
    const CurveGeometry g = TransformGeometry(ref.curves[i].geometry, k, angle,
                                              shift);
    const auto expected = SampleGeometry(g, dom, ref.curves[i].IsClosed(),
                                         256);
    const PolySet moved_set = MakePolySet(moved);
    worst = std::max(worst,
                     std::max(OneSidedFamilyPolyline(
                                  {expected}, moved_set.curves, moved_set.closed),
                              OneSidedFamilyPolyline(
                                  {moved_set.curves[i]}, {expected},
                                  {ref.curves[i].IsClosed()})));
  }
  EXPECT_LE(worst, 1e-6) << "hausdorff=" << worst;
}

TEST(MetamorphicReferenceOrigin, LargeOffsetResultsAgree) {
  const Vec3 shift = {1e6, -1e6, 1e6};
  auto scene = HyperbolaScene();
  scene.surface1.frame.origin = VAdd(scene.surface1.frame.origin, shift);
  scene.surface2.frame.origin = VAdd(scene.surface2.frame.origin, shift);
  SolverConfig cfg_plain = BaseCfg();
  cfg_plain.absolute_tolerance = 1e-6;
  SolverConfig cfg_ref = cfg_plain;
  cfg_ref.use_reference_origin = true;
  cfg_ref.reference_origin = shift;
  const auto plain = IntersectQuadrics(scene, cfg_plain);
  const auto with_ref = IntersectQuadrics(scene, cfg_ref);
  ASSERT_EQ(plain.status, ErrorCode::Success);
  ASSERT_EQ(with_ref.status, plain.status);
  const double worst = PolyHausdorff(MakePolySet(plain), MakePolySet(with_ref));
  EXPECT_LE(worst, 1e-3) << "hausdorff=" << worst;
}
TEST(MetamorphicTrim, TrimmedCurvesLieOnUntrimmed) {
  IntersectionInput scene;
  scene.surface1 = PlaneZ(0.0);
  scene.surface2 = Sphere(1.0);
  scene.uv1 = BoundedUV(-1.2, 1.2, -0.5, 0.5);
  scene.uv2 = BoundedUV(0.0, kTwoPi, -1.0, 1.0, true);
  SolverConfig cfg = BaseCfg();
  const auto trimmed = IntersectQuadrics(scene, cfg);
  ASSERT_EQ(trimmed.status, ErrorCode::Success);
  cfg.trim_by_uv = false;
  const auto untrimmed = IntersectQuadrics(scene, cfg);
  ASSERT_EQ(untrimmed.status, ErrorCode::Success);
  ASSERT_GE(untrimmed.curves.size(), 1u);
  ASSERT_GE(trimmed.curves.size(), 1u);
  const PolySet untrimmed_set = MakePolySet(untrimmed);
  double worst = 0.0;
  for (const auto& tc : trimmed.curves) {
    const auto pts = SampleGeometry(tc.geometry, tc.ParameterDomain,
                                    tc.IsClosed(), 256);
    worst = std::max(worst,
                     OneSidedFamilyPolyline({pts}, untrimmed_set.curves,
                                            untrimmed_set.closed));
  }
  EXPECT_LE(worst, 1e-6) << "hausdorff=" << worst;
}

TEST(MetamorphicTolerance, NearTangentCurvesLieOnSurfaces) {
  IntersectionInput scene;
  scene.surface1 = Sphere(1.0);
  scene.surface2 = Sphere(1.0, {0.0, 0.0, 1.0 + 1e-6});
  scene.uv1 = BoundedUV(0.0, kTwoPi, -1.0, 1.0, true);
  scene.uv2 = BoundedUV(0.0, kTwoPi, -1.0, 1.0, true);
  SolverConfig cfg = BaseCfg();
  cfg.recognize_analytic = false;
  cfg.tolerance_mode = ToleranceMode::Relaxed;
  for (const double abs_tol : {1e-4, 1e-8}) {
    SCOPED_TRACE(std::string("abs_tol=") + std::to_string(abs_tol));
    cfg.absolute_tolerance = abs_tol;
    const auto out = IntersectQuadrics(scene, cfg);
    ASSERT_EQ(out.status, ErrorCode::Success);
    ASSERT_FALSE(out.curves.empty());
    EXPECT_LE(out.achieved_error, abs_tol + 1e-12);
    double worst = 0.0;
    for (const auto& tc : out.curves) {
      if (const auto* sm = std::get_if<SampledCurveData>(&tc.geometry)) {
        for (const Vec3& p : sm->points) {
          const double d1 = std::abs(VDist(p, Vec3{0.0, 0.0, 0.0}) - 1.0);
          const double d2 = std::abs(VDist(p, Vec3{0.0, 0.0, 1.0 + 1e-6}) - 1.0);
          worst = std::max(worst, std::max(d1, d2));
        }
      }
    }
    EXPECT_LE(worst, 10.0 * abs_tol + 1e-9) << "worst=" << worst;
  }
}

TEST(MetamorphicRecognize, RecognitionPreservesGeometry) {
  const std::vector<IntersectionInput> scenes = {
    MakeScenes()[0].scene, HyperbolaScene(), ParabolaScene()
  };
  for (std::size_t s = 0; s < scenes.size(); ++s) {
    SCOPED_TRACE("scene=" + std::to_string(s));
    SolverConfig cfg = BaseCfg();
    cfg.absolute_tolerance = 1e-9;
    cfg.recognize_analytic = true;
    const auto analytic = IntersectQuadrics(scenes[s], cfg);
    cfg.recognize_analytic = false;
    const auto sampled = IntersectQuadrics(scenes[s], cfg);
    ASSERT_EQ(analytic.status, ErrorCode::Success);
    ASSERT_EQ(sampled.status, analytic.status);
    const PolySet analytic_set = MakePolySet(analytic);
    const PolySet sampled_set = MakePolySet(sampled);
    ASSERT_FALSE(analytic_set.curves.empty());
    ASSERT_FALSE(sampled_set.curves.empty());
    const double coverage = OneSidedFamilyPolyline(
        analytic_set.curves, sampled_set.curves, sampled_set.closed);
    // One-sided budget: analytic curves must stay within 0.05 of the sampled
    // family; the slack absorbs seam gaps left by the dedup stage.
    EXPECT_LE(coverage, 0.05)
        << "analytic uncovered by sampled: " << coverage;
  }
}

namespace {

double HyperbolaRayZSign(const TrimmedCurve& tc) {
  const auto* h = std::get_if<HyperbolaData>(&tc.geometry);
  if (h == nullptr) return 0.0;
  return h->branch * h->axis_x[2];
}

Vec3 EvalHyperbolaConvB(const HyperbolaData& h, double t) {
  const double x = h.branch * h.a * std::cosh(t);
  return VAdd(h.center,
              VAdd(VScale(x, h.axis_x), VScale(h.b * std::sinh(t), h.axis_y)));
}

}  // namespace

TEST(MetamorphicRecognize, HyperbolaBothBranchesPresent) {
  const auto scene = HyperbolaScene();
  SolverConfig cfg = BaseCfg();
  cfg.absolute_tolerance = 1e-9;
  cfg.recognize_analytic = true;
  const auto analytic = IntersectQuadrics(scene, cfg);
  ASSERT_EQ(analytic.status, ErrorCode::Success);
  cfg.recognize_analytic = false;
  const auto sampled = IntersectQuadrics(scene, cfg);
  ASSERT_EQ(sampled.status, ErrorCode::Success);
  ASSERT_EQ(analytic.curves.size(), sampled.curves.size());
  ASSERT_EQ(analytic.curves.size(), 2u);

  const double T = std::acosh(10.0);
  bool has_plus = false;
  bool has_minus = false;
  for (const auto& tc : analytic.curves) {
    SCOPED_TRACE("curve z-sign=" + std::to_string(HyperbolaRayZSign(tc)));
    const auto* h = std::get_if<HyperbolaData>(&tc.geometry);
    ASSERT_NE(h, nullptr);
    EXPECT_NEAR(h->a, 1.0, 1e-9);
    EXPECT_NEAR(h->b, 1.0, 1e-9);
    EXPECT_NEAR(VDist(h->center, Vec3{1.0, 0.0, 0.0}), 0.0, 1e-9);
    EXPECT_NEAR(std::abs(h->branch * h->axis_x[2]), 1.0, 1e-9)
        << "ray must lie on the +z or -z side";
    EXPECT_NEAR(std::abs(h->axis_x[0]), 0.0, 1e-9);
    EXPECT_NEAR(std::abs(h->axis_y[1]), 1.0, 1e-9);
    EXPECT_NEAR(tc.ParameterDomain[0], -T, 1e-3);
    EXPECT_NEAR(tc.ParameterDomain[1], T, 1e-3);
    const double z_sign = HyperbolaRayZSign(tc);
    has_plus = has_plus || z_sign > 0.0;
    has_minus = has_minus || z_sign < 0.0;
    for (const double t : {tc.ParameterDomain[0], tc.ParameterDomain[1]}) {
      const Vec3 p = EvalHyperbolaConvB(*h, t);
      EXPECT_NEAR(p[0], 1.0, 1e-9);
      const double y = p[1];
      const double z = p[2];
      EXPECT_NEAR(z * z - y * y, 1.0, 1e-9);
      EXPECT_NEAR(std::abs(z), 10.0, 1e-6);
    }
  }
  EXPECT_TRUE(has_plus);
  EXPECT_TRUE(has_minus);
  EXPECT_NE(HyperbolaRayZSign(analytic.curves[0]),
            HyperbolaRayZSign(analytic.curves[1]));
}


IntersectionInput EllipseScaleScene() {
  IntersectionInput in;
  const double cb = std::cos(kPi / 6.0);
  const double sb = std::sin(kPi / 6.0);
  in.surface1 = PlaneZ(0.0);
  in.surface1.frame.origin = {0.0, 0.0, 2.0};
  in.surface1.frame.axis_x = {cb, 0.0, -sb};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {sb, 0.0, cb};
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
  in.uv2 = BoundedUV(0.0, kTwoPi, -10.0, 10.0, true);
  return in;
}

IntersectionInput SteinmetzScaleScene() {
  IntersectionInput in;
  in.surface1 = CylinderZ(1.0);
  in.surface2 = CylinderZ(2.0);
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.0, -1.0};
  in.surface2.frame.axis_z = {0.0, 1.0, 0.0};
  in.uv1 = BoundedUV(0.0, kTwoPi, -5.0, 5.0, true);
  in.uv2 = BoundedUV(0.0, kTwoPi, -5.0, 5.0, true);
  return in;
}

IntersectionInput CoaxialCircleScene() {
  IntersectionInput in;
  in.surface1 = Cone(0.25 * kPi);
  in.surface2 = CylinderZ(1.0);
  in.uv1 = BoundedUV(0.0, kTwoPi, -10.0, 10.0, true);
  in.uv2 = BoundedUV(0.0, kTwoPi, -10.0, 10.0, true);
  return in;
}

void ExpectScaleInvariant(const IntersectionInput& scene, double tol_factor) {
  SolverConfig cfg = BaseCfg();
  cfg.recognize_analytic = false;
  const auto ref = IntersectQuadrics(scene, cfg);
  ASSERT_EQ(ref.status, ErrorCode::Success);
  ASSERT_FALSE(ref.curves.empty());
  for (const double s : {1e-1, 1e1}) {
    SCOPED_TRACE(std::string("scale=") + std::to_string(s));
    cfg.absolute_tolerance = 1e-7 * s;
    auto scaled_scene = scene;
    ScaleScene(&scaled_scene, s);
    const auto out = IntersectQuadrics(scaled_scene, cfg);
    ASSERT_EQ(out.status, ErrorCode::Success);
    ASSERT_EQ(out.curves.size(), ref.curves.size());
    const PolySet ref_set = MakePolySet(ref);
    const PolySet out_set = MakePolySet(out);
    double worst = 0.0;
    for (std::size_t i = 0; i < ref_set.curves.size(); ++i) {
      std::vector<Vec3> scaled_ref = ref_set.curves[i];
      for (Vec3& p : scaled_ref) p = VScale(s, p);
      worst = std::max(worst,
                       std::max(OneSidedFamilyPolyline(
                                    {scaled_ref}, {out_set.curves[i]},
                                    {out_set.closed[i]}),
                                OneSidedFamilyPolyline(
                                    {out_set.curves[i]}, {scaled_ref},
                                    {ref_set.closed[i]})));
    }
    const double tol = tol_factor * s;
    EXPECT_LE(worst, tol) << "hausdorff=" << worst;
  }
}

TEST(MetamorphicScale, PlaneConeEllipseScaleInvariant) {
  ExpectScaleInvariant(EllipseScaleScene(), 1e-2);
}

TEST(MetamorphicScale, SteinmetzScaleInvariant) {
  ExpectScaleInvariant(SteinmetzScaleScene(), 1e-2);
}

TEST(MetamorphicRigid, PlaneConeEllipseRotatedScene) {
  const auto scene = EllipseScaleScene();
  SolverConfig cfg = BaseCfg();
  const Vec3 k = {1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0),
                  1.0 / std::sqrt(3.0)};
  const double angle = 0.7;
  const Vec3 shift = {5.0, -3.0, 2.0};
  const auto ref = IntersectQuadrics(scene, cfg);
  ASSERT_EQ(ref.status, ErrorCode::Success);
  ASSERT_EQ(ref.curves.size(), 1u);
  const auto moved = IntersectQuadrics(TransformScene(scene, k, angle, shift),
                                       cfg);
  ASSERT_EQ(moved.status, ErrorCode::Success);
  ASSERT_EQ(moved.curves.size(), 1u);
  const Vec2 dom = ref.curves.front().ParameterDomain;
  const CurveGeometry g = TransformGeometry(ref.curves.front().geometry, k,
                                            angle, shift);
  const auto expected = SampleGeometry(g, dom, ref.curves.front().IsClosed(),
                                       256);
  const PolySet moved_set = MakePolySet(moved);
  const double worst = std::max(
      OneSidedFamilyPolyline({expected}, moved_set.curves, moved_set.closed),
      OneSidedFamilyPolyline({moved_set.curves.front()}, {expected},
                             {ref.curves.front().IsClosed()}));
  EXPECT_LE(worst, 1e-3)
      << "hausdorff=" << worst
      << " (recognition fit accuracy of the ellipse)";
}

TEST(MetamorphicReferenceOrigin, FarCylinderConeSceneAgrees) {
  const Vec3 shift = {1e6, -1e6, 1e6};
  auto scene = CoaxialCircleScene();
  scene.surface1.frame.origin = VAdd(scene.surface1.frame.origin, shift);
  scene.surface2.frame.origin = VAdd(scene.surface2.frame.origin, shift);
  SolverConfig cfg_plain = BaseCfg();
  cfg_plain.absolute_tolerance = 1e-6;
  SolverConfig cfg_ref = cfg_plain;
  cfg_ref.use_reference_origin = true;
  cfg_ref.reference_origin = shift;
  const auto plain = IntersectQuadrics(scene, cfg_plain);
  const auto with_ref = IntersectQuadrics(scene, cfg_ref);
  ASSERT_EQ(plain.status, ErrorCode::Success);
  ASSERT_EQ(with_ref.status, plain.status);
  const double worst = PolyHausdorff(MakePolySet(plain), MakePolySet(with_ref));
  EXPECT_LE(worst, 1e-3) << "hausdorff=" << worst;
}

TEST(MetamorphicRecognize, RecognizeOffMatchesAnalyticGeometry) {
  struct Family {
    const char* name;
    IntersectionInput scene;
  };
  std::vector<Family> families;
  {
    IntersectionInput circle_scene;
    circle_scene.surface1 = PlaneZ(0.0);
    circle_scene.surface2 = Sphere(1.0);
    circle_scene.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
    circle_scene.uv2 = BoundedUV(0.0, kTwoPi, -1.0, 1.0, true);
    families.push_back({"circle", circle_scene});
  }
  {
    IntersectionInput line_scene;
    line_scene.surface1 = PlaneZ(0.0);
    line_scene.surface1.frame.origin = {1.0, 0.0, 0.0};
    line_scene.surface1.frame.axis_x = {0.0, 1.0, 0.0};
    line_scene.surface1.frame.axis_y = {0.0, 0.0, 1.0};
    line_scene.surface1.frame.axis_z = {1.0, 0.0, 0.0};
    line_scene.surface2 = CylinderZ(1.0);
    line_scene.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
    line_scene.uv2 = BoundedUV(0.0, kTwoPi, -10.0, 10.0, true);
    families.push_back({"line", line_scene});
  }
  families.push_back({"ellipse", EllipseScaleScene()});
  families.push_back({"parabola", ParabolaScene()});
  families.push_back({"hyperbola", HyperbolaScene()});
  for (const auto& family : families) {
    SCOPED_TRACE(family.name);
    SolverConfig cfg = BaseCfg();
    cfg.recognize_analytic = true;
    const auto analytic = IntersectQuadrics(family.scene, cfg);
    ASSERT_EQ(analytic.status, ErrorCode::Success);
    ASSERT_FALSE(analytic.curves.empty());
    for (const auto& tc : analytic.curves) {
      ASSERT_TRUE(tc.IsAnalytic());
    }
    cfg.recognize_analytic = false;
    const auto sampled = IntersectQuadrics(family.scene, cfg);
    ASSERT_EQ(sampled.status, ErrorCode::Success);
    ASSERT_EQ(sampled.curves.size(), analytic.curves.size());
    const PolySet sampled_set = MakePolySet(sampled);
    std::vector<std::vector<Vec3>> analytic_polylines;
    std::vector<bool> analytic_closed;
    for (const auto& tc : analytic.curves) {
      analytic_polylines.push_back(
          SampleGeometry(tc.geometry, tc.ParameterDomain, tc.IsClosed(),
                         512));
      analytic_closed.push_back(tc.IsClosed());
    }
    double worst = 0.0;
    for (std::size_t i = 0; i < sampled_set.curves.size(); ++i) {
      worst = std::max(worst,
                       OneSidedFamilyPolyline({sampled_set.curves[i]},
                                              analytic_polylines,
                                              analytic_closed));
    }
    EXPECT_LE(worst, 5e-3)
        << "hausdorff=" << worst
        << " (sampled points must lie on the analytic curve)";
  }
}

}  // namespace levins_lib
