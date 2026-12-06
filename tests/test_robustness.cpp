// =============================================================================
// levins_lib — robustness tests: invalid surfaces, UV domains and configs,
// exception safety, CheckIntersection API agreement, thread safety
// =============================================================================
#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "levin_curves.h"
#include "levin_intersector.h"
#include "levin_serialization.h"
#include "levin_surfaces.h"

namespace levins_lib {
namespace {

constexpr double kPi = 3.14159265358979323846;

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
  c.absolute_tolerance = 1e-9;
  c.relative_tolerance = 1e-9;
  c.sample_min_count = 64;
  c.sample_max_count = 2048;
  c.recognize_analytic = true;
  c.trim_by_uv = true;
  return c;
}

IntersectionInput CircleScene() {
  IntersectionInput in;
  in.surface1 = Plane();
  in.surface2 = Sphere(1.0);
  in.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
  in.uv2 = BoundedUV(0.0, 2.0 * kPi, -1.0, 1.0, true);
  return in;
}

IntersectionInput HyperbolaScene() {
  IntersectionInput in;
  in.surface1 = Plane();
  in.surface1.frame.origin = {1.0, 0.0, 0.0};
  in.surface1.frame.axis_x = {0.0, 0.0, 1.0};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {1.0, 0.0, 0.0};
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
  in.uv2 = BoundedUV(0.0, 2.0 * kPi, -10.0, 10.0, true);
  return in;
}

IntersectionInput ParabolaScene() {
  IntersectionInput in;
  in.surface1 = Plane();
  const double s = 1.0 / std::sqrt(2.0);
  in.surface1.frame.origin = {0.0, 0.0, 1.0};
  in.surface1.frame.axis_x = {s, 0.0, s};
  in.surface1.frame.axis_y = {0.0, 1.0, 0.0};
  in.surface1.frame.axis_z = {-s, 0.0, s};
  in.surface2 = Cone(0.25 * kPi);
  in.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
  in.uv2 = BoundedUV(0.0, 2.0 * kPi, -10.0, 10.0, true);
  return in;
}

}  // namespace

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

SolverConfig Config() {
  SolverConfig c;
  c.absolute_tolerance = 1e-9;
  c.relative_tolerance = 1e-9;
  return c;
}

TEST(InvalidSurface, RejectsAllCases) {
  const double nan_v = std::numeric_limits<double>::quiet_NaN();
  const double inf_v = std::numeric_limits<double>::infinity();
  const std::vector<std::pair<const char*, IntersectionInput>> cases = {
    {"nonsymmetric_matrix", [&]() {
       auto in = CircleScene();
       in.surface2.matrix(0, 3) += 0.1;
       return in;
     }()},
    {"nan_in_matrix", [&]() {
       auto in = CircleScene();
       in.surface2.matrix(1, 1) = nan_v;
       return in;
     }()},
    {"inf_in_matrix", [&]() {
       auto in = CircleScene();
       in.surface2.matrix(3, 3) = inf_v;
       return in;
     }()},
    {"nan_frame_origin", [&]() {
       auto in = CircleScene();
       in.surface2.frame.origin = {nan_v, 0.0, 0.0};
       return in;
     }()},
    {"non_orthonormal_frame", [&]() {
       auto in = CircleScene();
       in.surface2.frame.axis_x = {2.0, 0.0, 0.0};
       return in;
     }()},
    {"zero_radius_sphere", [&]() {
       auto in = CircleScene();
       in.surface2.radius = 0.0;
       return in;
     }()},
    {"negative_radius_cylinder", [&]() {
       auto in = CircleScene();
       in.surface2 = Cylinder(-1.0);
       return in;
     }()},
    {"nan_radius", [&]() {
       auto in = CircleScene();
       in.surface2.radius = nan_v;
       return in;
     }()},
    {"cone_half_angle_zero", [&]() {
       auto in = HyperbolaScene();
       in.surface2.cone_half_angle = 0.0;
       return in;
     }()},
    {"cone_half_angle_not_less_than_half_pi", [&]() {
       auto in = HyperbolaScene();
       in.surface2 = Cone(0.55 * kPi);
       return in;
     }()},
    {"cone_negative_radius", [&]() {
       auto in = HyperbolaScene();
       in.surface2.radius = -1.0;
       return in;
     }()},
    {"nan_cone_half_angle", [&]() {
       auto in = HyperbolaScene();
       in.surface2.cone_half_angle = nan_v;
       return in;
     }()},
  };
  for (const auto& [name, input] : cases) {
    SCOPED_TRACE(name);
    const auto out = IntersectQuadrics(input, Cfg());
    EXPECT_EQ(out.status, ErrorCode::InvalidInput);
    EXPECT_TRUE(out.curves.empty());
    EXPECT_TRUE(out.singular_points.empty());
  }
}

TEST(InvalidUvDomain, RejectsAllCases) {
  const double nan_v = std::numeric_limits<double>::quiet_NaN();
  const std::vector<std::pair<const char*, UVDomain>> cases = {
    {"inverted_u_range", BoundedUV(5.0, 1.0, -20.0, 20.0)},
    {"inverted_v_range", BoundedUV(-20.0, 20.0, 5.0, 1.0)},
    {"nan_in_range", BoundedUV(nan_v, 20.0, -20.0, 20.0)},
    {"infinite_range", BoundedUV(-20.0,
                                 std::numeric_limits<double>::infinity(),
                                 -20.0, 20.0)},
    {"periodic_zero_span", BoundedUV(2.0, 2.0, -10.0, 10.0, true)},
  };
  for (const auto& [name, uv] : cases) {
    SCOPED_TRACE(name);
    auto in = CircleScene();
    in.uv1 = uv;
    const auto out = IntersectQuadrics(in, Cfg());
    EXPECT_EQ(out.status, ErrorCode::InvalidInput);
    EXPECT_TRUE(out.curves.empty());
  }
}

TEST(InvalidConfig, RejectsAllCases) {
  const double nan_v = std::numeric_limits<double>::quiet_NaN();
  const std::vector<std::pair<const char*, SolverConfig>> cases = {
    {"relative_tolerance_zero", []() {
       auto c = Cfg();
       c.relative_tolerance = 0.0;
       return c;
     }()},
    {"relative_tolerance_nan", [&]() {
       auto c = Cfg();
       c.relative_tolerance = nan_v;
       return c;
     }()},
    {"absolute_tolerance_negative", []() {
       auto c = Cfg();
       c.absolute_tolerance = -1.0;
       return c;
     }()},
    {"angular_tolerance_zero", []() {
       auto c = Cfg();
       c.angular_tolerance = 0.0;
       return c;
     }()},
    {"interval_tolerance_zero", []() {
       auto c = Cfg();
       c.interval_tolerance = 0.0;
       return c;
     }()},
    {"sample_min_count_one", []() {
       auto c = Cfg();
       c.sample_min_count = 1;
       return c;
     }()},
    {"sample_max_below_min", []() {
       auto c = Cfg();
       c.sample_max_count = 2;
       c.sample_min_count = 8;
       return c;
     }()},
    {"sample_angle_tolerance_zero", []() {
       auto c = Cfg();
       c.sample_angle_tolerance = 0.0;
       return c;
     }()},
  };
  for (const auto& [name, cfg] : cases) {
    SCOPED_TRACE(name);
    const auto out = IntersectQuadrics(CircleScene(), cfg);
    EXPECT_EQ(out.status, ErrorCode::InvalidInput);
    EXPECT_TRUE(out.curves.empty());
    EXPECT_TRUE(out.singular_points.empty());
  }
}

TEST(DegenerateInput, ZeroMatrixIsUnsupported) {
  auto in = CircleScene();
  in.surface2.matrix = Mat4::zero();
  in.surface2.type = SurfaceType::Plane;
  const auto out = IntersectQuadrics(in, Cfg());
  EXPECT_EQ(out.status, ErrorCode::UnsupportedInput);
  EXPECT_TRUE(out.curves.empty());
}

TEST(DegenerateInput, NoExceptionsOnInvalidInputs) {
  auto bad = CircleScene();
  bad.surface1.matrix(0, 0) = std::numeric_limits<double>::quiet_NaN();
  auto bad_uv = CircleScene();
  bad_uv.uv2.v_range = {5.0, 1.0};
  auto bad_cfg = Cfg();
  bad_cfg.relative_tolerance = 0.0;
  EXPECT_NO_THROW(IntersectQuadrics(bad, Cfg()));
  EXPECT_NO_THROW(IntersectQuadrics(CircleScene(), bad_cfg));
  EXPECT_NO_THROW(IntersectQuadrics(bad_uv, Cfg()));
  bool flag = false;
  EXPECT_NO_THROW(CheckIntersection(flag, bad, Cfg()));
  EXPECT_NO_THROW(CheckIntersection(flag, CircleScene(), bad_cfg));
}

TEST(CheckIntersectionApi, AgreesWithFullSolver) {
  struct Case {
    double plane_z;
    bool expected;
    const char* name;
  };
  const std::vector<Case> cases = {
    {0.5, true, "secant"},
    {1.0, true, "tangent"},
    {1.5, false, "disjoint"},
  };
  for (const auto& c : cases) {
    SCOPED_TRACE(c.name);
    auto in = CircleScene();
    in.surface1.frame.origin = {0.0, 0.0, c.plane_z};
    bool hit = !c.expected;
    const ErrorCode st = CheckIntersection(hit, in, Cfg());
    EXPECT_EQ(st, c.expected ? ErrorCode::Success
                             : ErrorCode::NoIntersection);
    EXPECT_EQ(hit, c.expected);
    const auto out = IntersectQuadrics(in, Cfg());
    const bool solver_hit =
        !out.curves.empty() || !out.singular_points.empty()
        || out.status == ErrorCode::SurfacesCoincident;
    EXPECT_EQ(hit, solver_hit);
  }
}

TEST(CheckIntersectionApi, CoincidentSurfacesReportTrue) {
  IntersectionInput in;
  in.surface1 = Plane();
  in.surface2 = Plane();
  in.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
  in.uv2 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
  bool hit = false;
  const ErrorCode st = CheckIntersection(hit, in, Cfg());
  EXPECT_EQ(st, ErrorCode::Success);
  EXPECT_TRUE(hit);
}

TEST(CheckIntersectionApi, InvalidInputsReturnInvalidInput) {
  bool hit = true;
  auto bad_cfg = Cfg();
  bad_cfg.relative_tolerance = 0.0;
  EXPECT_EQ(CheckIntersection(hit, CircleScene(), bad_cfg),
            ErrorCode::InvalidInput);
  EXPECT_FALSE(hit);
  auto bad = CircleScene();
  bad.surface2.radius = -1.0;
  EXPECT_EQ(CheckIntersection(hit, bad, Cfg()), ErrorCode::InvalidInput);
  EXPECT_FALSE(hit);
}

TEST(Concurrency, ParallelSolvesMatchSerialReference) {
  // Serialized output serves as a byte-exact fingerprint of a solve:
  // identical strings imply identical curves, diagnostics and status.
  const std::vector<IntersectionInput> scenes = {
    CircleScene(), HyperbolaScene(), ParabolaScene()
  };
  std::vector<std::string> reference;
  for (const auto& in : scenes) {
    const auto out = IntersectQuadrics(in, Cfg());
    ASSERT_EQ(out.status, ErrorCode::Success);
    std::ostringstream os;
    SerializeOutput(out, os);
    reference.push_back(os.str());
  }
  constexpr int kThreads = 8;
  constexpr int kRepeats = 4;
  std::vector<std::vector<std::string>> results(kThreads);
  std::vector<std::thread> workers;
  for (int w = 0; w < kThreads; ++w) {
    workers.emplace_back([&scenes, &reference, &results, w]() {
      for (int r = 0; r < kRepeats; ++r) {
        for (std::size_t i = 0; i < scenes.size(); ++i) {
          const auto out = IntersectQuadrics(scenes[i], Cfg());
          std::ostringstream os;
          SerializeOutput(out, os);
          results[w].push_back(os.str());
        }
      }
    });
  }
  for (auto& w : workers) w.join();
  for (int w = 0; w < kThreads; ++w) {
    ASSERT_EQ(results[w].size(), kRepeats * scenes.size());
    for (int r = 0; r < kRepeats; ++r) {
      for (std::size_t i = 0; i < scenes.size(); ++i) {
        SCOPED_TRACE(std::string("thread=") + std::to_string(w)
                     + " repeat=" + std::to_string(r)
                     + " scene=" + std::to_string(i));
        EXPECT_EQ(results[w][r * scenes.size() + i], reference[i]);
      }
    }
  }
}

TEST(SolverConfig, DefaultConfigIsValid) {
  EXPECT_TRUE(SolverConfig{}.IsValid());
}

TEST(InvalidInput, RejectsEmptyInput) {
  const IntersectionInput input{};
  const IntersectionOutput output = IntersectQuadrics(input, SolverConfig{});
  EXPECT_EQ(output.status, ErrorCode::InvalidInput);
}

TEST(DegenerateInput, DegenerateMatrixUnsupportedInput) {
  IntersectionInput in;
  in.surface1 = Plane(0.0);
  in.surface1.matrix = Mat4::zero();
  in.uv1 = BoxUV(-5.0, 5.0, -5.0, 5.0);
  in.surface2 = Sphere(1.0);
  in.uv2 = PeriodicUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi);
  const auto out = IntersectQuadrics(in, Config());
  EXPECT_EQ(out.status, ErrorCode::UnsupportedInput);
}

TEST(CheckIntersectionApi, TangencyCasesReportTrue) {
  auto sphere_uv = []() {
    return BoundedUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi, true);
  };
  IntersectionInput external;
  external.surface1 = Sphere(1.0);
  external.surface2 = Sphere(1.0, {0.0, 0.0, 2.0});
  external.uv1 = sphere_uv();
  external.uv2 = sphere_uv();
  bool hit = false;
  EXPECT_EQ(CheckIntersection(hit, external, Cfg()), ErrorCode::Success);
  EXPECT_TRUE(hit);
  IntersectionInput internal;
  internal.surface1 = Sphere(2.0);
  internal.surface2 = Sphere(1.0, {0.0, 0.0, 1.0});
  internal.uv1 = sphere_uv();
  internal.uv2 = sphere_uv();
  hit = false;
  EXPECT_EQ(CheckIntersection(hit, internal, Cfg()), ErrorCode::Success);
  EXPECT_TRUE(hit);
  IntersectionInput plane_touch;
  plane_touch.surface1 = Plane(1.0);
  plane_touch.surface2 = Sphere(1.0);
  plane_touch.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
  plane_touch.uv2 = sphere_uv();
  hit = false;
  EXPECT_EQ(CheckIntersection(hit, plane_touch, Cfg()), ErrorCode::Success);
  EXPECT_TRUE(hit);
}

TEST(CheckIntersectionApi, DisjointCasesReportFalse) {
  auto sphere_uv = []() {
    return BoundedUV(0.0, 2.0 * kPi, -0.5 * kPi, 0.5 * kPi, true);
  };
  IntersectionInput concentric;
  concentric.surface1 = Sphere(1.0);
  concentric.surface2 = Sphere(2.0);
  concentric.uv1 = sphere_uv();
  concentric.uv2 = sphere_uv();
  bool hit = true;
  EXPECT_EQ(CheckIntersection(hit, concentric, Cfg()),
            ErrorCode::NoIntersection);
  EXPECT_FALSE(hit);
  IntersectionInput separated;
  separated.surface1 = Plane(2.0);
  separated.surface2 = Sphere(1.0);
  separated.uv1 = BoundedUV(-20.0, 20.0, -20.0, 20.0);
  separated.uv2 = sphere_uv();
  hit = true;
  EXPECT_EQ(CheckIntersection(hit, separated, Cfg()),
            ErrorCode::NoIntersection);
  EXPECT_FALSE(hit);
  IntersectionInput nested;
  nested.surface1 = Cylinder(1.0);
  nested.surface2 = Cylinder(2.0);
  nested.uv1 = BoundedUV(0.0, 2.0 * kPi, -10.0, 10.0, true);
  nested.uv2 = BoundedUV(0.0, 2.0 * kPi, -10.0, 10.0, true);
  hit = true;
  EXPECT_EQ(CheckIntersection(hit, nested, Cfg()),
            ErrorCode::NoIntersection);
  EXPECT_FALSE(hit);
}

TEST(CheckIntersectionApi, NearTangentAgreesWithSolver) {
  for (const double offset : {1.0 + 1e-6, 1.0 - 1e-6}) {
    SCOPED_TRACE(offset > 1.0 ? "gap" : "overlap");
    auto in = CircleScene();
    in.surface1.frame.origin = {0.0, 0.0, offset};
    bool hit = false;
    const ErrorCode st = CheckIntersection(hit, in, Cfg());
    const auto out = IntersectQuadrics(in, Cfg());
    const bool solver_hit = !out.curves.empty()
        || !out.singular_points.empty();
    EXPECT_EQ(hit, solver_hit);
    EXPECT_EQ(st, solver_hit ? ErrorCode::Success : ErrorCode::NoIntersection);
  }
}

}  // namespace levins_lib
