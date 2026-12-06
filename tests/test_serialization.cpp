// =============================================================================
// levins_lib — serialization tests: bit-exact input round trips, output
// reader round trips, session files, lenient and failure-mode behavior
// =============================================================================
#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "levin_curves.h"
#include "levin_intersector.h"
#include "levin_serialization.h"
#include "levin_surfaces.h"

namespace levins_lib {
namespace {

constexpr double kPi = 3.14159265358979323846;

bool SameDouble(double a, double b) {
  if (std::isnan(a) && std::isnan(b)) return true;
  return a == b;
}

bool SameVec2(const Vec2& a, const Vec2& b) {
  return SameDouble(a[0], b[0]) && SameDouble(a[1], b[1]);
}

bool SameVec3(const Vec3& a, const Vec3& b) {
  return SameDouble(a[0], b[0]) && SameDouble(a[1], b[1])
      && SameDouble(a[2], b[2]);
}

bool SameMat4(const Mat4& a, const Mat4& b) {
  for (int i = 0; i < 16; ++i) {
    if (!SameDouble(a.data[i], b.data[i])) return false;
  }
  return true;
}

void ExpectSurfaceEqual(const QuadricSurface& a, const QuadricSurface& b) {
  EXPECT_EQ(a.type, b.type);
  EXPECT_TRUE(SameDouble(a.radius, b.radius));
  EXPECT_TRUE(SameDouble(a.cone_half_angle, b.cone_half_angle));
  EXPECT_TRUE(SameMat4(a.matrix, b.matrix));
  EXPECT_TRUE(SameVec3(a.frame.origin, b.frame.origin));
  EXPECT_TRUE(SameVec3(a.frame.axis_x, b.frame.axis_x));
  EXPECT_TRUE(SameVec3(a.frame.axis_y, b.frame.axis_y));
  EXPECT_TRUE(SameVec3(a.frame.axis_z, b.frame.axis_z));
}

void ExpectUvEqual(const UVDomain& a, const UVDomain& b) {
  EXPECT_TRUE(SameVec2(a.u_range, b.u_range));
  EXPECT_TRUE(SameVec2(a.v_range, b.v_range));
  EXPECT_EQ(a.u_periodic, b.u_periodic);
  EXPECT_EQ(a.v_periodic, b.v_periodic);
}

void ExpectConfigEqual(const SolverConfig& a, const SolverConfig& b) {
  EXPECT_TRUE(SameDouble(a.absolute_tolerance, b.absolute_tolerance));
  EXPECT_TRUE(SameDouble(a.relative_tolerance, b.relative_tolerance));
  EXPECT_TRUE(SameDouble(a.angular_tolerance, b.angular_tolerance));
  EXPECT_TRUE(SameDouble(a.interval_tolerance, b.interval_tolerance));
  EXPECT_TRUE(SameVec3(a.reference_origin, b.reference_origin));
  EXPECT_EQ(a.use_reference_origin, b.use_reference_origin);
  EXPECT_EQ(a.sample_min_count, b.sample_min_count);
  EXPECT_EQ(a.sample_max_count, b.sample_max_count);
  EXPECT_TRUE(SameDouble(a.sample_angle_tolerance, b.sample_angle_tolerance));
  EXPECT_EQ(a.sample_with_tangents, b.sample_with_tangents);
  EXPECT_EQ(a.auto_normalize, b.auto_normalize);
  EXPECT_EQ(a.return_raw_levin, b.return_raw_levin);
  EXPECT_EQ(a.trim_by_uv, b.trim_by_uv);
  EXPECT_EQ(a.recognize_analytic, b.recognize_analytic);
  EXPECT_EQ(a.precision_mode, b.precision_mode);
  EXPECT_EQ(a.tolerance_mode, b.tolerance_mode);
}

QuadricSurface MakeTiltedCone() {
  QuadricSurface s;
  s.type = SurfaceType::Cone;
  const double t = std::tan(0.3 * kPi);
  Mat4 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = -t * t;
  s.matrix = m;
  s.frame.origin = {0.5, 0.25, -0.5};
  const double c = 1.0 / std::sqrt(2.0);
  s.frame.axis_x = {c, 0.0, c};
  s.frame.axis_y = {0.0, 1.0, 0.0};
  s.frame.axis_z = {-c, 0.0, c};
  s.radius = 2.0;
  s.cone_half_angle = 0.3 * kPi;
  return s;
}

IntersectionInput MakeInput() {
  IntersectionInput in;
  in.surface1.type = SurfaceType::Sphere;
  in.surface1.matrix = Mat4::identity();
  in.surface1.matrix(3, 3) = -1.0;
  in.surface1.frame = LocalFrame::identity();
  in.surface1.frame.origin = {0.3, -0.2, 0.4};
  in.surface1.radius = 1.25;
  in.surface2 = MakeTiltedCone();
  in.uv1.u_range = {-20.0, 20.0};
  in.uv1.v_range = {-20.0, 20.0};
  in.uv2.u_range = {0.0, 2.0 * kPi};
  in.uv2.v_range = {-10.0, 10.0};
  in.uv2.u_periodic = true;
  return in;
}

IntersectionInput MakeCircleScene() {
  IntersectionInput in;
  in.surface1.type = SurfaceType::Plane;
  in.surface1.matrix(2, 3) = 0.5;
  in.surface1.matrix(3, 2) = 0.5;
  in.surface1.frame = LocalFrame::identity();
  in.surface2.type = SurfaceType::Sphere;
  in.surface2.matrix = Mat4::identity();
  in.surface2.matrix(3, 3) = -1.0;
  in.surface2.frame = LocalFrame::identity();
  in.surface2.radius = 1.0;
  in.uv1.u_range = {-20.0, 20.0};
  in.uv1.v_range = {-20.0, 20.0};
  in.uv2.u_range = {0.0, 2.0 * kPi};
  in.uv2.v_range = {-1.0, 1.0};
  in.uv2.u_periodic = true;
  return in;
}

SolverConfig MakeConfig() {
  SolverConfig c;
  c.absolute_tolerance = 1e-7;
  c.relative_tolerance = 1e-9;
  c.angular_tolerance = 1e-7;
  c.interval_tolerance = 1e-10;
  c.reference_origin = {1.0, 2.0, 3.0};
  c.use_reference_origin = true;
  c.sample_min_count = 32;
  c.sample_max_count = 1024;
  c.sample_angle_tolerance = 0.05;
  c.sample_with_tangents = true;
  c.auto_normalize = true;
  c.return_raw_levin = true;
  c.trim_by_uv = true;
  c.recognize_analytic = true;
  c.precision_mode = PrecisionMode::Double;
  c.tolerance_mode = ToleranceMode::Relaxed;
  return c;
}

std::string RoundTripInput() {
  std::ostringstream os;
  SerializeInput(MakeInput(), MakeConfig(), os);
  return os.str();
}

}  // namespace

TEST(SerializationRoundTrip, InputIsBitExact) {
  std::istringstream is(RoundTripInput());
  IntersectionInput in;
  SolverConfig cfg;
  ASSERT_TRUE(DeserializeInput(is, in, cfg));
  ExpectSurfaceEqual(MakeInput().surface1, in.surface1);
  ExpectSurfaceEqual(MakeInput().surface2, in.surface2);
  ExpectUvEqual(MakeInput().uv1, in.uv1);
  ExpectUvEqual(MakeInput().uv2, in.uv2);
  ExpectConfigEqual(MakeConfig(), cfg);
}

TEST(SerializationRoundTrip, DeserializedSceneSolvesIdentically) {
  const auto in = MakeInput();
  const auto cfg = MakeConfig();
  const auto out1 = IntersectQuadrics(in, cfg);
  std::istringstream is(RoundTripInput());
  IntersectionInput in2;
  SolverConfig cfg2;
  ASSERT_TRUE(DeserializeInput(is, in2, cfg2));
  const auto out2 = IntersectQuadrics(in2, cfg2);
  std::ostringstream os1;
  std::ostringstream os2;
  SerializeOutput(out1, os1);
  SerializeOutput(out2, os2);
  EXPECT_EQ(os1.str(), os2.str());
}

TEST(SerializationOutput, StructureContainsExpectedFields) {
  IntersectionInput in;
  in.surface1.type = SurfaceType::Plane;
  in.surface1.matrix(2, 3) = 0.5;
  in.surface1.matrix(3, 2) = 0.5;
  in.surface1.frame = LocalFrame::identity();
  in.surface2.type = SurfaceType::Sphere;
  in.surface2.matrix = Mat4::identity();
  in.surface2.matrix(3, 3) = -1.0;
  in.surface2.frame = LocalFrame::identity();
  in.surface2.radius = 1.0;
  in.uv1.u_range = {-20.0, 20.0};
  in.uv1.v_range = {-20.0, 20.0};
  in.uv2.u_range = {0.0, 2.0 * kPi};
  in.uv2.v_range = {-1.0, 1.0};
  in.uv2.u_periodic = true;
  SolverConfig cfg;
  cfg.absolute_tolerance = 1e-9;
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  std::ostringstream os;
  SerializeOutput(out, os);
  const std::string text = os.str();
  EXPECT_NE(text.find("# levins_lib output serialization"), std::string::npos);
  EXPECT_NE(text.find("# version = " + std::to_string(kSerializationVersion)),
            std::string::npos);
  EXPECT_NE(text.find("result.status = Success"), std::string::npos);
  EXPECT_NE(text.find("result.curves.count = 1"), std::string::npos);
  EXPECT_NE(text.find("[curve_0]"), std::string::npos);
  EXPECT_NE(text.find("geometry_type = CircleData"), std::string::npos);
  EXPECT_NE(text.find("curve_0.has_alternative = 0"), std::string::npos);
}

TEST(SerializationOutput, RawAlternativeStaysReserved) {
  IntersectionInput in = MakeCircleScene();
  SolverConfig cfg;
  cfg.absolute_tolerance = 1e-9;
  cfg.return_raw_levin = true;
  cfg.recognize_analytic = false;
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_EQ(out.curves.size(), 1u);
  EXPECT_FALSE(out.curves.front().HasAlternative());
  std::ostringstream os;
  SerializeOutput(out, os);
  const std::string text = os.str();
  EXPECT_NE(text.find("curve_0.has_alternative = 0"), std::string::npos);
  EXPECT_EQ(text.find("alternative.geometry_type"), std::string::npos);
}

TEST(SerializationFiles, InputOutputFileRoundTrip) {
  const std::string in_path =
      "/tmp/opencode/levin_serialization_input_case.txt";
  const std::string out_path =
      "/tmp/opencode/levin_serialization_output_case.txt";
  ASSERT_TRUE(SerializeInputToFile(MakeInput(), MakeConfig(), in_path));
  IntersectionInput in;
  SolverConfig cfg;
  ASSERT_TRUE(DeserializeInputFromFile(in_path, in, cfg));
  ExpectSurfaceEqual(MakeInput().surface1, in.surface1);
  ExpectSurfaceEqual(MakeInput().surface2, in.surface2);
  ExpectUvEqual(MakeInput().uv1, in.uv1);
  ExpectUvEqual(MakeInput().uv2, in.uv2);
  ExpectConfigEqual(MakeConfig(), cfg);

  const auto out = IntersectQuadrics(MakeCircleScene(), cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_TRUE(SerializeOutputToFile(out, out_path));
  std::ifstream ifs(out_path);
  std::string content((std::istreambuf_iterator<char>(ifs)),
                      std::istreambuf_iterator<char>());
  EXPECT_FALSE(content.empty());
  EXPECT_NE(content.find("result.status = Success"), std::string::npos);
}

TEST(SerializationFiles, MissingPathsReturnFalse) {
  IntersectionInput in;
  SolverConfig cfg;
  const auto input = MakeInput();
  const auto config = MakeConfig();
  EXPECT_FALSE(SerializeInputToFile(input,
                                    config,
                                    "/tmp/opencode/no_such_dir_xyz/in.txt"));
  const auto out = IntersectQuadrics(input, config);
  EXPECT_FALSE(SerializeOutputToFile(out,
                                     "/tmp/opencode/no_such_dir_xyz/out.txt"));
  EXPECT_FALSE(DeserializeInputFromFile(
      "/tmp/opencode/no_such_dir_xyz/in.txt", in, cfg));
}

TEST(SerializationInput, EmptyStreamFails) {
  std::istringstream is("");
  IntersectionInput in;
  SolverConfig cfg;
  EXPECT_FALSE(DeserializeInput(is, in, cfg));
}

TEST(SerializationInput, StreamWithoutKeysFails) {
  std::istringstream is("hello world\nfoo bar\n");
  IntersectionInput in;
  SolverConfig cfg;
  EXPECT_FALSE(DeserializeInput(is, in, cfg));
}

TEST(SerializationInput, TruncatedStreamIsLenient) {
  // The reader is per-key lenient: missing keys keep defaults
  // (sample_max_count = 8192, recognize_analytic = true).
  std::istringstream is("surface1.type = Sphere\nsurface1.radius = 2\n");
  IntersectionInput in;
  SolverConfig cfg;
  ASSERT_TRUE(DeserializeInput(is, in, cfg));
  EXPECT_EQ(in.surface1.type, SurfaceType::Sphere);
  EXPECT_EQ(in.surface1.radius, 2.0);
  EXPECT_EQ(in.surface2.type, SurfaceType::Plane);
  EXPECT_EQ(cfg.sample_max_count, 8192);
  EXPECT_EQ(cfg.recognize_analytic, true);
}

TEST(SerializationInput, GarbageValueThrowsAndDoesNotCrash) {
  std::istringstream is("surface1.radius = abc\n");
  IntersectionInput in;
  SolverConfig cfg;
  EXPECT_THROW(DeserializeInput(is, in, cfg), std::exception);
}

TEST(SerializationInput, NonFiniteValuesRoundTrip) {
  auto input = MakeInput();
  auto config = MakeConfig();
  config.absolute_tolerance = std::numeric_limits<double>::quiet_NaN();
  input.uv1.u_range = {std::numeric_limits<double>::quiet_NaN(), 1.0};
  input.surface2.frame.origin = {0.0,
                                 std::numeric_limits<double>::infinity(),
                                 0.0};
  std::ostringstream os;
  SerializeInput(input, config, os);
  std::istringstream is(os.str());
  IntersectionInput in;
  SolverConfig cfg;
  ASSERT_TRUE(DeserializeInput(is, in, cfg));
  EXPECT_TRUE(std::isnan(cfg.absolute_tolerance));
  EXPECT_TRUE(std::isnan(in.uv1.u_range[0]));
  EXPECT_EQ(in.uv1.u_range[1], 1.0);
  EXPECT_TRUE(std::isinf(in.surface2.frame.origin[1]));
}


IntersectionInput MakeSteinmetzInput() {
  IntersectionInput in;
  in.surface1.type = SurfaceType::Cylinder;
  in.surface1.matrix = Mat4::zero();
  in.surface1.matrix(0, 0) = 1.0;
  in.surface1.matrix(1, 1) = 1.0;
  in.surface1.matrix(3, 3) = -1.0;
  in.surface1.frame = LocalFrame::identity();
  in.surface1.radius = 1.0;
  in.surface2.type = SurfaceType::Cylinder;
  in.surface2.matrix = Mat4::zero();
  in.surface2.matrix(0, 0) = 1.0;
  in.surface2.matrix(1, 1) = 1.0;
  in.surface2.matrix(3, 3) = -4.0;
  in.surface2.frame = LocalFrame::identity();
  in.surface2.frame.axis_x = {1.0, 0.0, 0.0};
  in.surface2.frame.axis_y = {0.0, 0.0, -1.0};
  in.surface2.frame.axis_z = {0.0, 1.0, 0.0};
  in.surface2.radius = 2.0;
  in.uv1.u_range = {0.0, 2.0 * kPi};
  in.uv1.v_range = {-5.0, 5.0};
  in.uv1.u_periodic = true;
  in.uv2.u_range = {0.0, 2.0 * kPi};
  in.uv2.v_range = {-5.0, 5.0};
  in.uv2.u_periodic = true;
  return in;
}

IntersectionInput MakeCoaxialConeCylinderInput() {
  IntersectionInput in;
  in.surface1.type = SurfaceType::Cone;
  in.surface1.matrix = Mat4::zero();
  in.surface1.matrix(0, 0) = 1.0;
  in.surface1.matrix(1, 1) = 1.0;
  in.surface1.matrix(2, 2) = -1.0;
  in.surface1.frame = LocalFrame::identity();
  in.surface1.radius = 1.0;
  in.surface1.cone_half_angle = 0.25 * kPi;
  in.surface2.type = SurfaceType::Cylinder;
  in.surface2.matrix = Mat4::zero();
  in.surface2.matrix(0, 0) = 1.0;
  in.surface2.matrix(1, 1) = 1.0;
  in.surface2.matrix(3, 3) = -1.0;
  in.surface2.frame = LocalFrame::identity();
  in.surface2.radius = 1.0;
  in.uv1.u_range = {0.0, 2.0 * kPi};
  in.uv1.v_range = {-10.0, 10.0};
  in.uv1.u_periodic = true;
  in.uv2.u_range = {0.0, 2.0 * kPi};
  in.uv2.v_range = {-10.0, 10.0};
  in.uv2.u_periodic = true;
  return in;
}

void ExpectRoundTripSolvesIdentically(const IntersectionInput& in,
                                      const SolverConfig& cfg) {
  const auto out1 = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out1.status, ErrorCode::Success);
  std::ostringstream os;
  SerializeInput(in, cfg, os);
  std::istringstream is(os.str());
  IntersectionInput in2;
  SolverConfig cfg2;
  ASSERT_TRUE(DeserializeInput(is, in2, cfg2));
  const auto out2 = IntersectQuadrics(in2, cfg2);
  ASSERT_EQ(out2.status, ErrorCode::Success);
  std::ostringstream os1;
  std::ostringstream os2;
  SerializeOutput(out1, os1);
  SerializeOutput(out2, os2);
  EXPECT_EQ(os1.str(), os2.str());
}

TEST(SerializationRoundTrip, CylinderCylinderSceneSolvesIdentically) {
  SolverConfig cfg = MakeConfig();
  cfg.recognize_analytic = false;
  ExpectRoundTripSolvesIdentically(MakeSteinmetzInput(), cfg);
}

TEST(SerializationRoundTrip, ConeCylinderSceneSolvesIdentically) {
  ExpectRoundTripSolvesIdentically(MakeCoaxialConeCylinderInput(),
                                   MakeConfig());
}

std::string GeometryTypeName(const CurveGeometry& g) {
  if (std::holds_alternative<LineData>(g)) return "LineData";
  if (std::holds_alternative<CircleData>(g)) return "CircleData";
  if (std::holds_alternative<EllipseData>(g)) return "EllipseData";
  if (std::holds_alternative<ParabolaData>(g)) return "ParabolaData";
  if (std::holds_alternative<HyperbolaData>(g)) return "HyperbolaData";
  if (std::holds_alternative<SampledCurveData>(g)) return "SampledCurveData";
  if (std::holds_alternative<RawLevinCurve>(g)) return "RawLevinCurve";
  return "Unknown";
}

void ExpectGeometryEqual(const CurveGeometry& a, const CurveGeometry& b) {
  ASSERT_EQ(GeometryTypeName(a), GeometryTypeName(b));
  if (const auto* v = std::get_if<LineData>(&a)) {
    const auto& w = std::get<LineData>(b);
    EXPECT_TRUE(SameVec3(v->origin, w.origin));
    EXPECT_TRUE(SameVec3(v->direction, w.direction));
  }
  else if (const auto* v = std::get_if<CircleData>(&a)) {
    const auto& w = std::get<CircleData>(b);
    EXPECT_TRUE(SameVec3(v->center, w.center));
    EXPECT_TRUE(SameVec3(v->normal, w.normal));
    EXPECT_TRUE(SameVec3(v->axis_x, w.axis_x));
    EXPECT_TRUE(SameDouble(v->radius, w.radius));
  }
  else if (const auto* v = std::get_if<EllipseData>(&a)) {
    const auto& w = std::get<EllipseData>(b);
    EXPECT_TRUE(SameVec3(v->center, w.center));
    EXPECT_TRUE(SameVec3(v->axis_x, w.axis_x));
    EXPECT_TRUE(SameVec3(v->axis_y, w.axis_y));
    EXPECT_TRUE(SameDouble(v->radius_x, w.radius_x));
    EXPECT_TRUE(SameDouble(v->radius_y, w.radius_y));
  }
  else if (const auto* v = std::get_if<ParabolaData>(&a)) {
    const auto& w = std::get<ParabolaData>(b);
    EXPECT_TRUE(SameVec3(v->origin, w.origin));
    EXPECT_TRUE(SameVec3(v->axis_x, w.axis_x));
    EXPECT_TRUE(SameVec3(v->axis_y, w.axis_y));
    EXPECT_TRUE(SameDouble(v->a, w.a));
  }
  else if (const auto* v = std::get_if<HyperbolaData>(&a)) {
    const auto& w = std::get<HyperbolaData>(b);
    EXPECT_TRUE(SameVec3(v->center, w.center));
    EXPECT_TRUE(SameVec3(v->axis_x, w.axis_x));
    EXPECT_TRUE(SameVec3(v->axis_y, w.axis_y));
    EXPECT_TRUE(SameDouble(v->a, w.a));
    EXPECT_TRUE(SameDouble(v->b, w.b));
    EXPECT_TRUE(SameDouble(v->branch, w.branch));
  }
  else if (const auto* v = std::get_if<SampledCurveData>(&a)) {
    const auto& w = std::get<SampledCurveData>(b);
    ASSERT_EQ(v->points.size(), w.points.size());
    ASSERT_EQ(v->parameters.size(), w.parameters.size());
    ASSERT_EQ(v->tangents.size(), w.tangents.size());
    EXPECT_EQ(v->is_periodic, w.is_periodic);
    for (size_t i = 0; i < v->points.size(); ++i) {
      EXPECT_TRUE(SameVec3(v->points[i], w.points[i]));
    }
    for (size_t i = 0; i < v->parameters.size(); ++i) {
      EXPECT_TRUE(SameDouble(v->parameters[i], w.parameters[i]));
    }
    for (size_t i = 0; i < v->tangents.size(); ++i) {
      EXPECT_TRUE(SameVec3(v->tangents[i], w.tangents[i]));
    }
  }
  else if (const auto* v = std::get_if<RawLevinCurve>(&a)) {
    const auto& w = std::get<RawLevinCurve>(b);
    EXPECT_TRUE(SameMat4(v->C1, w.C1));
    EXPECT_TRUE(SameMat4(v->C2, w.C2));
    ASSERT_EQ(v->discriminant_poly.size(), w.discriminant_poly.size());
    for (size_t i = 0; i < v->discriminant_poly.size(); ++i) {
      EXPECT_TRUE(SameDouble(v->discriminant_poly[i], w.discriminant_poly[i]));
    }
    EXPECT_TRUE(SameVec2(v->domain, w.domain));
    EXPECT_EQ(v->is_positive_branch, w.is_positive_branch);
  }
}

void ExpectCurveEqual(const TrimmedCurve& a, const TrimmedCurve& b) {
  EXPECT_TRUE(SameVec2(a.ParameterDomain, b.ParameterDomain));
  EXPECT_EQ(a.orientation, b.orientation);
  EXPECT_EQ(a.is_periodic, b.is_periodic);
  ASSERT_EQ(a.alternative.has_value(), b.alternative.has_value());
  ExpectGeometryEqual(a.geometry, b.geometry);
  if (a.alternative.has_value()) {
    ExpectGeometryEqual(a.alternative.value(), b.alternative.value());
  }
}

void ExpectOutputEqual(const IntersectionOutput& a,
                       const IntersectionOutput& b) {
  EXPECT_EQ(a.status, b.status);
  EXPECT_EQ(a.is_overlapped, b.is_overlapped);
  EXPECT_EQ(a.local_reduction_used, b.local_reduction_used);
  EXPECT_EQ(a.precision_used, b.precision_used);
  EXPECT_TRUE(SameDouble(a.characteristic_length, b.characteristic_length));
  EXPECT_TRUE(SameDouble(a.requested_tolerance, b.requested_tolerance));
  EXPECT_TRUE(SameDouble(a.achieved_error, b.achieved_error));
  EXPECT_TRUE(SameDouble(a.scale_ratio, b.scale_ratio));
  EXPECT_TRUE(SameDouble(a.condition, b.condition));
  ASSERT_EQ(a.singular_points.size(), b.singular_points.size());
  for (size_t i = 0; i < a.singular_points.size(); ++i) {
    EXPECT_TRUE(SameVec3(a.singular_points[i], b.singular_points[i]));
  }
  ASSERT_EQ(a.curves.size(), b.curves.size());
  for (size_t i = 0; i < a.curves.size(); ++i) {
    ExpectCurveEqual(a.curves[i], b.curves[i]);
  }
}

TrimmedCurve MakeLineCurve() {
  TrimmedCurve c;
  c.ParameterDomain = {-2.0, 3.0};
  c.orientation = CurveOrientation::Forward;
  LineData v;
  v.origin = {1.0, 2.0, 3.0};
  v.direction = {0.0, 0.0, 1.0};
  c.geometry = v;
  return c;
}

TrimmedCurve MakeCircleCurve() {
  TrimmedCurve c;
  c.ParameterDomain = {0.0, 2.0 * kPi};
  c.orientation = CurveOrientation::Reversed;
  c.is_periodic = true;
  CircleData v;
  v.center = {0.0, 0.0, 0.5};
  v.normal = {0.0, 0.0, 1.0};
  v.axis_x = {1.0, 0.0, 0.0};
  v.radius = 1.5;
  c.geometry = v;
  return c;
}

TrimmedCurve MakeEllipseCurve() {
  TrimmedCurve c;
  c.ParameterDomain = {0.0, 2.0 * kPi};
  c.is_periodic = true;
  EllipseData v;
  v.center = {1.0, -1.0, 2.0};
  v.axis_x = {2.0, 0.0, 0.0};
  v.axis_y = {0.0, 3.0, 0.0};
  v.radius_x = 2.0;
  v.radius_y = 3.0;
  c.geometry = v;
  return c;
}

TrimmedCurve MakeParabolaCurve() {
  TrimmedCurve c;
  c.ParameterDomain = {-4.0, 5.0};
  ParabolaData v;
  v.origin = {0.0, 0.0, 1.0};
  v.axis_x = {1.0, 0.0, 0.0};
  v.axis_y = {0.0, 0.0, 1.0};
  v.a = 0.75;
  c.geometry = v;
  return c;
}

TrimmedCurve MakeHyperbolaCurve() {
  TrimmedCurve c;
  c.ParameterDomain = {-1.0, 1.0};
  HyperbolaData v;
  v.center = {-1.5, 0.0, 4.5};
  v.axis_x = {0.5, 0.0, -0.5};
  v.axis_y = {0.0, 1.0, 0.0};
  v.a = 3.0;
  v.b = 2.5;
  v.branch = 1.0;
  c.geometry = v;
  return c;
}

TrimmedCurve MakeSampledCurve() {
  TrimmedCurve c;
  c.ParameterDomain = {0.0, 1.0};
  c.is_periodic = true;
  SampledCurveData v;
  v.is_periodic = true;
  v.points = {Vec3{0.0, 1.0, 0.0}, Vec3{1.0, 0.0, 0.5},
              Vec3{0.0, -1.0, 1.0}};
  v.parameters = {0.0, 0.5, 1.0};
  v.tangents = {Vec3{1.0, 0.0, 0.0}, Vec3{0.0, -1.0, 0.0},
                Vec3{-1.0, 0.0, 0.0}};
  c.geometry = std::move(v);
  return c;
}

TrimmedCurve MakeRawAlternativeCurve() {
  TrimmedCurve c = MakeLineCurve();
  RawLevinCurve raw;
  raw.C1 = Mat4::identity();
  raw.C2 = Mat4::identity();
  raw.discriminant_poly = {1.0, -2.0, 0.25};
  raw.domain = {-1.0, 1.0};
  raw.is_positive_branch = false;
  c.alternative = std::move(raw);
  return c;
}

TEST(SerializationOutput, DeserializeOutputRoundTripScene) {
  SolverConfig cfg = MakeConfig();
  cfg.recognize_analytic = false;
  const auto out = IntersectQuadrics(MakeSteinmetzInput(), cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  ASSERT_FALSE(out.curves.empty());
  ASSERT_FALSE(out.curves.front().IsAnalytic());

  std::ostringstream os;
  SerializeOutput(out, os);
  std::istringstream is(os.str());
  IntersectionOutput out2;
  ASSERT_TRUE(DeserializeOutput(is, out2));
  ExpectOutputEqual(out, out2);
}

TEST(SerializationOutput, AllGeometryVariantsRoundTrip) {
  IntersectionOutput out;
  out.status = ErrorCode::Success;
  out.characteristic_length = 3.5;
  out.is_overlapped = true;
  out.requested_tolerance = 1e-7;
  out.achieved_error = 1.234e-9;
  out.precision_used = PrecisionMode::DoubleDouble;
  out.scale_ratio = 5.0;
  out.condition = 123.4;
  out.local_reduction_used = true;
  out.singular_points = {Vec3{0.0, 0.0, 1.0}, Vec3{1.0, 2.0, 3.0}};
  out.curves = {MakeLineCurve(), MakeCircleCurve(), MakeEllipseCurve(),
                MakeParabolaCurve(), MakeHyperbolaCurve(), MakeSampledCurve(),
                MakeRawAlternativeCurve()};

  std::ostringstream os;
  SerializeOutput(out, os);
  std::istringstream is(os.str());
  IntersectionOutput out2;
  ASSERT_TRUE(DeserializeOutput(is, out2));
  ExpectOutputEqual(out, out2);
}

TEST(SerializationOutput, ReaderRejectsEmptyAndGarbage) {
  IntersectionOutput out;
  out.status = ErrorCode::NotImplemented;
  std::istringstream empty("");
  EXPECT_FALSE(DeserializeOutput(empty, out));
  EXPECT_EQ(out.status, ErrorCode::NotImplemented);
  std::istringstream garbage("hello world\nfoo bar\n");
  EXPECT_FALSE(DeserializeOutput(garbage, out));
}

TEST(SerializationRoundTrip, SessionFullRoundTrip) {
  const auto in = MakeSteinmetzInput();
  const auto cfg = MakeConfig();
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);

  std::ostringstream os;
  SerializeSession(in, cfg, out, os);
  IntersectionInput in2;
  SolverConfig cfg2;
  IntersectionOutput out2;
  std::istringstream is(os.str());
  ASSERT_TRUE(DeserializeSession(is, &in2, &cfg2, &out2));
  ExpectSurfaceEqual(in.surface1, in2.surface1);
  ExpectSurfaceEqual(in.surface2, in2.surface2);
  ExpectUvEqual(in.uv1, in2.uv1);
  ExpectUvEqual(in.uv2, in2.uv2);
  ExpectConfigEqual(cfg, cfg2);
  ExpectOutputEqual(out, out2);
}

TEST(SerializationInput, SessionReadsSceneOnlyFile) {
  // A scene-only file through the session API is legal: the [output]
  // section is optional and the output pointer is left untouched.
  std::ostringstream os;
  SerializeInput(MakeInput(), MakeConfig(), os);
  IntersectionOutput sentinel;
  sentinel.status = ErrorCode::NotImplemented;
  IntersectionInput in;
  SolverConfig cfg;
  std::istringstream is(os.str());
  ASSERT_TRUE(DeserializeSession(is, &in, &cfg, &sentinel));
  ExpectSurfaceEqual(MakeInput().surface1, in.surface1);
  ExpectConfigEqual(MakeConfig(), cfg);
  EXPECT_EQ(sentinel.status, ErrorCode::NotImplemented);
}

TEST(SerializationInput, SessionNullPointersAccepted) {
  const auto in = MakeCircleScene();
  SolverConfig cfg;
  cfg.absolute_tolerance = 1e-9;
  const auto out = IntersectQuadrics(in, cfg);
  ASSERT_EQ(out.status, ErrorCode::Success);
  std::ostringstream os;
  SerializeSession(in, cfg, out, os);
  IntersectionOutput out2;
  std::istringstream is(os.str());
  ASSERT_TRUE(DeserializeSession(is, nullptr, nullptr, &out2));
  ExpectOutputEqual(out, out2);
}

TEST(SerializationInput, VersionKeyLenientMismatch) {
  // The version key is informational: a mismatch never rejects the file,
  // readers stay forward-compatible across format growth.
  const auto in = MakeInput();
  const auto cfg = MakeConfig();
  const auto out = IntersectQuadrics(MakeCircleScene(), cfg);
  std::ostringstream os;
  SerializeSession(in, cfg, out, os);
  const std::string text = os.str();
  const std::string needle =
      "version = " + std::to_string(kSerializationVersion);
  const auto pos = text.find(needle);
  ASSERT_NE(pos, std::string::npos);
  std::string mutated = text;
  mutated.replace(pos, needle.size(), "version = 99");
  IntersectionOutput out2;
  IntersectionInput in2;
  SolverConfig cfg2;
  std::istringstream is(mutated);
  ASSERT_TRUE(DeserializeSession(is, &in2, &cfg2, &out2));
  ExpectOutputEqual(out, out2);
}

TEST(SerializationFiles, SessionFileRoundTrip) {
  const std::string path =
      "/tmp/opencode/levin_serialization_session_case.txt";
  const auto in = MakeInput();
  const auto cfg = MakeConfig();
  const auto out = IntersectQuadrics(MakeCircleScene(), cfg);
  ASSERT_TRUE(SerializeSessionToFile(in, cfg, out, path));
  IntersectionInput in2;
  SolverConfig cfg2;
  IntersectionOutput out2;
  ASSERT_TRUE(DeserializeSessionFromFile(path, &in2, &cfg2, &out2));
  ExpectSurfaceEqual(in.surface1, in2.surface1);
  ExpectSurfaceEqual(in.surface2, in2.surface2);
  ExpectConfigEqual(cfg, cfg2);
  ExpectOutputEqual(out, out2);
  EXPECT_FALSE(DeserializeSessionFromFile(
      "/tmp/opencode/no_such_dir_xyz/session.txt", &in2, &cfg2, &out2));
}

}  // namespace levins_lib
