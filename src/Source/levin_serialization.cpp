// =============================================================================
// levins_lib — standalone library for quadric surface intersection
// Module: serialization of input and output data for debugging and logs
// =============================================================================

#include "levin_serialization.h"
#include "levin_surfaces.h"
#include "levin_curves.h"

#include <fstream>
#include <sstream>
#include <iomanip>
#include <map>
#include <vector>
#include <variant>

namespace levins_lib {

namespace {

// =============================================================================
// Write helper functions
// =============================================================================

/// <summary>Stream manipulator that selects full (17-digit) precision for doubles.</summary>
static std::ostream& FullPrecision(std::ostream& os) {
    os << std::setprecision(17);
    return os;
}

/// <summary>Writes a single key-value pair.</summary>
template <typename T>
static void WriteKv(std::ostream& os, const std::string& key, const T& value) {
    FullPrecision(os) << key << " = " << value << "\n";
}

/// <summary>Writes a bool as 0/1.</summary>
static void WriteBool(std::ostream& os, const std::string& key, bool value) {
    os << key << " = " << (value ? 1 : 0) << "\n";
}

/// <summary>Writes a Vec3 as three space-separated values.</summary>
static void WriteVec3(std::ostream& os, const std::string& key, const Vec3& v) {
    FullPrecision(os) << key << " = " << v[0] << " " << v[1] << " " << v[2] << "\n";
}

/// <summary>Writes a Vec2 as two space-separated values.</summary>
static void WriteVec2(std::ostream& os, const std::string& key, const Vec2& v) {
    FullPrecision(os) << key << " = " << v[0] << " " << v[1] << "\n";
}

/// <summary>Writes a Mat4 as 16 space-separated values.</summary>
static void WriteMat4(std::ostream& os, const std::string& key, const Mat4& m) {
    FullPrecision(os) << key << " =";
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            os << " " << m(i, j);
        }
    }
    os << "\n";
}

/// <summary>Writes a double array (".count" key plus space-separated values).</summary>
static void WriteDoubleArray(std::ostream& os, const std::string& key, const std::vector<double>& v) {
    WriteKv(os, key + ".count", v.size());
    FullPrecision(os) << key << " =";
    for (const double x : v) {
        os << " " << x;
    }
    os << "\n";
}

// =============================================================================
// Enum-to-string conversions
// =============================================================================

/// <summary>Converts a SurfaceType to its serialization name.</summary>
static const char* SurfaceTypeToString(SurfaceType t) {
    switch (t) {
        case SurfaceType::Plane:    return "Plane";
        case SurfaceType::Sphere:   return "Sphere";
        case SurfaceType::Cylinder: return "Cylinder";
        case SurfaceType::Cone:     return "Cone";
        default:                    return "Unknown";
    }
}

/// <summary>Parses a SurfaceType from its serialization name; unknown names map to Plane.</summary>
static SurfaceType StringToSurfaceType(const std::string& s) {
    if (s == "Plane")    return SurfaceType::Plane;
    if (s == "Sphere")   return SurfaceType::Sphere;
    if (s == "Cylinder") return SurfaceType::Cylinder;
    if (s == "Cone")     return SurfaceType::Cone;
    return SurfaceType::Plane;
}

/// <summary>Converts an ErrorCode to its serialization name.</summary>
static const char* ErrorCodeToString(ErrorCode c) {
    switch (c) {
        case ErrorCode::Success:            return "Success";
        case ErrorCode::InvalidInput:       return "InvalidInput";
        case ErrorCode::NoIntersection:     return "NoIntersection";
        case ErrorCode::SurfacesCoincident: return "SurfacesCoincident";
        case ErrorCode::IllConditioned:     return "IllConditioned";
        case ErrorCode::ToleranceNotMet:    return "ToleranceNotMet";
        case ErrorCode::UnsupportedInput:   return "UnsupportedInput";
        case ErrorCode::UvTrimmingFailed:   return "UvTrimmingFailed";
        case ErrorCode::SamplingFailed:     return "SamplingFailed";
        case ErrorCode::NotImplemented:     return "NotImplemented";
        case ErrorCode::InternalError:      return "InternalError";
        default:                            return "Unknown";
    }
}

/// <summary>Converts a CurveOrientation to its serialization name.</summary>
static const char* OrientationToString(CurveOrientation o) {
    return o == CurveOrientation::Forward ? "Forward" : "Reversed";
}

/// <summary>Returns the geometry type name of a CurveGeometry variant.</summary>
static const char* GeometryTypeName(const CurveGeometry& g) {
    return std::visit([](const auto& v) -> const char* {
        using T = std::decay_t<decltype(v)>;
        if constexpr (std::is_same_v<T, LineData>)         return "LineData";
        if constexpr (std::is_same_v<T, CircleData>)       return "CircleData";
        if constexpr (std::is_same_v<T, EllipseData>)      return "EllipseData";
        if constexpr (std::is_same_v<T, ParabolaData>)     return "ParabolaData";
        if constexpr (std::is_same_v<T, HyperbolaData>)    return "HyperbolaData";
        if constexpr (std::is_same_v<T, SampledCurveData>) return "SampledCurveData";
        if constexpr (std::is_same_v<T, RawLevinCurve>)    return "RawLevinCurve";
        return "Unknown";
    }, g);
}

// =============================================================================
// Structure writers
// =============================================================================

/// <summary>Writes a QuadricSurface under the given key prefix.</summary>
static void WriteSurface(std::ostream& os, const std::string& prefix, const QuadricSurface& s) {
    WriteKv(os, prefix + ".type", SurfaceTypeToString(s.type));
    WriteKv(os, prefix + ".radius", s.radius);
    WriteKv(os, prefix + ".cone_half_angle", s.cone_half_angle);
    WriteMat4(os, prefix + ".matrix", s.matrix);
    WriteVec3(os, prefix + ".frame.origin", s.frame.origin);
    WriteVec3(os, prefix + ".frame.axis_x", s.frame.axis_x);
    WriteVec3(os, prefix + ".frame.axis_y", s.frame.axis_y);
    WriteVec3(os, prefix + ".frame.axis_z", s.frame.axis_z);
}

/// <summary>Writes a UVDomain under the given key prefix.</summary>
static void WriteUvDomain(std::ostream& os, const std::string& prefix, const UVDomain& uv) {
    WriteVec2(os, prefix + ".u_range", uv.u_range);
    WriteVec2(os, prefix + ".v_range", uv.v_range);
    WriteBool(os, prefix + ".u_periodic", uv.u_periodic);
    WriteBool(os, prefix + ".v_periodic", uv.v_periodic);
}

/// <summary>Writes the SolverConfig fields under "config." keys.</summary>
static void WriteConfig(std::ostream& os, const SolverConfig& c) {
    WriteKv(os, "config.absolute_tolerance", c.absolute_tolerance);
    WriteKv(os, "config.relative_tolerance", c.relative_tolerance);
    WriteKv(os, "config.angular_tolerance", c.angular_tolerance);
    WriteKv(os, "config.interval_tolerance", c.interval_tolerance);
    WriteKv(os, "config.sample_min_count", c.sample_min_count);
    WriteKv(os, "config.sample_max_count", c.sample_max_count);
    WriteKv(os, "config.sample_angle_tolerance", c.sample_angle_tolerance);
    WriteBool(os, "config.sample_with_tangents", c.sample_with_tangents);
    WriteBool(os, "config.auto_normalize", c.auto_normalize);
    WriteBool(os, "config.return_raw_levin", c.return_raw_levin);
    WriteBool(os, "config.trim_by_uv", c.trim_by_uv);
    WriteBool(os, "config.recognize_analytic", c.recognize_analytic);
    WriteVec3(os, "config.reference_origin", c.reference_origin);
    WriteBool(os, "config.use_reference_origin", c.use_reference_origin);
    WriteKv(os, "config.precision_mode", static_cast<int>(c.precision_mode));
    WriteKv(os, "config.tolerance_mode", static_cast<int>(c.tolerance_mode));
}

/// <summary>Writes the active CurveGeometry alternative under the given key prefix.</summary>
static void WriteGeometry(std::ostream& os, const std::string& prefix, const CurveGeometry& g) {
    WriteKv(os, prefix + ".geometry_type", GeometryTypeName(g));

    std::visit([&](const auto& v) {
        using T = std::decay_t<decltype(v)>;

        if constexpr (std::is_same_v<T, LineData>) {
            WriteVec3(os, prefix + ".line.origin", v.origin);
            WriteVec3(os, prefix + ".line.direction", v.direction);
        }
        else if constexpr (std::is_same_v<T, CircleData>) {
            WriteVec3(os, prefix + ".circle.center", v.center);
            WriteVec3(os, prefix + ".circle.normal", v.normal);
            WriteVec3(os, prefix + ".circle.axis_x", v.axis_x);
            WriteKv(os, prefix + ".circle.radius", v.radius);
        }
        else if constexpr (std::is_same_v<T, EllipseData>) {
            WriteVec3(os, prefix + ".ellipse.center", v.center);
            WriteVec3(os, prefix + ".ellipse.axis_x", v.axis_x);
            WriteVec3(os, prefix + ".ellipse.axis_y", v.axis_y);
            WriteKv(os, prefix + ".ellipse.radius_x", v.radius_x);
            WriteKv(os, prefix + ".ellipse.radius_y", v.radius_y);
        }
        else if constexpr (std::is_same_v<T, ParabolaData>) {
            WriteVec3(os, prefix + ".parabola.origin", v.origin);
            WriteVec3(os, prefix + ".parabola.axis_x", v.axis_x);
            WriteVec3(os, prefix + ".parabola.axis_y", v.axis_y);
            WriteKv(os, prefix + ".parabola.a", v.a);
        }
        else if constexpr (std::is_same_v<T, HyperbolaData>) {
            WriteVec3(os, prefix + ".hyperbola.center", v.center);
            WriteVec3(os, prefix + ".hyperbola.axis_x", v.axis_x);
            WriteVec3(os, prefix + ".hyperbola.axis_y", v.axis_y);
            WriteKv(os, prefix + ".hyperbola.a", v.a);
            WriteKv(os, prefix + ".hyperbola.b", v.b);
            WriteKv(os, prefix + ".hyperbola.branch", v.branch);
        }
        else if constexpr (std::is_same_v<T, SampledCurveData>) {
            WriteKv(os, prefix + ".sampled.points.count", v.points.size());
            WriteKv(os, prefix + ".sampled.parameters.count", v.parameters.size());
            WriteKv(os, prefix + ".sampled.tangents.count", v.tangents.size());
            WriteBool(os, prefix + ".sampled.is_periodic", v.is_periodic);
            for (size_t i = 0; i < v.points.size(); ++i) {
                WriteVec3(os, prefix + ".sampled.points[" + std::to_string(i) + "]", v.points[i]);
            }
            for (size_t i = 0; i < v.parameters.size(); ++i) {
                WriteKv(os, prefix + ".sampled.parameters[" + std::to_string(i) + "]", v.parameters[i]);
            }
            for (size_t i = 0; i < v.tangents.size(); ++i) {
                WriteVec3(os, prefix + ".sampled.tangents[" + std::to_string(i) + "]", v.tangents[i]);
            }
        }
        else if constexpr (std::is_same_v<T, RawLevinCurve>) {
            WriteMat4(os, prefix + ".raw.C1", v.C1);
            WriteMat4(os, prefix + ".raw.C2", v.C2);
            WriteDoubleArray(os, prefix + ".raw.discriminant_poly", v.discriminant_poly);
            WriteVec2(os, prefix + ".raw.domain", v.domain);
            WriteBool(os, prefix + ".raw.is_positive_branch", v.is_positive_branch);
        }
    }, g);
}

/// <summary>Writes one TrimmedCurve under the "curve_<index>" prefix.</summary>
static void WriteCurve(std::ostream& os, size_t index, const TrimmedCurve& c) {
    const std::string prefix = "curve_" + std::to_string(index);
    os << "\n[" << prefix << "]\n";
    WriteVec2(os, prefix + ".parameter_domain", c.ParameterDomain);
    WriteKv(os, prefix + ".orientation", OrientationToString(c.orientation));
    WriteBool(os, prefix + ".is_periodic", c.is_periodic);
    WriteBool(os, prefix + ".has_alternative", c.alternative.has_value());
    WriteGeometry(os, prefix, c.geometry);
    if (c.alternative.has_value()) {
        WriteGeometry(os, prefix + ".alternative", c.alternative.value());
    }
}

/// <summary>Writes the result fields of an IntersectionOutput.</summary>
static void WriteOutputBody(std::ostream& os, const IntersectionOutput& output) {
    WriteKv(os, "result.status", ErrorCodeToString(output.status));
    WriteKv(os, "result.characteristic_length", output.characteristic_length);
    WriteBool(os, "result.is_overlapped", output.is_overlapped);
    WriteKv(os, "result.requested_tolerance", output.requested_tolerance);
    WriteKv(os, "result.achieved_error", output.achieved_error);
    WriteKv(os, "result.precision_used", static_cast<int>(output.precision_used));
    WriteKv(os, "result.scale_ratio", output.scale_ratio);
    WriteKv(os, "result.condition", output.condition);
    WriteBool(os, "result.local_reduction_used", output.local_reduction_used);
    WriteKv(os, "result.singular_points.count", output.singular_points.size());
    for (size_t i = 0; i < output.singular_points.size(); ++i) {
        WriteVec3(os, "result.singular_points[" + std::to_string(i) + "]", output.singular_points[i]);
    }
    WriteKv(os, "result.curves.count", output.curves.size());

    for (size_t i = 0; i < output.curves.size(); ++i) {
        WriteCurve(os, i, output.curves[i]);
    }
}

} // namespace (anonymous)

// =============================================================================
// Public serialization functions
// =============================================================================

void SerializeInput(
    const IntersectionInput& input,
    const SolverConfig& config,
    std::ostream& os) {
    
    os << "# levins_lib input serialization\n";
    os << "# version = " << kSerializationVersion << "\n\n";
    
    WriteSurface(os, "surface1", input.surface1);
    os << "\n";
    WriteSurface(os, "surface2", input.surface2);
    os << "\n";
    WriteUvDomain(os, "uv1", input.uv1);
    os << "\n";
    WriteUvDomain(os, "uv2", input.uv2);
    os << "\n";
    WriteConfig(os, config);
}

void SerializeOutput(
    const IntersectionOutput& output,
    std::ostream& os) {
    
    os << "# levins_lib output serialization\n";
    os << "# version = " << kSerializationVersion << "\n\n";
    
    WriteOutputBody(os, output);
}

bool SerializeInputToFile(
    const IntersectionInput& input,
    const SolverConfig& config,
    const std::string& path) {
    
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    SerializeInput(input, config, ofs);
    return ofs.good();
}

bool SerializeOutputToFile(
    const IntersectionOutput& output,
    const std::string& path) {
    
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    SerializeOutput(output, ofs);
    return ofs.good();
}

void SerializeSession(
    const IntersectionInput& input,
    const SolverConfig& config,
    const IntersectionOutput& output,
    std::ostream& os) {
    
    os << "# levins_lib session serialization\n";
    os << "# version = " << kSerializationVersion << "\n\n";
    WriteKv(os, "version", kSerializationVersion);
    
    os << "\n[input]\n";
    WriteSurface(os, "surface1", input.surface1);
    os << "\n";
    WriteSurface(os, "surface2", input.surface2);
    os << "\n";
    WriteUvDomain(os, "uv1", input.uv1);
    os << "\n";
    WriteUvDomain(os, "uv2", input.uv2);
    
    os << "\n[config]\n";
    WriteConfig(os, config);
    
    os << "\n[output]\n";
    WriteOutputBody(os, output);
}

bool SerializeSessionToFile(
    const IntersectionInput& input,
    const SolverConfig& config,
    const IntersectionOutput& output,
    const std::string& path) {
    
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    SerializeSession(input, config, output, ofs);
    return ofs.good();
}

// =============================================================================
// Deserialization
// =============================================================================

namespace {

/// <summary>Parses the stream into a key-value map.</summary>
static std::map<std::string, std::string> ParseKeyValue(std::istream& is) {
    std::map<std::string, std::string> kv;
    std::string line;
    while (std::getline(is, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (line[0] == '[' && line.back() == ']') continue; // section headers
        
        const auto eq_pos = line.find('=');
        if (eq_pos == std::string::npos) continue;
        
        std::string key = line.substr(0, eq_pos);
        std::string value = line.substr(eq_pos + 1);
        
        while (!key.empty() && key.back() == ' ') key.pop_back();
        while (!key.empty() && key.front() == ' ') key.erase(key.begin());
        while (!value.empty() && value.front() == ' ') value.erase(value.begin());
        while (!value.empty() && value.back() == ' ') value.pop_back();
        while (!value.empty() && (value.back() == '\r' || value.back() == '\n')) value.pop_back();
        
        kv[key] = value;
    }
    return kv;
}

/// <summary>Reads a double by key; returns default_val when the key is absent.</summary>
static double ParseDouble(const std::map<std::string, std::string>& kv, const std::string& key, double default_val = 0.0) {
    auto it = kv.find(key);
    if (it == kv.end()) return default_val;
    return std::stod(it->second);
}

/// <summary>Reads an int by key; returns default_val when the key is absent.</summary>
static int ParseInt(const std::map<std::string, std::string>& kv, const std::string& key, int default_val = 0) {
    auto it = kv.find(key);
    if (it == kv.end()) return default_val;
    return std::stoi(it->second);
}

/// <summary>Reads a bool by key ("1"/"true"/"True"); returns default_val when the key is absent.</summary>
static bool ParseBool(const std::map<std::string, std::string>& kv, const std::string& key, bool default_val = false) {
    auto it = kv.find(key);
    if (it == kv.end()) return default_val;
    return it->second == "1" || it->second == "true" || it->second == "True";
}

/// <summary>Reads a string by key; returns default_val when the key is absent.</summary>
static std::string ParseString(const std::map<std::string, std::string>& kv, const std::string& key, const std::string& default_val = "") {
    auto it = kv.find(key);
    if (it == kv.end()) return default_val;
    return it->second;
}

/// <summary>Reads the next token as a double (nan/inf handled by std::stod).</summary>
static double ParseScalar(std::istringstream& iss) {
    std::string token;
    iss >> token;
    return std::stod(token);
}

/// <summary>Reads a Vec3 by key; zero vector when the key is absent.</summary>
static Vec3 ParseVec3(const std::map<std::string, std::string>& kv, const std::string& key) {
    Vec3 v{};
    auto it = kv.find(key);
    if (it == kv.end()) return v;
    std::istringstream iss(it->second);
    v[0] = ParseScalar(iss);
    v[1] = ParseScalar(iss);
    v[2] = ParseScalar(iss);
    return v;
}

/// <summary>Reads a Vec2 by key; zero vector when the key is absent.</summary>
static Vec2 ParseVec2(const std::map<std::string, std::string>& kv, const std::string& key) {
    Vec2 v{};
    auto it = kv.find(key);
    if (it == kv.end()) return v;
    std::istringstream iss(it->second);
    v[0] = ParseScalar(iss);
    v[1] = ParseScalar(iss);
    return v;
}

/// <summary>Reads a Mat4 by key; zero matrix when the key is absent.</summary>
static Mat4 ParseMat4(const std::map<std::string, std::string>& kv, const std::string& key) {
    Mat4 m{};
    auto it = kv.find(key);
    if (it == kv.end()) return m;
    std::istringstream iss(it->second);
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            m(i, j) = ParseScalar(iss);
        }
    }
    return m;
}

/// <summary>Reads a QuadricSurface under the given key prefix.</summary>
static void ParseSurface(const std::map<std::string, std::string>& kv, const std::string& prefix, QuadricSurface& s) {
    s.type = StringToSurfaceType(ParseString(kv, prefix + ".type", "Plane"));
    s.radius = ParseDouble(kv, prefix + ".radius");
    s.cone_half_angle = ParseDouble(kv, prefix + ".cone_half_angle");
    s.matrix = ParseMat4(kv, prefix + ".matrix");
    s.frame.origin = ParseVec3(kv, prefix + ".frame.origin");
    s.frame.axis_x = ParseVec3(kv, prefix + ".frame.axis_x");
    s.frame.axis_y = ParseVec3(kv, prefix + ".frame.axis_y");
    s.frame.axis_z = ParseVec3(kv, prefix + ".frame.axis_z");
}

/// <summary>Reads a UVDomain under the given key prefix.</summary>
static void ParseUvDomain(const std::map<std::string, std::string>& kv, const std::string& prefix, UVDomain& uv) {
    uv.u_range = ParseVec2(kv, prefix + ".u_range");
    uv.v_range = ParseVec2(kv, prefix + ".v_range");
    uv.u_periodic = ParseBool(kv, prefix + ".u_periodic");
    uv.v_periodic = ParseBool(kv, prefix + ".v_periodic");
}

/// <summary>
/// Reads the SolverConfig fields.
/// Absent keys keep the corresponding SolverConfig member defaults.
/// </summary>
static void ParseConfig(const std::map<std::string, std::string>& kv, SolverConfig& c) {
    c.absolute_tolerance = ParseDouble(kv, "config.absolute_tolerance", 0.0);
    c.relative_tolerance = ParseDouble(kv, "config.relative_tolerance", 1e-8);
    c.angular_tolerance = ParseDouble(kv, "config.angular_tolerance", 1e-6);
    c.interval_tolerance = ParseDouble(kv, "config.interval_tolerance", 1e-9);
    c.sample_min_count = ParseInt(kv, "config.sample_min_count", 64);
    c.sample_max_count = ParseInt(kv, "config.sample_max_count", 8192);
    c.sample_angle_tolerance = ParseDouble(kv, "config.sample_angle_tolerance", 0.08);
    c.sample_with_tangents = ParseBool(kv, "config.sample_with_tangents", true);
    c.auto_normalize = ParseBool(kv, "config.auto_normalize", true);
    c.return_raw_levin = ParseBool(kv, "config.return_raw_levin", false);
    c.trim_by_uv = ParseBool(kv, "config.trim_by_uv", true);
    c.recognize_analytic = ParseBool(kv, "config.recognize_analytic", true);
    c.reference_origin = ParseVec3(kv, "config.reference_origin");
    c.use_reference_origin = ParseBool(kv, "config.use_reference_origin", false);
    c.precision_mode = static_cast<PrecisionMode>(ParseInt(kv, "config.precision_mode", 0));
    c.tolerance_mode = static_cast<ToleranceMode>(ParseInt(kv, "config.tolerance_mode", 0));
}

/// <summary>Parses an ErrorCode from its serialization name; unknown names map to InternalError.</summary>
static ErrorCode StringToErrorCode(const std::string& s) {
    if (s == "Success")            return ErrorCode::Success;
    if (s == "InvalidInput")       return ErrorCode::InvalidInput;
    if (s == "NoIntersection")     return ErrorCode::NoIntersection;
    if (s == "SurfacesCoincident") return ErrorCode::SurfacesCoincident;
    if (s == "IllConditioned")     return ErrorCode::IllConditioned;
    if (s == "ToleranceNotMet")    return ErrorCode::ToleranceNotMet;
    if (s == "UnsupportedInput")   return ErrorCode::UnsupportedInput;
    if (s == "UvTrimmingFailed")   return ErrorCode::UvTrimmingFailed;
    if (s == "SamplingFailed")     return ErrorCode::SamplingFailed;
    if (s == "NotImplemented")     return ErrorCode::NotImplemented;
    if (s == "InternalError")      return ErrorCode::InternalError;
    return ErrorCode::InternalError;
}

/// <summary>Parses a CurveOrientation from its serialization name; unknown names map to Reversed.</summary>
static CurveOrientation StringToOrientation(const std::string& s) {
    return s == "Forward" ? CurveOrientation::Forward : CurveOrientation::Reversed;
}

/// <summary>Reads a double array: the ".count" key and one space-separated value line.</summary>
static void ParseDoubleArray(const std::map<std::string, std::string>& kv,
                               const std::string& key,
                               std::vector<double>& out) {
    const size_t count = static_cast<size_t>(ParseInt(kv, key + ".count", 0));
    out.assign(count, 0.0);
    auto it = kv.find(key);
    if (it == kv.end()) return;
    std::istringstream iss(it->second);
    for (size_t i = 0; i < count; ++i) {
        out[i] = ParseScalar(iss);
    }
}

/// <summary>Reads the CurveGeometry variant selected by the ".geometry_type" key; unknown types leave out unchanged.</summary>
static void ParseGeometry(
    const std::map<std::string, std::string>& kv,
    const std::string& prefix,
    CurveGeometry& out) {
    const std::string type = ParseString(kv, prefix + ".geometry_type");

    if (type == "LineData") {
        LineData v;
        v.origin = ParseVec3(kv, prefix + ".line.origin");
        v.direction = ParseVec3(kv, prefix + ".line.direction");
        out = v;
    }
    else if (type == "CircleData") {
        CircleData v;
        v.center = ParseVec3(kv, prefix + ".circle.center");
        v.normal = ParseVec3(kv, prefix + ".circle.normal");
        v.axis_x = ParseVec3(kv, prefix + ".circle.axis_x");
        v.radius = ParseDouble(kv, prefix + ".circle.radius");
        out = v;
    }
    else if (type == "EllipseData") {
        EllipseData v;
        v.center = ParseVec3(kv, prefix + ".ellipse.center");
        v.axis_x = ParseVec3(kv, prefix + ".ellipse.axis_x");
        v.axis_y = ParseVec3(kv, prefix + ".ellipse.axis_y");
        v.radius_x = ParseDouble(kv, prefix + ".ellipse.radius_x");
        v.radius_y = ParseDouble(kv, prefix + ".ellipse.radius_y");
        out = v;
    }
    else if (type == "ParabolaData") {
        ParabolaData v;
        v.origin = ParseVec3(kv, prefix + ".parabola.origin");
        v.axis_x = ParseVec3(kv, prefix + ".parabola.axis_x");
        v.axis_y = ParseVec3(kv, prefix + ".parabola.axis_y");
        v.a = ParseDouble(kv, prefix + ".parabola.a");
        out = v;
    }
    else if (type == "HyperbolaData") {
        HyperbolaData v;
        v.center = ParseVec3(kv, prefix + ".hyperbola.center");
        v.axis_x = ParseVec3(kv, prefix + ".hyperbola.axis_x");
        v.axis_y = ParseVec3(kv, prefix + ".hyperbola.axis_y");
        v.a = ParseDouble(kv, prefix + ".hyperbola.a");
        v.b = ParseDouble(kv, prefix + ".hyperbola.b");
        v.branch = ParseDouble(kv, prefix + ".hyperbola.branch");
        out = v;
    }
    else if (type == "SampledCurveData") {
        SampledCurveData v;
        v.is_periodic = ParseBool(kv, prefix + ".sampled.is_periodic");
        const size_t np = static_cast<size_t>(
            ParseInt(kv, prefix + ".sampled.points.count", 0));
        const size_t nu = static_cast<size_t>(
            ParseInt(kv, prefix + ".sampled.parameters.count", 0));
        const size_t nt = static_cast<size_t>(
            ParseInt(kv, prefix + ".sampled.tangents.count", 0));
        v.points.resize(np);
        v.parameters.resize(nu);
        v.tangents.resize(nt);
        for (size_t i = 0; i < np; ++i) {
            v.points[i] = ParseVec3(
                kv, prefix + ".sampled.points[" + std::to_string(i) + "]");
        }
        for (size_t i = 0; i < nu; ++i) {
            v.parameters[i] = ParseDouble(
                kv, prefix + ".sampled.parameters[" + std::to_string(i) + "]");
        }
        for (size_t i = 0; i < nt; ++i) {
            v.tangents[i] = ParseVec3(
                kv, prefix + ".sampled.tangents[" + std::to_string(i) + "]");
        }
        out = std::move(v);
    }
    else if (type == "RawLevinCurve") {
        RawLevinCurve v;
        v.C1 = ParseMat4(kv, prefix + ".raw.C1");
        v.C2 = ParseMat4(kv, prefix + ".raw.C2");
        ParseDoubleArray(kv, prefix + ".raw.discriminant_poly",
                           v.discriminant_poly);
        v.domain = ParseVec2(kv, prefix + ".raw.domain");
        v.is_positive_branch = ParseBool(kv, prefix + ".raw.is_positive_branch");
        out = std::move(v);
    }
}

/// <summary>Reads one TrimmedCurve under the given "curve_<index>" prefix.</summary>
static void ParseCurve(
    const std::map<std::string, std::string>& kv,
    const std::string& prefix,
    TrimmedCurve& c) {
    c.ParameterDomain = ParseVec2(kv, prefix + ".parameter_domain");
    c.orientation = StringToOrientation(
        ParseString(kv, prefix + ".orientation", "Forward"));
    c.is_periodic = ParseBool(kv, prefix + ".is_periodic");
    ParseGeometry(kv, prefix, c.geometry);
    if (ParseBool(kv, prefix + ".has_alternative")) {
        CurveGeometry alt;
        ParseGeometry(kv, prefix + ".alternative", alt);
        c.alternative = std::move(alt);
    }
    else {
        c.alternative.reset();
    }
}

/// <summary>Fills an IntersectionOutput from the key-value map.</summary>
static void ParseOutputBody(
    const std::map<std::string, std::string>& kv,
    IntersectionOutput& out) {
    out.status = StringToErrorCode(ParseString(kv, "result.status", "InternalError"));
    out.characteristic_length = ParseDouble(kv, "result.characteristic_length", 1.0);
    out.is_overlapped = ParseBool(kv, "result.is_overlapped");
    out.requested_tolerance = ParseDouble(kv, "result.requested_tolerance");
    out.achieved_error = ParseDouble(kv, "result.achieved_error");
    out.precision_used = static_cast<PrecisionMode>(
        ParseInt(kv, "result.precision_used", 1));
    out.scale_ratio = ParseDouble(kv, "result.scale_ratio", 1.0);
    out.condition = ParseDouble(kv, "result.condition", 1.0);
    out.local_reduction_used = ParseBool(kv, "result.local_reduction_used");

    const size_t nsp = static_cast<size_t>(
        ParseInt(kv, "result.singular_points.count", 0));
    out.singular_points.resize(nsp);
    for (size_t i = 0; i < nsp; ++i) {
        out.singular_points[i] = ParseVec3(
            kv, "result.singular_points[" + std::to_string(i) + "]");
    }

    const size_t nc = static_cast<size_t>(
        ParseInt(kv, "result.curves.count", 0));
    out.curves.resize(nc);
    for (size_t i = 0; i < nc; ++i) {
        ParseCurve(kv, "curve_" + std::to_string(i), out.curves[i]);
    }
}

} // namespace (anonymous)

bool DeserializeInput(
    std::istream& is,
    IntersectionInput& input,
    SolverConfig& config) {
    
    auto kv = ParseKeyValue(is);
    if (kv.empty()) return false;

    // The version marker is not checked: unknown keys are ignored, which makes older files readable.

    ParseSurface(kv, "surface1", input.surface1);
    ParseSurface(kv, "surface2", input.surface2);
    ParseUvDomain(kv, "uv1", input.uv1);
    ParseUvDomain(kv, "uv2", input.uv2);
    ParseConfig(kv, config);
    
    return true;
}

bool DeserializeInputFromFile(
    const std::string& path,
    IntersectionInput& input,
    SolverConfig& config) {
    
    std::ifstream ifs(path);
    if (!ifs.is_open()) return false;
    return DeserializeInput(ifs, input, config);
}

bool DeserializeOutput(
    std::istream& is,
    IntersectionOutput& output) {
    
    auto kv = ParseKeyValue(is);
    if (kv.find("result.status") == kv.end()) return false;
    
    ParseOutputBody(kv, output);
    return true;
}

bool DeserializeSession(
    std::istream& is,
    IntersectionInput* input,
    SolverConfig* config,
    IntersectionOutput* output) {
    
    auto kv = ParseKeyValue(is);
    if (kv.empty()) return false;
    
    if (input != nullptr) {
        ParseSurface(kv, "surface1", input->surface1);
        ParseSurface(kv, "surface2", input->surface2);
        ParseUvDomain(kv, "uv1", input->uv1);
        ParseUvDomain(kv, "uv2", input->uv2);
    }
    if (config != nullptr) {
        ParseConfig(kv, *config);
    }
    if (output != nullptr && kv.find("result.status") != kv.end()) {
        ParseOutputBody(kv, *output);
    }
    return true;
}

bool DeserializeSessionFromFile(
    const std::string& path,
    IntersectionInput* input,
    SolverConfig* config,
    IntersectionOutput* output) {
    
    std::ifstream ifs(path);
    if (!ifs.is_open()) return false;
    return DeserializeSession(ifs, input, config, output);
}

} // namespace levins_lib