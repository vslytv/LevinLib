#pragma once
// =============================================================================
// levins_lib — standalone library for quadric surface intersection
// Module: output intersection curve structures
// =============================================================================
#include "levin_types.h"
#include <vector>
#include <variant>
#include <optional>
#include <cstddef>

namespace levins_lib {

    /// <summary>Traversal direction of the curve relative to its canonical parametrization.</summary>
    enum class CurveOrientation {
        Forward,    ///< Forward direction (parameter increases)
        Reversed    ///< Reversed direction
    };

    // =============================================================================
    // Analytic curves
    // =============================================================================

    /// <summary>Line. Parametrization: P(t) = origin + t * direction.</summary>
    struct LineData {
        Vec3 origin{};      ///< A point on the line
        Vec3 direction{};   ///< Unit direction vector
    };

    /// <summary>
    /// Circle.
    /// Parametrization: P(t) = center + radius * (cos(t)*axis_x + sin(t)*axis_y).
    /// </summary>
    struct CircleData {
        Vec3 center{};          ///< Center
        Vec3 normal{};          ///< Plane normal (unit)
        Vec3 axis_x{};          ///< Reference axis for the angle origin (unit)
        double radius = 0.0;    ///< Radius
    };

    /// <summary>
    /// Ellipse.
    /// Parametrization: P(t) = center + radius_x*cos(t)*axis_x + radius_y*sin(t)*axis_y.
    /// </summary>
    struct EllipseData {
        Vec3 center{};          ///< Center
        Vec3 axis_x{};          ///< Direction of the first semi-axis (unit)
        Vec3 axis_y{};          ///< Direction of the second semi-axis (unit)
        double radius_x = 0.0;  ///< First semi-axis length
        double radius_y = 0.0;  ///< Second semi-axis length
    };

    /// <summary>
    /// Parabola. Parametrization: P(t) = origin + t*axis_x + a*t^2*axis_y.
    /// Vertex at origin; axis_y is the symmetry axis, axis_x is the
    /// parameter direction.
    /// </summary>
    struct ParabolaData {
        Vec3 origin{};          ///< Vertex
        Vec3 axis_x{};          ///< Parameter direction (unit)
        Vec3 axis_y{};          ///< Symmetry axis (unit)
        double a = 0.0;         ///< Parabola parameter
    };

    /// <summary>
    /// Hyperbola (single branch).
    /// Parametrization: P(t) = center + branch*a*cosh(t)*axis_x
    /// + b*sinh(t)*axis_y. The ray branch*axis_x selects which of the two
    /// branches of the conic the record describes; the effective ray is
    /// the product branch*axis_x. The recognizer canonicalizes records
    /// with branch = +1.0 and axis_x oriented toward the data. The two
    /// branches are returned as two separate records.
    /// </summary>
    struct HyperbolaData {
        Vec3 center{};          ///< Center (intersection of the asymptotes)
        Vec3 axis_x{};          ///< Transverse axis (unit)
        Vec3 axis_y{};          ///< Conjugate axis (unit)
        double a = 0.0;         ///< Transverse semi-axis
        double b = 0.0;         ///< Conjugate semi-axis
        double branch = 1.0;    ///< Branch selector; the recognizer emits +1.0
    };

    // =============================================================================
    // Sampled curve (NURBS replacement)
    // =============================================================================

    /// <summary>
    /// Discrete representation of a Levin curve: an array of sample points.
    ///
    /// The library does NOT build a spline. Points, parameters, and tangents
    /// are returned; the consuming core assembles the final NURBS/Bezier.
    ///
    /// Invariants:
    ///   - parameters.size() == points.size()
    ///   - tangents.size() == points.size() (when tangents are included)
    /// </summary>
    struct SampledCurveData {
        std::vector<double> parameters;   ///< Parameters t_i in ascending order
        std::vector<Vec3> points;         ///< Curve points
        std::vector<Vec3> tangents;       ///< Unit tangent vectors (may be empty)
        bool is_periodic = false;         ///< Whether the curve is closed over the parameter

        /// <summary>Checks the structural invariants and parameter monotonicity.</summary>
        /// <returns>true if the data is consistent</returns>
        bool IsValid() const {
            if (points.size() != parameters.size()) return false;
            if (points.size() < 2) return false;
            if (!tangents.empty() && tangents.size() != points.size()) return false;
            for (std::size_t i = 1; i < parameters.size(); ++i) {
                if (parameters[i] < parameters[i - 1]) return false;
            }
            return true;
        }

        /// <summary>Returns the number of sample points.</summary>
        /// <returns>Number of points</returns>
        std::size_t PointCount() const { return points.size(); }

        /// <summary>Returns the parameter domain [first, last].</summary>
        /// <returns>Pair (t_min, t_max)</returns>
        Vec2 ParameterDomain() const {
            if (parameters.empty()) return { 0.0, 0.0 };
            return { parameters.front(), parameters.back() };
        }
    };

    // =============================================================================
    // Raw Levin curve data
    // =============================================================================

    /// <summary>
    /// Exact representation of a Levin curve in homogeneous coordinates.
    /// Y(t) = C1 * p(t) + sign * sqrt(D(t)) * C2 * p(t), where p(t) = (1, t, t^2, t^3)^T.
    /// Physical coordinates follow from division by the w component.
    /// </summary>
    struct RawLevinCurve {
        Mat4 C1{};                              ///< Matrix of the base part
        Mat4 C2{};                              ///< Matrix multiplying the discriminant part
        std::vector<double> discriminant_poly;  ///< Coefficients of the polynomial D(t)
        Vec2 domain = { 0.0, 0.0 };             ///< Parameter domain
        bool is_positive_branch = true;         ///< Branch: true for "+", false for "-"
    };

    // =============================================================================
    // Curve geometry variant
    // =============================================================================

    /// <summary>
    /// Alternative representations of an intersection curve.
    /// Priority: analytic -> sample points -> raw Levin data.
    /// </summary>
    using CurveGeometry = std::variant<
        LineData,           ///< Analytic line
        CircleData,         ///< Analytic circle
        EllipseData,        ///< Analytic ellipse
        ParabolaData,       ///< Analytic parabola
        HyperbolaData,      ///< Analytic hyperbola (single branch)
        SampledCurveData,   ///< Sample points (when no analytic form is recognized)
        RawLevinCurve       ///< Exact parametric representation
    >;

    // =============================================================================
    // Trimmed curve (final result)
    // =============================================================================

    /// <summary>
    /// Final intersection curve after trimming by the UV boxes.
    ///
    /// Population rules:
    ///   1. If the curve is recognized as analytic:
    ///      - geometry holds the analytic representation;
    ///      - alternative is not populated: the Dupont-Lazard pipeline does
    ///        not build a RawLevinCurve (the field is reserved).
    ///      - alternative NEVER holds a SampledCurveData.
    ///   2. If no analytic form is recognized:
    ///      - geometry holds a SampledCurveData;
    ///      - alternative is not populated.
    ///   3. is_periodic reflects closure AFTER the UV trim.
    /// </summary>
    struct TrimmedCurve {
        CurveGeometry geometry;                       ///< Primary representation
        std::optional<CurveGeometry> alternative;     ///< RawLevinCurve only (when return_raw_levin is set)
        Vec2 ParameterDomain{};                      ///< Parameter range after trimming
        CurveOrientation orientation = CurveOrientation::Forward; ///< Traversal direction
        bool is_periodic = false;                     ///< Closure/periodicity after trimming

        /// <summary>Checks whether an alternative representation is present.</summary>
        /// <returns>true if alternative is populated</returns>
        bool HasAlternative() const { return alternative.has_value(); }

        /// <summary>Checks whether the primary representation is analytic.</summary>
        /// <returns>true for line, circle, ellipse, parabola, hyperbola</returns>
        bool IsAnalytic() const {
            return std::holds_alternative<LineData>(geometry)
                || std::holds_alternative<CircleData>(geometry)
                || std::holds_alternative<EllipseData>(geometry)
                || std::holds_alternative<ParabolaData>(geometry)
                || std::holds_alternative<HyperbolaData>(geometry);
        }

        /// <summary>
        /// Checks whether the curve is closed.
        /// For circles/ellipses closure follows from the parameter
        /// interval length; for sampled data from the is_periodic flag.
        /// </summary>
        /// <returns>true if the curve is closed</returns>
        bool IsClosed() const {
            constexpr double kTwoPi = 6.283185307179586476925286766559;
            constexpr double kPeriodTol = 1e-6;
            if (std::holds_alternative<CircleData>(geometry) ||
                std::holds_alternative<EllipseData>(geometry)) {
                const double span = ParameterDomain[1] - ParameterDomain[0];
                return span >= kTwoPi - kPeriodTol;
            }
            return is_periodic;
        }
    };

    // =============================================================================
    // Error codes and final result
    // =============================================================================

    /// <summary>Result codes of the intersection algorithm.</summary>
    enum class ErrorCode {
        Success,                ///< Intersection found; see the caller-action note per status below
        InvalidInput,           ///< Config failed IsValid() or a surface frame/matrix is invalid; fix the input
        NoIntersection,         ///< Nothing intersects inside both UV boxes; tighten boxes or accept the empty result
        SurfacesCoincident,     ///< The quadric forms are proportional; check is_overlapped, no curves are produced
        IllConditioned,         ///< Reserved: not produced by the current pipeline
        ToleranceNotMet,        ///< Strict mode and achieved_error exceeds requested_tolerance; retry with Relaxed or a larger tolerance
        UnsupportedInput,       ///< A matrix is (near) zero or otherwise degenerate; fix the surface definition
        UvTrimmingFailed,       ///< Reserved: not produced by the current pipeline
        SamplingFailed,         ///< Reserved: not produced by the current pipeline
        NotImplemented,         ///< Reserved: not produced by the current pipeline
        InternalError           ///< Reserved: initial value of a default-constructed output
    };

    /// <summary>Final result of intersecting two quadrics.</summary>
    struct IntersectionOutput {
        ErrorCode status = ErrorCode::InternalError;  ///< Result code
        std::vector<TrimmedCurve> curves;             ///< Found curves; empty on errors
        /// <summary>Isolated intersection points: tangency contacts, cone
        /// apexes lying on the other surface, and vertices of degenerate
        /// pencil members. Non-empty also drives CheckIntersection to true.</summary>
        std::vector<Vec3> singular_points;
        /// <summary>Reference length of the scene: the smaller of the two
        /// surface UV-box diagonals. Tolerances and residuals scale with it.</summary>
        double characteristic_length = 1.0;
        bool is_overlapped = false;                   ///< true only together with SurfacesCoincident
        /// <summary>The tolerance actually requested: absolute_tolerance
        /// when positive, otherwise relative_tolerance * characteristic_length.</summary>
        double requested_tolerance = 0.0;
        /// <summary>Accuracy estimate: the maximum first-order distance
        /// |f|/|grad f| from sample points to either quadric, in world
        /// units. Compare against requested_tolerance.</summary>
        double achieved_error = 0.0;
        /// <summary>Arithmetic actually used: Double, or DoubleDouble for
        /// Auto, LongDouble, and DoubleDouble requests alike.</summary>
        PrecisionMode precision_used = PrecisionMode::Double;
        /// <summary>Scale disparity Lmax/Lmin of the two surface extents;
        /// 1.0 when both surfaces have the same size. Large values (1e3
        /// and above) hint at mixed-scale scenes.</summary>
        double scale_ratio = 1.0;
        /// <summary>Condition estimate of the quadric pair, currently
        /// scale_ratio squared. Large values mean the pencil determinant
        /// is dominated by the larger surface.</summary>
        double condition = 1.0;
        /// <summary>Reserved; the pipeline never sets it to true today.</summary>
        bool local_reduction_used = false;
    };

} // namespace levins_lib