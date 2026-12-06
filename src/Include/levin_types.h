#pragma once

// =============================================================================
// levins_lib — standalone library for quadric surface intersection
// Module: math primitives and precision settings
// Standard: C++17. Public headers do not depend on Eigen.
// =============================================================================

#include <array>
#include <vector>
#include <cmath>
#include <limits>

namespace levins_lib {

// =============================================================================
// Mathematical primitives
// =============================================================================

/// <summary>Two-dimensional vector. Used for UV coordinates.</summary>
using Vec2 = std::array<double, 2>;

/// <summary>Three-dimensional vector. Points and directions in space.</summary>
using Vec3 = std::array<double, 3>;

/// <summary>Four-dimensional vector (homogeneous coordinates).</summary>
using Vec4 = std::array<double, 4>;

/// <summary>
/// 4x4 matrix with row-major storage.
/// Element m(i, j) resides at data[i * 4 + j].
/// Represents quadratic forms X^T * M * X = 0.
/// </summary>
struct Mat4 {
    std::array<double, 16> data{};

    /// <summary>Returns a mutable reference to the element at (row, column).</summary>
    /// <param name="i">Row index (0..3)</param>
    /// <param name="j">Column index (0..3)</param>
    /// <returns>Reference to the element</returns>
    double& operator()(int i, int j) { return data[i * 4 + j]; }

    /// <summary>Returns the element at (row, column) for read-only access.</summary>
    /// <param name="i">Row index (0..3)</param>
    /// <param name="j">Column index (0..3)</param>
    /// <returns>Const reference to the element</returns>
    const double& operator()(int i, int j) const { return data[i * 4 + j]; }

    /// <summary>Creates the identity matrix.</summary>
    /// <returns>Matrix with ones on the diagonal</returns>
    static Mat4 identity() {
        Mat4 m{};
        for (int i = 0; i < 4; ++i) m(i, i) = 1.0;
        return m;
    }

    /// <summary>Creates the zero matrix.</summary>
    /// <returns>Matrix with all elements set to zero</returns>
    static Mat4 zero() { return Mat4{}; }

    /// <summary>Compares two matrices element-wise within a tolerance.</summary>
    /// <param name="other">Matrix to compare against</param>
    /// <param name="tolerance">Per-element absolute tolerance</param>
    /// <returns>true if no element pair differs by more than tolerance</returns>
    bool is_equal(const Mat4& other, double tolerance) const {
        for (int i = 0; i < 16; ++i) {
            if (std::abs(data[i] - other.data[i]) > tolerance) return false;
        }
        return true;
    }
};

// =============================================================================
// Precision and mode settings
// =============================================================================

/// <summary>Selects the internal arithmetic of the solver.</summary>
enum class PrecisionMode {
    Auto,          ///< Same as DoubleDouble today; kept as a stable name for "let the library decide"
    Double,        ///< double only: companion-matrix roots with double polishing (fastest, least robust)
    LongDouble,    ///< Currently selects the same double-double path as DoubleDouble
    DoubleDouble   ///< double-double arithmetic on critical operations (root finding, polishing)
};

/// <summary>Behavior when the requested accuracy is not reached.</summary>
enum class ToleranceMode {
    Strict,   ///< Return ToleranceNotMet when the accuracy is not reached
    Relaxed   ///< Return the best result with Success and report the miss via achieved_error
};

/// <summary>
/// Solver settings. absolute_tolerance bounds the maximum distance from
/// the computed curve to the true intersection curve, in world units.
/// relative_tolerance is kept for auxiliary checks.
/// </summary>
struct SolverConfig {
    // --- Tolerances ---
    /// <summary>Absolute geometric accuracy in world units: upper bound on the
    /// distance from returned points to the true curve. 0 derives the value
    /// as relative_tolerance * characteristic scene length. Used verbatim in
    /// Strict mode; Relaxed widens the working tolerance to the machine floor.
    /// Recommended: 1e-7 * scene scale for CAD work; 1e-9 for tight fits.</summary>
    double absolute_tolerance = 0.0;
    /// <summary>Relative linear accuracy, auxiliary. With absolute_tolerance
    /// = 0 it scales the tolerance: tol = relative_tolerance * l_ref, where
    /// l_ref is the smaller surface extent. Must be positive.</summary>
    double relative_tolerance = 1e-8;
    /// <summary>Angular accuracy in radians for frame and direction checks.
    /// Must be positive.</summary>
    double angular_tolerance  = 1e-6;
    /// <summary>Parameter-interval tolerance for split and glue decisions on
    /// curve parameters. Must be positive.</summary>
    double interval_tolerance = 1e-9;

    // --- Local coordinate system ---
    /// <summary>Reference origin used as the normalization center when
    /// use_reference_origin is true. Set it near the region of interest when
    /// the scene sits far from the world origin (about 1e6 and beyond) to
    /// keep conditioning independent of the absolute position.</summary>
    Vec3 reference_origin{};
    /// <summary>Enables normalization around reference_origin instead of the
    /// automatic center derived from the UV boxes.</summary>
    bool use_reference_origin = false;

    // --- Curve sampling ---
    /// <summary>Minimum number of points per sampled curve; the public
    /// SampleLevinCurve returns exactly this count. At least 2.</summary>
    int sample_min_count = 64;
    /// <summary>Growth guard: hard cap on the number of points of any
    /// returned curve, enforced after piece merging. Must not be smaller
    /// than sample_min_count.</summary>
    int sample_max_count = 8192;
    /// <summary>Angular step limit (radians) of the adaptive sampler: the
    /// turn between consecutive samples stays below it. Smaller values
    /// densify curvature and cost more points.</summary>
    double sample_angle_tolerance = 0.08;
    /// <summary>Computes unit tangents together with points. Costs extra
    /// work; needed for gluing and for NURBS assembly.</summary>
    bool sample_with_tangents = true;

    // --- Modes ---
    /// <summary>Normalizes the scene around its characteristic length and
    /// center before solving and denormalizes the result afterwards. Keep
    /// it on for mixed scales; turning it off on badly scaled scenes leads
    /// to accuracy loss or spurious NoIntersection.</summary>
    bool auto_normalize     = true;
    /// <summary>Additionally returns the raw Levin representation in
    /// TrimmedCurve::alternative when one is available. Reserved for
    /// debugging; the pipeline does not fill alternatives today.</summary>
    bool return_raw_levin   = false;
    /// <summary>Restricts returned curves to the interior of both UV boxes
    /// and splits them at the box borders. Turning it off returns complete
    /// untrimmed curves.</summary>
    bool trim_by_uv         = true;
    /// <summary>Fits analytic types (line, circle, ellipse, parabola,
    /// hyperbola) to sampled pieces and returns them instead of raw
    /// polylines. With false every curve is a SampledCurveData.</summary>
    bool recognize_analytic = true;
    /// <summary>Internal arithmetic; see PrecisionMode.</summary>
    PrecisionMode precision_mode = PrecisionMode::Auto;
    /// <summary>Behavior when accuracy is not reached; see ToleranceMode.</summary>
    ToleranceMode tolerance_mode = ToleranceMode::Strict;

    /// <summary>Checks the settings for consistency.</summary>
    /// <returns>true if all values lie within valid ranges</returns>
    bool IsValid() const {
        if (!(absolute_tolerance >= 0.0)) return false;
        if (!(relative_tolerance > 0.0)) return false;
        if (!(angular_tolerance > 0.0)) return false;
        if (!(interval_tolerance > 0.0)) return false;
        if (sample_min_count < 2) return false;
        if (sample_max_count < sample_min_count) return false;
        if (!(sample_angle_tolerance > 0.0)) return false;
        return true;
    }
};

} // namespace levins_lib

