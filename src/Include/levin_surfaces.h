#pragma once

// =============================================================================
// levins_lib - standalone library for quadric surface intersection
// Module: input surface structures
// =============================================================================


#include "levin_types.h"
#include <cmath>
#include <limits>

namespace levins_lib {

// =============================================================================
// Surface type
// =============================================================================

/// <summary>
/// Type of a quadric surface.
/// The mathematical core (the pencil of quadrics) only needs the 4x4 matrix,
/// but the type tag is critical for:
///   1. Inverse parameterization (x, y, z) -> (u, v) during UV-box trimming.
///   2. Determining curve periodicity.
///   3. Recognition of analytic curves.
/// </summary>
enum class SurfaceType {
    Plane,      ///< Plane: z = 0 in the local frame
    Sphere,     ///< Sphere: center at frame.origin, radius in the radius field
    Cylinder,   ///< Cylinder: axis along frame.axis_z, radius in the radius field
    Cone        ///< Cone: apex at frame.origin, axis along frame.axis_z
};

// =============================================================================
// Local coordinate frame
// =============================================================================

/// <summary>
/// Right-handed local coordinate frame of a surface.
/// Defines the affine transform "local -> world".
/// Also used for the fast analytic mapping (x, y, z) -> (u, v).
/// </summary>
struct LocalFrame {
    Vec3 origin{};   ///< Origin
    Vec3 axis_x{};   ///< X axis (unit vector)
    Vec3 axis_y{};   ///< Y axis (unit vector)
    Vec3 axis_z{};   ///< Z axis: plane normal / cylinder, cone or sphere axis

    /// <summary>Creates the identity (world) frame.</summary>
    /// <returns>Frame with the origin at zero and unit axes</returns>
    static LocalFrame identity() {
        LocalFrame f{};
        f.origin = { 0.0, 0.0, 0.0 };
        f.axis_x = { 1.0, 0.0, 0.0 };
        f.axis_y = { 0.0, 1.0, 0.0 };
        f.axis_z = { 0.0, 0.0, 1.0 };
        return f;
    }

    /// <summary>Checks that the frame is right-handed.</summary>
    /// <param name="tolerance">Tolerance for the deviation of dot(cross(x, y), z) from 1</param>
    /// <returns>true if the frame is right-handed and orthonormal within the tolerance</returns>
    bool is_right_handed(double tolerance) const {
        const double cx = axis_x[1] * axis_y[2] - axis_x[2] * axis_y[1];
        const double cy = axis_x[2] * axis_y[0] - axis_x[0] * axis_y[2];
        const double cz = axis_x[0] * axis_y[1] - axis_x[1] * axis_y[0];
        const double d = cx * axis_z[0] + cy * axis_z[1] + cz * axis_z[2];
        return d > 1.0 - tolerance;
    }

    /// <summary>Checks that the axes have unit length and are mutually orthogonal.</summary>
    /// <param name="tolerance">Tolerance for norm and orthogonality deviations</param>
    /// <returns>true if all axes are unit and pairwise orthogonal</returns>
    bool is_orthonormal(double tolerance) const {
        auto dot = [](const Vec3& a, const Vec3& b) {
            return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
        };
        auto norm = [&](const Vec3& a) { return std::sqrt(dot(a, a)); };
        if (std::abs(norm(axis_x) - 1.0) > tolerance) return false;
        if (std::abs(norm(axis_y) - 1.0) > tolerance) return false;
        if (std::abs(norm(axis_z) - 1.0) > tolerance) return false;
        if (std::abs(dot(axis_x, axis_y)) > tolerance) return false;
        if (std::abs(dot(axis_y, axis_z)) > tolerance) return false;
        if (std::abs(dot(axis_x, axis_z)) > tolerance) return false;
        return true;
    }
};

// =============================================================================
// Input surface (algebraic form)
// =============================================================================

/// <summary>
/// Quadric surface for the Levin method.
///
/// COORDINATE CONVENTION (Variant A, as in the original implementation):
///   - `matrix` defines the quadric in the surface LOCAL frame:
///     X_local^T * matrix * X_local = 0.
///   - `frame` defines the "local -> world" transform.
///   - The library performs the conjugation itself and works in world
///     coordinates.
///   - Output curves are returned in WORLD coordinates.
///
/// The `type` tag and the parameters (`radius`, `cone_half_angle`) are needed
/// for post-processing: UV-box trimming and curve recognition.
/// </summary>
struct QuadricSurface {
    Mat4 matrix{};                            ///< Quadric matrix in LOCAL coordinates
    SurfaceType type = SurfaceType::Plane;    ///< Surface type tag
    LocalFrame frame;                         ///< Local frame (local -> world)
    double radius = 0.0;                      ///< Radius (sphere/cylinder/cone)
    double cone_half_angle = 0.0;             ///< Cone half-angle (radians), for Cone

    /// <summary>Checks that the matrix is symmetric (required for a quadric).</summary>
    /// <param name="tolerance">Tolerance for element deviations</param>
    /// <returns>true if the matrix is symmetric</returns>
    bool is_symmetric(double tolerance) const {
        double scale = 1.0;
        for (int i = 0; i < 16; ++i) scale = std::max(scale, std::abs(matrix.data[i]));
        for (int i = 0; i < 4; ++i) {
            for (int j = i + 1; j < 4; ++j) {
                if (std::abs(matrix(i, j) - matrix(j, i)) > tolerance * scale) {
                    return false;
                }
            }
        }
        return true;
    }

    /// <summary>
    /// Validates the surface: matrix symmetry, frame and parameter correctness.
    /// </summary>
    /// <param name="tolerance">Linear/angular tolerance</param>
    /// <returns>true if the surface is valid</returns>
    bool IsValid(double tolerance) const {
        for (int i = 0; i < 16; ++i) {
            if (!std::isfinite(matrix.data[i])) return false;
        }
        for (int i = 0; i < 3; ++i) {
            if (!std::isfinite(frame.origin[i]) ||
                !std::isfinite(frame.axis_x[i]) ||
                !std::isfinite(frame.axis_y[i]) ||
                !std::isfinite(frame.axis_z[i])) return false;
        }
        if (!is_symmetric(tolerance)) return false;
        if (!frame.is_orthonormal(tolerance)) return false;
        if (!std::isfinite(radius) || !std::isfinite(cone_half_angle)) return false;
        switch (type) {
            case SurfaceType::Sphere:
            case SurfaceType::Cylinder:
                return radius > 0.0;
            case SurfaceType::Cone:
                return radius >= 0.0
                    && cone_half_angle > 0.0
                    && cone_half_angle < 0.5 * 3.14159265358979323846;
            case SurfaceType::Plane:
            default:
                return true;
        }
    }

    /// <summary>
    /// Returns the characteristic size of the surface for scale normalization.
    /// </summary>
    /// <returns>Radius for a sphere/cylinder/cone; 0.0 for a plane</returns>
    double CharacteristicSize() const {
        switch (type) {
            case SurfaceType::Sphere:
            case SurfaceType::Cylinder:
            case SurfaceType::Cone:
                return std::abs(radius);
            case SurfaceType::Plane:
            default:
                return 0.0;
        }
    }
};

// =============================================================================
// UV domain (for curve trimming)
// =============================================================================

/// <summary>
/// Domain of valid UV coordinates with periodicity information.
/// The library trims intersection curves against these boxes: a point is
/// kept only if its (u, v) falls inside the domains of BOTH surfaces.
/// </summary>
struct UVDomain {
    Vec2 u_range = { 0.0, 0.0 };   ///< [u_min, u_max] range
    Vec2 v_range = { 0.0, 0.0 };   ///< [v_min, v_max] range
    bool u_periodic = false;        ///< U periodicity flag (cylinder/cone angle)
    bool v_periodic = false;        ///< V periodicity flag

    /// <summary>Creates the full (unbounded) domain.</summary>
    /// <returns>Domain with large finite bounds and no periodicity</returns>
    static UVDomain full() {
        UVDomain d;
        const double big = 1.0e9;
        d.u_range = { -big, big };
        d.v_range = { -big, big };
        d.u_periodic = false;
        d.v_periodic = false;
        return d;
    }

    /// <summary>
    /// Wraps a coordinate into the periodic range (if the axis is periodic).
    /// </summary>
    /// <param name="val">Input coordinate</param>
    /// <param name="range">[min, max] range</param>
    /// <param name="periodic">Axis periodicity flag</param>
    /// <returns>Coordinate reduced to the range</returns>
    static double wrap(double val, const Vec2& range, bool periodic) {
        if (!periodic) return val;
        constexpr double kTwoPi = 6.283185307179586476925286766559;
        const double span = kTwoPi;
        double r = std::fmod(val - range[0], span);
        if (r < 0.0) r += span;
        return range[0] + r;
    }

    /// <summary>
    /// Checks whether the point (u, v) belongs to the domain, taking
    /// periodicity into account.
    /// </summary>
    /// <param name="u">U coordinate</param>
    /// <param name="v">V coordinate</param>
    /// <param name="tolerance">Boundary tolerance</param>
    /// <returns>true if the point is inside the domain</returns>
    bool contains(double u, double v, double tolerance) const {
        return contains(u, v, tolerance, tolerance);
    }

    /// <summary>
    /// Checks membership with separate tolerances along u and v.
    /// For a periodic axis whose interval is shorter than 2*pi, points near
    /// the seam are Accepted as well: an azimuth slightly below u_range[0]
    /// wraps to the end of the 2*pi window and must not be rejected.
    /// </summary>
    /// <param name="u">U coordinate</param>
    /// <param name="v">V coordinate</param>
    /// <param name="u_tolerance">Boundary tolerance along u</param>
    /// <param name="v_tolerance">Boundary tolerance along v</param>
    /// <returns>true if the point is inside the domain</returns>
    bool contains(double u, double v, double u_tolerance, double v_tolerance) const {
        const double uw = wrap(u, u_range, u_periodic);
        const double vw = wrap(v, v_range, v_periodic);
        bool u_ok = (uw >= u_range[0] - u_tolerance) && (uw <= u_range[1] + u_tolerance);
        bool v_ok = (vw >= v_range[0] - v_tolerance) && (vw <= v_range[1] + v_tolerance);
        constexpr double kTwoPiLocal = 6.283185307179586476925286766559;
        if (u_periodic && !u_ok) {
            double r = std::fmod(u - u_range[0], kTwoPiLocal);
            if (r < 0.0) r += kTwoPiLocal;
            const double span = u_range[1] - u_range[0];
            u_ok = (r <= span + u_tolerance) || (r >= kTwoPiLocal - u_tolerance);
        }
        if (v_periodic && !v_ok) {
            double r = std::fmod(v - v_range[0], kTwoPiLocal);
            if (r < 0.0) r += kTwoPiLocal;
            const double span = v_range[1] - v_range[0];
            v_ok = (r <= span + v_tolerance) || (r >= kTwoPiLocal - v_tolerance);
        }
        return u_ok && v_ok;
    }

    /// <summary>Checks whether the domain is fully unbounded.</summary>
    /// <returns>true if both axes have infinite bounds</returns>
    bool IsUnbounded() const {
        const double inf = std::numeric_limits<double>::infinity();
        const bool u_inf = (u_range[0] == -inf) && (u_range[1] == inf);
        const bool v_inf = (v_range[0] == -inf) && (v_range[1] == inf);
        return u_inf && v_inf;
    }

    /// <summary>Checks that the domain is finite and well-formed.</summary>
    /// <returns>true if both ranges are finite and ordered</returns>
    bool IsValid() const {
        if (!std::isfinite(u_range[0]) || !std::isfinite(u_range[1])) return false;
        if (!std::isfinite(v_range[0]) || !std::isfinite(v_range[1])) return false;
        if (u_range[0] > u_range[1]) return false;
        if (v_range[0] > v_range[1]) return false;
        if (u_periodic && !(u_range[1] > u_range[0])) return false;
        if (v_periodic && !(v_range[1] > v_range[0])) return false;
        return true;
    }
};

// =============================================================================
// Complete input data
// =============================================================================

/// <summary>
/// Complete input data for the intersection of two quadrics.
///
/// IMPORTANT - the surface roles are fixed:
///   - surface1 is ALWAYS the canonical one (fixed, Q1).
///   - surface2 is ALWAYS the transformed one (movable, Q2).
///
/// If it is unclear which surface to make canonical, pass as surface1 the
/// surface with the simpler geometry
/// (plane > sphere > cylinder > cone).
/// </summary>
struct IntersectionInput {
    QuadricSurface surface1;    ///< Canonical surface (Q1)
    QuadricSurface surface2;    ///< Transformed surface (Q2)
    UVDomain uv1;               ///< UV domain of surface 1
    UVDomain uv2;               ///< UV domain of surface 2
};

} // namespace levins_lib
