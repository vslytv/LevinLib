#pragma once
// =============================================================================
// levins_lib - standalone library for quadric surface intersection
// Module: exact NURBS representation of analytic intersection curves
// =============================================================================
#include "levin_types.h"
#include "levin_curves.h"
#include <optional>
#include <vector>

namespace levins_lib {

    /// <summary>
    /// NURBS curve in rational form.
    ///
    /// The knot vector is clamped: the first degree+1 and the last degree+1
    /// knots are repeated, interior knots are non-decreasing.
    /// Invariants:
    ///   - knots.size() == control_points.size() + degree + 1;
    ///   - weights.size() == control_points.size();
    ///   - all weights are finite and positive.
    ///
    /// The parameter u is a reparameterization of the analytic parameter:
    /// within each conic segment it is a projective (Mobius) transform,
    /// and an affine one for Line and Parabola. The curve geometry is exact.
    /// </summary>
    struct NurbsCurveData {
        int degree = 0;                                ///< Degree (1 or 2)
        std::vector<Vec3> control_points;              ///< Control points
        std::vector<double> weights;                   ///< Point weights
        std::vector<double> knots;                     ///< Clamped knot vector

        /// <summary>Checks the structural invariants of the curve.</summary>
        /// <returns>true if the data is consistent</returns>
        bool IsValid() const;

        /// <summary>Returns the clamped parameter domain [knots[degree], knots[last-degree]].</summary>
        /// <returns>Pair (u_min, u_max)</returns>
        Vec2 ParameterDomain() const;
    };

    /// <summary>
    /// Builds the exact NURBS representation of an analytic curve.
    ///
    /// Conics are representable by NURBS without approximation error:
    ///   - Line:          degree 1, segment P(t0)..P(t1);
    ///   - Parabola:      degree 2, non-rational segment (unit weights);
    ///   - Circle:        degree 2, rational arcs with weight cos(h);
    ///   - Ellipse:       degree 2, rational arcs with weight cos(h);
    ///   - Hyperbola:     degree 2, rational arcs with weight cosh(h).
    /// Arcs longer than 90 degrees are split into segments; a full circle
    /// is represented by four 90-degree arcs (seam: the first control
    /// point coincides with the last one).
    /// </summary>
    /// <param name="curve">Intersection curve; its analytic geometry, domain and orientation are used</param>
    /// <returns>
    ///   NurbsCurveData, or std::nullopt if:
    ///   - the geometry is not analytic (SampledCurveData, RawLevinCurve);
    ///   - the parameter domain is empty or non-finite.
    /// </returns>
    std::optional<NurbsCurveData> CurveToNurbs(const TrimmedCurve& curve);

    /// <summary>
    /// Evaluates a point on a NURBS curve with the rational de Boor algorithm.
    /// A parameter outside the domain is clamped to the bounds.
    /// </summary>
    /// <param name="nurbs">NURBS curve (must pass IsValid)</param>
    /// <param name="u">Parameter</param>
    /// <returns>3D point, or std::nullopt if the curve is invalid or the w-component is near zero</returns>
    std::optional<Vec3> EvaluateNurbsPoint(const NurbsCurveData& nurbs, double u);

} // namespace levins_lib
