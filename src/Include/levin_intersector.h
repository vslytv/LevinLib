#pragma once
// =============================================================================
// levins_lib — standalone library for quadric surface intersection
// Module: main API (entry point) and Levin curve utilities
// =============================================================================
#include "levin_types.h"
#include "levin_surfaces.h"
#include "levin_curves.h"
#include <optional>

namespace levins_lib {

    // =============================================================================
    // CORE INTERSECTION API
    // =============================================================================

    /// <summary>
    /// Intersects two quadric surfaces using the Levin method.
    ///
    /// The function is pure and thread-safe:
    ///   - it keeps no global or internal state;
    ///   - it may be called concurrently from several threads;
    ///   - all inputs are passed through parameters;
    ///   - the result is returned through the return value.
    ///
    /// Algorithm pipeline, with stage names as used in the implementation:
    ///   normalize -> pencil roots -> members -> DL curves ->
    ///   UV split -> cleanup -> merge -> dedup -> recognize -> domain.
    ///   Validation of the inputs (matrix symmetry, surface types, config)
    ///   runs before the pipeline; the result is denormalized back to
    ///   world scale at the end.
    /// </summary>
    /// <param name="input">
    ///   Two quadrics with their UV domains.
    ///   surface1 is always the canonical quadric (Q1), surface2 is the
    ///   moving quadric (Q2).
    /// </param>
    /// <param name="config">Precision and mode settings of the solver.</param>
    /// <returns>
    ///   IntersectionOutput:
    ///     - status: result code;
    ///     - curves: trimmed intersection curves;
    ///     - singular_points: tangency points;
    ///     - characteristic_length: problem scale (for debugging);
    ///     - is_overlapped: flag set when the surfaces coincide.
    /// </returns>
    IntersectionOutput IntersectQuadrics(
        const IntersectionInput& input,
        const SolverConfig& config = SolverConfig{}
    );

    /// <summary>
    /// Thin convenience wrapper over IntersectQuadrics that reports the
    /// intersection verdict as a bool.
    ///
    /// The wrapper runs the full IntersectQuadrics pipeline internally;
    /// no stages are skipped and there is no separate fast path. The
    /// outcome is mapped as follows: non-empty curves, tangency points,
    /// or coincident surfaces set isIntersected = true with Success;
    /// an empty result sets isIntersected = false.
    /// </summary>
    /// <param name="isIntersected">
    ///   Output flag receiving the verdict. Always written by the
    ///   function: reset to false on entry, set to the verdict on exit.
    /// </param>
    /// <param name="input">Two quadrics with their UV domains.</param>
    /// <param name="config">
    ///   Solver settings, forwarded to IntersectQuadrics unchanged.
    /// </param>
    /// <returns>
    ///   Success — check completed, verdict stored in isIntersected;
    ///   InvalidInput — invalid input data or config;
    ///   NoIntersection — pipeline completed, no intersection found;
    ///   ToleranceNotMet, IllConditioned, UnsupportedInput — solver
    ///   failure statuses propagated from IntersectQuadrics
    ///   (isIntersected stays false).
    /// </returns>
    ErrorCode CheckIntersection(
        bool& isIntersected,
        const IntersectionInput& input,
        const SolverConfig& config = SolverConfig{}
    );

    // =============================================================================
    // RAW LEVIN CURVE UTILITIES
    // =============================================================================

    /// <summary>
    /// Evaluates the 3D point on the Levin curve at a parameter value.
    /// </summary>
    /// <param name="curve">Raw Levin curve data.</param>
    /// <param name="t">Parameter within [curve.domain[0], curve.domain[1]].</param>
    /// <returns>
    ///   3D point, or std::nullopt when:
    ///   - t lies outside the domain;
    ///   - the discriminant is negative at t;
    ///   - the w component is close to zero.
    /// </returns>
    std::optional<Vec3> EvaluateLevinCurve(
        const RawLevinCurve& curve,
        double t
    );

    /// <summary>
    /// Evaluates the unit tangent of the Levin curve at a parameter value.
    /// </summary>
    /// <param name="curve">Raw Levin curve data.</param>
    /// <param name="t">Parameter within the curve domain.</param>
    /// <returns>Normalized tangent vector, or std::nullopt on failure.</returns>
    std::optional<Vec3> EvaluateLevinCurveDerivative(
        const RawLevinCurve& curve,
        double t
    );

    /// <summary>
    /// Performs adaptive sampling of the Levin curve.
    /// Returns points, parameters, and tangents used for spline
    /// construction downstream.
    /// </summary>
    /// <param name="curve">Raw Levin curve data.</param>
    /// <param name="config">
    ///   Fields used: sample_min_count, sample_max_count,
    ///   sample_angle_tolerance, sample_with_tangents.
    /// </param>
    /// <returns>
    ///   SampledCurveData with points, parameters, and (optionally)
    ///   tangents. The is_periodic field is derived from the curve
    ///   domain.
    /// </returns>
    SampledCurveData SampleLevinCurve(
        const RawLevinCurve& curve,
        const SolverConfig& config = SolverConfig{}
    );

} // namespace levins_lib
