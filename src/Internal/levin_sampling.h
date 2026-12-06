#pragma once
// =============================================================================
// levins_lib — standalone library for quadric surface intersection
// Module: INTERNAL header for Levin curve sampling
//
// Provides internal helpers shared by several .cpp modules:
//   - levin_sampling.cpp    (implements the public API)
//   - levin_trimming.cpp    (uses ComputeHomogeneous for trimming)
//   - levin_recognize.cpp   (uses it to sample analytic curves)
//   - levin_intersector.cpp (uses it for the final conversion)
//
// IMPORTANT: this file is NOT part of the public contract of the library.
// =============================================================================

#include "levin_internal.h"
#include "levin_curves.h"
#include <optional>

namespace levins_lib {
namespace internal {
namespace sampling {

// =============================================================================
// Basis vectors and derivatives
// =============================================================================

/// <summary>
/// Evaluates the basis vector p(t) = (1, t, t², t³)ᵀ.
/// Used in the Levin curve formula: Y(t) = C1*p(t) ± sqrt(D(t))*C2*p(t).
/// </summary>
/// <param name="t">Curve parameter</param>
/// <returns>4x1 vector</returns>
inline EVec4 BasisVector(double t) {
    return EVec4(1.0, t, t * t, t * t * t);
}

/// <summary>
/// Evaluates the basis derivative p'(t) = (0, 1, 2t, 3t²)ᵀ.
/// Used to compute tangents of the Levin curve.
/// </summary>
/// <param name="t">Curve parameter</param>
/// <returns>4x1 vector</returns>
inline EVec4 BasisDerivative(double t) {
    return EVec4(0.0, 1.0, 2.0 * t, 3.0 * t * t);
}

// =============================================================================
// Evaluation of homogeneous coordinates
// =============================================================================

/// <summary>
/// Evaluates the homogeneous point Y(t) on the Levin curve.
/// Formula: Y(t) = C1*p(t) + sign*sqrt(D(t))*C2*p(t).
/// </summary>
/// <param name="curve">Raw Levin curve data</param>
/// <param name="t">Parameter</param>
/// <param name="Y">Output homogeneous vector (4D)</param>
/// <returns>true when the evaluation succeeds (D(t) >= 0)</returns>
bool ComputeHomogeneous(
    const RawLevinCurve& curve, double t, EVec4& Y);

/// <summary>
/// Evaluates the homogeneous point Y(t) and its derivative dY/dt.
/// Used for tangent computation.
/// </summary>
/// <param name="curve">Raw Levin curve data</param>
/// <param name="t">Parameter</param>
/// <param name="Y">Output homogeneous vector</param>
/// <param name="dY">Output derivative of the homogeneous vector</param>
/// <returns>true when the evaluation succeeds</returns>
bool ComputeHomogeneousWithDerivative(
    const RawLevinCurve& curve, double t, EVec4& Y, EVec4& dY);

/// <summary>
/// Converts a homogeneous 4D vector to a 3D point by division by w.
/// </summary>
/// <param name="Y">Homogeneous vector</param>
/// <param name="point">Output 3D point</param>
/// <returns>true when the w component is significant</returns>
inline bool HomogeneousTo3d(const EVec4& Y, Vec3& point) {
    if (std::abs(Y(3)) < kAbsoluteToleranceFloor) return false;
    const double inv_w = 1.0 / Y(3);
    point = Vec3{ Y(0) * inv_w, Y(1) * inv_w, Y(2) * inv_w };
    return true;
}

/// <summary>
/// Evaluates a 3D point on the Levin curve (internal version).
/// </summary>
/// <param name="curve">Raw Levin curve data</param>
/// <param name="t">Parameter</param>
/// <param name="point">Output 3D point</param>
/// <returns>true when the point is evaluated successfully</returns>
bool Evaluate3d(const RawLevinCurve& curve, double t, Vec3& point);

/// <summary>
/// Evaluates a normalized tangent on the Levin curve (internal version).
/// </summary>
/// <param name="curve">Raw Levin curve data</param>
/// <param name="t">Parameter</param>
/// <param name="tangent">Output normalized tangent vector</param>
/// <returns>true when the tangent is evaluated successfully</returns>
bool EvaluateTangent(const RawLevinCurve& curve, double t, Vec3& tangent);

} // namespace sampling
} // namespace internal
} // namespace levins_lib
