// =============================================================================
// levins_lib — Levin curve sampling (legacy path kept for backward compatibility)
// The main pipeline now uses sampling_dl from levin_intersector.cpp.
// =============================================================================
#include "levin_sampling.h"
#include "levin_intersector.h"
#include <algorithm>
#include <cmath>

namespace levins_lib {
    namespace internal {
        namespace sampling {

            /// <summary>Evaluates the homogeneous point Y(t) of the raw Levin curve.</summary>
            bool ComputeHomogeneous(const RawLevinCurve& curve, double t, EVec4& Y) {
                const double D = math::HornerEval(curve.discriminant_poly, t);
                if (D < 0.0) return false;

                const EVec4 p = BasisVector(t);
                const EMat4 C1 = ToEigen(curve.C1);
                const EMat4 C2 = ToEigen(curve.C2);
                const double sign = curve.is_positive_branch ? 1.0 : -1.0;

                Y = C1 * p + sign * std::sqrt(D) * (C2 * p);
                return true;
            }

            /// <summary>Evaluates the homogeneous point Y(t) and its derivative dY/dt.</summary>
            /// <remarks>
            /// The analytic derivative contains the term dD / (2*sqrt(D)), which
            /// grows without bound as sqrt_D approaches zero. Once sqrt_D falls
            /// to kAbsoluteToleranceFloor, that formula is unstable, so the
            /// derivative falls back to a central difference with step
            /// h = 1e-6. The step balances the O(h^2) truncation error of the
            /// difference against the O(eps/h) round-off of subtracting nearly
            /// equal values: h = 1e-6 is near the optimum for double and still
            /// keeps t ± h inside a neighborhood where the curve exists. If
            /// D(t ± h) < 0, the neighbor evaluation fails and the derivative
            /// is reported as undefined.
            /// </remarks>
            bool ComputeHomogeneousWithDerivative(
                const RawLevinCurve& curve, double t, EVec4& Y, EVec4& dY) {

                const double D = math::HornerEval(curve.discriminant_poly, t);
                if (D < 0.0) return false;

                const double sqrt_D = std::sqrt(D);
                const double sign = curve.is_positive_branch ? 1.0 : -1.0;
                const EVec4 p = BasisVector(t);
                const EVec4 dp = BasisDerivative(t);
                const EMat4 C1 = ToEigen(curve.C1);
                const EMat4 C2 = ToEigen(curve.C2);

                Y = C1 * p + sign * sqrt_D * (C2 * p);

                if (sqrt_D > kAbsoluteToleranceFloor) {
                    const auto D_derivs = math::HornerDerivatives(curve.discriminant_poly, t, 1);
                    const double dD = D_derivs[1];
                    dY = C1 * dp + sign * ((dD / (2.0 * sqrt_D)) * (C2 * p) + sqrt_D * (C2 * dp));
                }
                else {
                    const double h = 1e-6;
                    EVec4 Y_plus, Y_minus;
                    if (!ComputeHomogeneous(curve, t + h, Y_plus)) return false;
                    if (!ComputeHomogeneous(curve, t - h, Y_minus)) return false;
                    dY = (Y_plus - Y_minus) / (2.0 * h);
                }
                return true;
            }

            /// <summary>Evaluates the 3D point on the raw Levin curve at t.</summary>
            bool Evaluate3d(const RawLevinCurve& curve, double t, Vec3& point) {
                if (t < curve.domain[0] || t > curve.domain[1]) return false;
                EVec4 Y;
                if (!ComputeHomogeneous(curve, t, Y)) return false;
                if (!HomogeneousTo3d(Y, point)) return false;
                return true;
            }

            /// <summary>Evaluates the normalized tangent of the raw Levin curve at t.</summary>
            bool EvaluateTangent(const RawLevinCurve& curve, double t, Vec3& tangent) {
                if (t < curve.domain[0] || t > curve.domain[1]) return false;
                EVec4 Y, dY;
                if (!ComputeHomogeneousWithDerivative(curve, t, Y, dY)) return false;
                if (std::abs(Y(3)) < kAbsoluteToleranceFloor) return false;

                const double w = Y(3);
                const double dw = dY(3);
                const double inv_w2 = 1.0 / (w * w);
                for (int i = 0; i < 3; ++i)
                    tangent[i] = (dY(i) * w - Y(i) * dw) * inv_w2;

                const double mag = std::sqrt(tangent[0] * tangent[0] + tangent[1] * tangent[1] + tangent[2] * tangent[2]);
                if (mag < kAbsoluteToleranceFloor) return false;
                const double inv_mag = 1.0 / mag;
                for (int i = 0; i < 3; ++i) tangent[i] *= inv_mag;
                return true;
            }

        } // namespace sampling
    } // namespace internal

    /// <summary>Evaluates a point on the raw Levin curve (see levin_intersector.h).</summary>
    std::optional<Vec3> EvaluateLevinCurve(const RawLevinCurve& curve, double t) {
        Vec3 point;
        if (internal::sampling::Evaluate3d(curve, t, point)) return point;
        return std::nullopt;
    }

    /// <summary>Evaluates the unit tangent of the raw Levin curve (see levin_intersector.h).</summary>
    std::optional<Vec3> EvaluateLevinCurveDerivative(const RawLevinCurve& curve, double t) {
        Vec3 tangent;
        if (internal::sampling::EvaluateTangent(curve, t, tangent)) return tangent;
        return std::nullopt;
    }

    namespace {

        /// <summary>
        /// Fills data with sample_min_count points on a uniform parameter grid.
        /// Points whose evaluation fails are skipped, keeping points,
        /// parameters, and tangents index-aligned; a failed tangent is stored
        /// as a zero vector.
        /// </summary>
        void SampleUniform(const RawLevinCurve& curve, const SolverConfig& config, SampledCurveData& data) {
            const int n = config.sample_min_count;
            const double t_min = curve.domain[0];
            const double t_max = curve.domain[1];
            if (t_max <= t_min) return;

            const double step = (t_max - t_min) / std::max(1, n - 1);
            data.parameters.reserve(n);
            data.points.reserve(n);
            if (config.sample_with_tangents) data.tangents.reserve(n);

            for (int i = 0; i < n; ++i) {
                const double t = t_min + i * step;
                Vec3 pt;
                if (!internal::sampling::Evaluate3d(curve, t, pt)) continue;
                data.parameters.push_back(t);
                data.points.push_back(pt);
                if (config.sample_with_tangents) {
                    Vec3 tan;
                    if (internal::sampling::EvaluateTangent(curve, t, tan))
                        data.tangents.push_back(tan);
                    else
                        data.tangents.push_back(Vec3{ 0.0, 0.0, 0.0 });
                }
            }
        }

    } // anonymous namespace

    /// <summary>
    /// Samples the raw Levin curve on a uniform grid.
    /// Marks data periodic when the first and last points coincide within the
    /// relative tolerance scaled by the polyline length.
    /// </summary>
    SampledCurveData SampleLevinCurve(const RawLevinCurve& curve, const SolverConfig& config) {
        SampledCurveData data;
        SampleUniform(curve, config, data);

        if (data.points.size() >= 2) {
            const auto& a = data.points.front();
            const auto& b = data.points.back();
            const double dist = std::sqrt(
                (a[0] - b[0]) * (a[0] - b[0]) +
                (a[1] - b[1]) * (a[1] - b[1]) +
                (a[2] - b[2]) * (a[2] - b[2]));
            double length = 0.0;
            for (size_t i = 1; i < data.points.size(); ++i) {
                const auto& p = data.points[i - 1];
                const auto& q = data.points[i];
                length += std::sqrt(
                    (p[0] - q[0]) * (p[0] - q[0]) +
                    (p[1] - q[1]) * (p[1] - q[1]) +
                    (p[2] - q[2]) * (p[2] - q[2]));
            }
            data.is_periodic = (dist < std::max(
                config.relative_tolerance * length,
                internal::kAbsoluteToleranceFloor));
        }
        return data;
    }

} // namespace levins_lib