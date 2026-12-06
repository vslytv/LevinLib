// =============================================================================
// levins_lib — UV-box curve trimming (legacy path, works on RawLevinCurve)
// The main pipeline (Dupont-Lazard) trims samples directly against the UV boxes.
// =============================================================================
#include "levin_internal.h"
#include "levin_intersector.h"
#include "levin_sampling.h"
#include <algorithm>
#include <cmath>

namespace levins_lib {
    namespace internal {
        namespace trimming {

namespace {
            /// <summary>Checks whether v lies within kPoleTol of a sphere pole (v = ±π/2).</summary>
            /// <remarks>
            /// At a pole every u value maps to the same 3D point, so the u
            /// parameter is geometrically undefined there. kPoleTol = 1e-6 in v
            /// spans a cap whose radius is about radius * 1e-6: below the
            /// accuracy floor of the solver, yet wide enough to absorb the
            /// round-off that atan2(≈0, ≈0) produces in u near the axis.
            /// </remarks>
            bool IsNearSpherePole(double v) {
                constexpr double kHalfPi = 1.57079632679489661923132169163975;
                constexpr double kPoleTol = 1e-6;
                return std::abs(std::abs(v) - kHalfPi) < kPoleTol;
            }

            /// <summary>Checks whether a fragment segment runs between two sphere poles.</summary>
            /// <remarks>
            /// Both endpoints near a pole mark a fragment whose u coordinates are
            /// sampling artifacts rather than positions on the intersection
            /// curve: u is undefined at the pole, and consecutive evaluated
            /// samples land there only by parametric accident. Boundary finders
            /// skip such segments so that a meaningless u jump at a pole is not
            /// mistaken for a domain crossing.
            /// </remarks>
            bool IsPoleArtifact(const QuadricSurface& surface, const Vec2& uv0, const Vec2& uv1) {
                if (surface.type != SurfaceType::Sphere) return false;
                return IsNearSpherePole(uv0[1]) && IsNearSpherePole(uv1[1]);
            }

            /// <summary>Folds an angle into [0, 2π).</summary>
            double NormalizeAngle(double angle) {
                constexpr double kTwoPi = 6.283185307179586476925286766559;
                double a = std::fmod(angle, kTwoPi);
                if (a < 0.0) a += kTwoPi;
                return a;
            }
}  // namespace

            /// <summary>Maps a 3D point on the surface to intrinsic (u, v) coordinates.</summary>
        /// <remarks>
        /// For the revolute surfaces u comes from atan2 and is folded into
        /// [0, 2π); it is undefined at the sphere poles (see IsNearSpherePole).
        /// </remarks>
            Vec2 SurfaceToUv(const QuadricSurface& surface, const Vec3& point) {
                const Vec3 d = {
                    point[0] - surface.frame.origin[0],
                    point[1] - surface.frame.origin[1],
                    point[2] - surface.frame.origin[2]
                };

                const double x = d[0] * surface.frame.axis_x[0] + d[1] * surface.frame.axis_x[1] + d[2] * surface.frame.axis_x[2];
                const double y = d[0] * surface.frame.axis_y[0] + d[1] * surface.frame.axis_y[1] + d[2] * surface.frame.axis_y[2];
                const double z = d[0] * surface.frame.axis_z[0] + d[1] * surface.frame.axis_z[1] + d[2] * surface.frame.axis_z[2];

                switch (surface.type) {
                case SurfaceType::Plane: return { x, y };
                case SurfaceType::Sphere: {
                    const double radial_xy = std::sqrt(x * x + y * y);
                    const double u = (radial_xy < kAbsoluteToleranceFloor) ? 0.0 : NormalizeAngle(std::atan2(y, x));
                    const double v = (surface.radius > kAbsoluteToleranceFloor)
                        ? std::asin(std::clamp(z / surface.radius, -1.0, 1.0)) : 0.0;
                    return { u, v };
                }
case SurfaceType::Cylinder: return { NormalizeAngle(std::atan2(y, x)), z };
                case SurfaceType::Cone: {
                    const double u = NormalizeAngle(std::atan2(y, x));
                    return { u, z };
                }
                default: return { 0.0, 0.0 };
            }
        }

        /// <summary>Evaluates the 3D surface point at intrinsic (u, v) coordinates.</summary>
        Vec3 SurfaceFromUv(const QuadricSurface& surface, const Vec2& uv) {
            const double u = uv[0];
            const double v = uv[1];
            const double c = std::cos(u);
            const double s = std::sin(u);
            Vec3 p{};
            switch (surface.type) {
            case SurfaceType::Plane:
                p = { u * surface.frame.axis_x[0] + v * surface.frame.axis_y[0],
                      u * surface.frame.axis_x[1] + v * surface.frame.axis_y[1],
                      u * surface.frame.axis_x[2] + v * surface.frame.axis_y[2] };
                break;
            case SurfaceType::Sphere:
                p = { surface.radius * std::cos(v) * c,
                      surface.radius * std::cos(v) * s,
                      surface.radius * std::sin(v) };
                break;
            case SurfaceType::Cylinder:
                p = { surface.radius * c, surface.radius * s, v };
                break;
            case SurfaceType::Cone: {
                const double tan_a = (surface.cone_half_angle > kAbsoluteToleranceFloor)
                    ? std::tan(surface.cone_half_angle) : 1.0;
                const double radial = std::abs(v) * tan_a;
                p = { radial * c, radial * s, v };
                break;
            }
            default:
                break;
            }
            return { surface.frame.origin[0] + p[0] * surface.frame.axis_x[0]
                     + p[1] * surface.frame.axis_y[0] + p[2] * surface.frame.axis_z[0],
                     surface.frame.origin[1] + p[0] * surface.frame.axis_x[1]
                     + p[1] * surface.frame.axis_y[1] + p[2] * surface.frame.axis_z[1],
                     surface.frame.origin[2] + p[0] * surface.frame.axis_x[2]
                     + p[1] * surface.frame.axis_y[2] + p[2] * surface.frame.axis_z[2] };
        }

            /// <summary>
            /// Finds curve parameters where the periodic u coordinate wraps
            /// across the seam or leaves the u range of the UV domain.
            /// </summary>
            /// <param name="curve">Raw Levin curve to scan</param>
            /// <param name="surface">Surface whose parameterization defines u</param>
            /// <param name="uv_domain">UV domain holding the periodic u range</param>
            /// <param name="tol">Deduplication tolerance for the returned parameters</param>
            /// <returns>Sorted, deduplicated split parameters inside the curve domain</returns>
            std::vector<double> FindPeriodCrossings(
                const RawLevinCurve& curve, const QuadricSurface& surface,
                const UVDomain& uv_domain, double tol) {

                std::vector<double> crossings;
                const bool u_periodic = (surface.type == SurfaceType::Sphere ||
                    surface.type == SurfaceType::Cylinder ||
                    surface.type == SurfaceType::Cone);
                if (!u_periodic) return crossings;

                const double period_min = uv_domain.u_range[0];
                const double period_max = uv_domain.u_range[1];
                const double period_width = period_max - period_min;
                if (period_width < kAbsoluteToleranceFloor) return crossings;

                // Coarse scan: 200 intervals over the curve domain keep the
                // whole pass at O(200) curve evaluations while still isolating
                // every boundary crossing inside its own interval; the
                // bisection below then refines each interval to machine
                // precision.
                const int num_samples = 200;
                const double t_step = (curve.domain[1] - curve.domain[0]) / num_samples;
                if (t_step <= 0.0) return crossings;

                auto BisectBoundary = [&](double t_left, double t_right, bool use_min) -> double {
                    const double target = use_min ? period_min : period_max;
                    // 60 halvings shrink the bracket by a factor of 2^60 ≈ 1e-18,
                    // below the resolution of double, so the crossing parameter
                    // is refined to full machine precision.
                    for (int iter = 0; iter < 60; ++iter) {
                        const double t_mid = 0.5 * (t_left + t_right);
                        Vec3 pt_mid, pt_l;
                        if (!sampling::Evaluate3d(curve, t_mid, pt_mid)) break;
                        if (!sampling::Evaluate3d(curve, t_left, pt_l)) break;
                        const Vec2 uv_mid = SurfaceToUv(surface, pt_mid);
                        const Vec2 uv_l = SurfaceToUv(surface, pt_l);
                        bool l_below, m_below;
                        if (use_min) { l_below = uv_l[0] < target; m_below = uv_mid[0] < target; }
                        else { l_below = uv_l[0] >= target; m_below = uv_mid[0] >= target; }
                        if (l_below == m_below) t_left = t_mid; else t_right = t_mid;
                    }
                    return 0.5 * (t_left + t_right);
                    };

                constexpr double kTwoPi = 6.283185307179586476925286766559;
                const bool closed_range = std::abs(period_width - kTwoPi) < 1e-9;

                for (int i = 0; i < num_samples; ++i) {
                    const double t0 = curve.domain[0] + i * t_step;
                    const double t1 = t0 + t_step;
                    Vec3 pt0, pt1;
                    if (!sampling::Evaluate3d(curve, t0, pt0)) continue;
                    if (!sampling::Evaluate3d(curve, t1, pt1)) continue;
                    const Vec2 uv0 = SurfaceToUv(surface, pt0);
                    const Vec2 uv1 = SurfaceToUv(surface, pt1);
                    if (IsPoleArtifact(surface, uv0, uv1)) continue;

                    if (closed_range) {
                        // Seam-crossing detector: a smooth arc inside one
                        // period cannot jump by more than half the period (π)
                        // between consecutive samples, whereas a wrap through
                        // the 2π seam of atan2 produces a jump of almost the
                        // full period. The jump splits the fragment at the
                        // seam; the bisection targets the exit through
                        // period_min.
                        if (std::abs(uv1[0] - uv0[0]) > 0.5 * period_width)
                            crossings.push_back(BisectBoundary(t0, t1, true));
                        continue;
                    }
                    if ((uv0[0] < period_min && uv1[0] >= period_min) ||
                        (uv0[0] >= period_min && uv1[0] < period_min))
                        crossings.push_back(BisectBoundary(t0, t1, true));
                    if ((uv0[0] < period_max && uv1[0] >= period_max) ||
                        (uv0[0] >= period_max && uv1[0] < period_max))
                        crossings.push_back(BisectBoundary(t0, t1, false));
                }

                std::sort(crossings.begin(), crossings.end());
                crossings.erase(std::unique(crossings.begin(), crossings.end(),
                    [tol](double a, double b) { return std::abs(a - b) < tol; }), crossings.end());
                return crossings;
            }

            /// <summary>
            /// Finds curve parameters where the curve crosses one of the four
            /// boundary lines of the UV domain.
            /// </summary>
            /// <param name="curve">Raw Levin curve to scan</param>
            /// <param name="surface">Surface whose parameterization is tested</param>
            /// <param name="uv_domain">UV domain whose boundary lines are tested</param>
            /// <param name="tol">Deduplication tolerance for the returned parameters</param>
            /// <returns>Sorted, deduplicated boundary-crossing parameters</returns>
            std::vector<double> FindBoundaryRoots(
                const RawLevinCurve& curve, const QuadricSurface& surface,
                const UVDomain& uv_domain, double tol) {

                std::vector<double> roots;
                // Same scan-and-refine scheme as FindPeriodCrossings:
                // 200 coarse intervals, then 60 bisection halvings per root.
                const int num_samples = 200;
                const double t_step = (curve.domain[1] - curve.domain[0]) / num_samples;
                if (t_step <= 0.0) return roots;

                auto bisect = [&](double t_left, double t_right, double target, bool is_u) -> double {
                    for (int iter = 0; iter < 60; ++iter) {
                        const double t_mid = 0.5 * (t_left + t_right);
                        Vec3 pt_mid, pt_l;
                        if (!sampling::Evaluate3d(curve, t_mid, pt_mid)) break;
                        if (!sampling::Evaluate3d(curve, t_left, pt_l)) break;
                        const Vec2 uv_mid = SurfaceToUv(surface, pt_mid);
                        const Vec2 uv_l = SurfaceToUv(surface, pt_l);
                        const double val_mid = is_u ? uv_mid[0] : uv_mid[1];
                        const double val_l = is_u ? uv_l[0] : uv_l[1];
                        if ((val_l < target) == (val_mid < target)) t_left = t_mid; else t_right = t_mid;
                    }
                    return 0.5 * (t_left + t_right);
                    };

                auto check = [&](double t0, double t1, double v0, double v1, double target,
                    bool is_u, std::vector<double>& out) {
                        if ((v0 < target && v1 >= target) || (v0 >= target && v1 < target))
                            out.push_back(bisect(t0, t1, target, is_u));
                    };

                for (int i = 0; i < num_samples; ++i) {
                    const double t0 = curve.domain[0] + i * t_step;
                    const double t1 = t0 + t_step;
                    Vec3 pt0, pt1;
                    if (!sampling::Evaluate3d(curve, t0, pt0)) continue;
                    if (!sampling::Evaluate3d(curve, t1, pt1)) continue;
                    const Vec2 uv0 = SurfaceToUv(surface, pt0);
                    const Vec2 uv1 = SurfaceToUv(surface, pt1);
                    if (IsPoleArtifact(surface, uv0, uv1)) continue;

                    check(t0, t1, uv0[0], uv1[0], uv_domain.u_range[0], true, roots);
                    check(t0, t1, uv0[0], uv1[0], uv_domain.u_range[1], true, roots);
                    check(t0, t1, uv0[1], uv1[1], uv_domain.v_range[0], false, roots);
                    check(t0, t1, uv0[1], uv1[1], uv_domain.v_range[1], false, roots);
                }

                std::sort(roots.begin(), roots.end());
                roots.erase(std::unique(roots.begin(), roots.end(),
                    [tol](double a, double b) { return std::abs(a - b) < tol; }), roots.end());
                return roots;
            }

            /// <summary>Checks whether the curve point at t maps into both UV domains.</summary>
            /// <param name="curve">Raw Levin curve</param>
            /// <param name="surface1">First surface</param>
            /// <param name="uv1">First UV domain</param>
            /// <param name="surface2">Second surface</param>
            /// <param name="uv2">Second UV domain</param>
            /// <param name="t">Curve parameter to test</param>
            /// <param name="tol">Geometric tolerance converted to per-surface UV tolerances</param>
            /// <returns>true when the point lies inside both domains</returns>
            bool PointInBothUvDomains(
                const RawLevinCurve& curve,
                const QuadricSurface& surface1, const UVDomain& uv1,
                const QuadricSurface& surface2, const UVDomain& uv2,
                double t, double tol) {

                Vec3 pt;
                if (!sampling::Evaluate3d(curve, t, pt)) return false;
                auto in_domain = [&](const QuadricSurface& s, const UVDomain& d) {
                    const Vec2 uv_s = SurfaceToUv(s, pt);
                    double u_tol = 0.0;
                    double v_tol = 0.0;
                    UvPointTolerances(s, pt, tol, u_tol, v_tol);
                    return d.contains(uv_s[0], uv_s[1], u_tol, v_tol);
                };
                return in_domain(surface1, uv1) && in_domain(surface2, uv2);
            }

            /// <summary>
            /// Splits the curve at all seam and domain crossings and keeps the
            /// segments whose midpoint lies inside both UV domains.
            /// </summary>
            /// <param name="curve">Raw Levin curve to trim</param>
            /// <param name="surface1">First surface</param>
            /// <param name="uv1">First UV domain</param>
            /// <param name="surface2">Second surface</param>
            /// <param name="uv2">Second UV domain</param>
            /// <param name="tol">Split dedup tolerance and inside-domain tolerance</param>
            /// <returns>Accepted trimmed segments, ordered by parameter</returns>
            std::vector<TrimmedSegment> TrimCurveByUv(
                const RawLevinCurve& curve,
                const QuadricSurface& surface1, const UVDomain& uv1,
                const QuadricSurface& surface2, const UVDomain& uv2,
                double tol) {

                std::vector<TrimmedSegment> segments;

                auto pc1 = FindPeriodCrossings(curve, surface1, uv1, tol);
                auto pc2 = FindPeriodCrossings(curve, surface2, uv2, tol);
                auto br1 = FindBoundaryRoots(curve, surface1, uv1, tol);
                auto br2 = FindBoundaryRoots(curve, surface2, uv2, tol);

                std::vector<double> split;
                split.push_back(curve.domain[0]);
                split.insert(split.end(), pc1.begin(), pc1.end());
                split.insert(split.end(), pc2.begin(), pc2.end());
                split.insert(split.end(), br1.begin(), br1.end());
                split.insert(split.end(), br2.begin(), br2.end());
                split.push_back(curve.domain[1]);

                std::sort(split.begin(), split.end());
                split.erase(std::unique(split.begin(), split.end(),
                    [tol](double a, double b) { return std::abs(a - b) < tol; }), split.end());

                for (size_t i = 0; i + 1 < split.size(); ++i) {
                    if (split[i + 1] - split[i] < tol) continue;
                    const double mid = 0.5 * (split[i] + split[i + 1]);
                    if (PointInBothUvDomains(curve, surface1, uv1, surface2, uv2, mid, tol)) {
                        TrimmedSegment seg;
                        seg.t_start = split[i];
                        seg.t_end = split[i + 1];
                        segments.push_back(seg);
                    }
                }
                return segments;
            }

        } // namespace trimming
    } // namespace internal
} // namespace levins_lib