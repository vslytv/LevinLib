// =============================================================================
// levins_lib - main pipeline (Dupont-Lazard method)
//
// OUTPUT PARAMETERIZATION:
//   SampledCurveData::parameters - natural arc length in WORLD units.
//   |dp/dt| = 1, so unit tangents equal the exact derivative dp/dt.
//   For a closed curve: t_0 = 0, t_{n-1} = L - (closing chord),
//   ParameterDomain = [0, L]; the closing segment gets its own interval.
// =============================================================================
#include "levin_internal.h"
#include "levin_intersector.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>
#include <array>
#include <tuple>



namespace levins_lib {
    namespace internal {
        namespace intersector {

namespace {
            // =============================================================================
            // Vector helpers and constants
            // =============================================================================
            /// Dot product of two 3-vectors.
            double Vdot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
            /// Component-wise difference a - b.
            Vec3 Vsub(const Vec3& a, const Vec3& b) { return Vec3{ a[0] - b[0], a[1] - b[1], a[2] - b[2] }; }
            /// Cross product of two 3-vectors.
            Vec3 Vcross(const Vec3& a, const Vec3& b) {
                return Vec3{ a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] };
            }
            /// Euclidean length of a 3-vector.
            double Vlen(const Vec3& a) { return std::sqrt(Vdot(a, a)); }
            /// Euclidean distance between two points.
            double Vdist(const Vec3& a, const Vec3& b) { return Vlen(Vsub(a, b)); }

            constexpr double kTwoPi = 6.283185307179586476925286766559;
            constexpr double kPi = 3.14159265358979323846264338327950;
            constexpr double kUCap = 1.0e3;          ///< cap for infinite u intervals
}  // namespace

            // =============================================================================
            // Normalization
            // =============================================================================

namespace {
            /// World-space bbox of the surface UV image (a finite UV box is required).
            void SurfaceUvBbox(const QuadricSurface& surface, const UVDomain& uv,
                Vec3& lo, Vec3& hi) {
                const int n = 16;
                bool first = true;
                for (int i = 0; i <= n; ++i) {
                    const double fu = static_cast<double>(i) / n;
                    const double u = uv.u_range[0] + fu * (uv.u_range[1] - uv.u_range[0]);
                    for (int j = 0; j <= n; ++j) {
                        const double fv = static_cast<double>(j) / n;
                        const double v = uv.v_range[0] + fv * (uv.v_range[1] - uv.v_range[0]);
                        const Vec3 p = trimming::SurfaceFromUv(surface, Vec2{ u, v });
                        if (first) { lo = p; hi = p; first = false; }
                        for (int k = 0; k < 3; ++k) {
                            lo[k] = std::min(lo[k], p[k]);
                            hi[k] = std::max(hi[k], p[k]);
                        }
                    }
                }
                if (first) { lo = surface.frame.origin; hi = surface.frame.origin; }
            }

            /// Diagonal of the surface UV bbox; falls back to the characteristic size.
            double SurfaceSizeFromUv(const QuadricSurface& surface, const UVDomain& uv) {
                Vec3 lo, hi;
                SurfaceUvBbox(surface, uv, lo, hi);
                const double d = Vdist(lo, hi);
                if (std::isfinite(d) && d > 0.0) return d;
                return std::max(surface.CharacteristicSize(), 1e-12);
            }
}  // namespace

            struct ScaleInfo {
                double l1 = 1.0;
                double l2 = 1.0;
                double l_ref = 1.0;
                double d_ratio = 1.0;
                Vec3 origin{};
            };

namespace {
            /// Reference length, scale ratio, and normalization origin of the pair.
            ScaleInfo ComputeScaleInfo(const IntersectionInput& input,
                const SolverConfig& config) {
                ScaleInfo info;
                info.l1 = SurfaceSizeFromUv(input.surface1, input.uv1);
                info.l2 = SurfaceSizeFromUv(input.surface2, input.uv2);
                if (!std::isfinite(info.l1) || info.l1 <= 0.0) info.l1 = info.l2;
                if (!std::isfinite(info.l2) || info.l2 <= 0.0) info.l2 = info.l1;
                if (!std::isfinite(info.l1) || info.l1 <= 0.0) info.l1 = 1.0;
                if (!std::isfinite(info.l2) || info.l2 <= 0.0) info.l2 = 1.0;
                info.l_ref = std::max(std::min(info.l1, info.l2), 1e-12);
                info.d_ratio = std::max(info.l1, info.l2) / info.l_ref;

                if (config.use_reference_origin) {
                    info.origin = config.reference_origin;
                }
                else {
                    Vec3 lo1, hi1, lo2, hi2;
                    SurfaceUvBbox(input.surface1, input.uv1, lo1, hi1);
                    SurfaceUvBbox(input.surface2, input.uv2, lo2, hi2);
                    const Vec3 c1{ 0.5 * (lo1[0] + hi1[0]), 0.5 * (lo1[1] + hi1[1]),
                                   0.5 * (lo1[2] + hi1[2]) };
                    const Vec3 c2{ 0.5 * (lo2[0] + hi2[0]), 0.5 * (lo2[1] + hi2[1]),
                                   0.5 * (lo2[2] + hi2[2]) };
                    info.origin = (info.l1 <= info.l2) ? c1 : c2;
                }
                return info;
            }
}  // namespace

            /// Characteristic size (compatibility): local size of the smaller surface.
            double ComputeCharacteristicLength(const IntersectionInput& input) {
                return ComputeScaleInfo(input, SolverConfig{}).l_ref;
            }

namespace {
            /// Absolute tolerance: the user value, or relative tolerance scaled by l_ref.
            double EffectiveAbsoluteTolerance(const SolverConfig& config, double l_ref) {
                if (config.absolute_tolerance > 0.0) return config.absolute_tolerance;
                return config.relative_tolerance * std::max(l_ref, 1e-12);
            }

            /// Scale-invariant rank test for a symmetric quadric matrix.
            /// A symmetric matrix has rank <= 1 exactly when M^2 = tr(M)*M
            /// (spectrally M = lambda*v*v^T). The residual is normalized by
            /// the Frobenius norm, so the threshold is independent of the
            /// scene scale. Real margins: rank-1 forms give 0, a linear
            /// plane about 0.71, cone and cylinder 0.67, sphere 0.87.
            bool IsRankDeficientForm(const Mat4& m) {
                long double norm2 = 0.0L;
                for (int i = 0; i < 16; ++i) {
                    const long double x = m.data[i];
                    norm2 += x * x;
                }
                if (!(norm2 > 0.0L)) return true;
                const long double inv = 1.0L / std::sqrt(norm2);
                long double a[4][4];
                long double tr = 0.0L;
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        a[i][j] = static_cast<long double>(m(i, j)) * inv;
                    }
                    tr += a[i][i];
                }
                long double residual2 = 0.0L;
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        long double m2 = 0.0L;
                        for (int k = 0; k < 4; ++k) {
                            m2 += a[i][k] * a[k][j];
                        }
                        const long double d = m2 - tr * a[i][j];
                        residual2 += d * d;
                    }
                }
                return std::sqrt(residual2) <= 1e-9;
            }

            /// Smallest-to-largest structural eigenvalue ratio of a symmetric
            /// quadric form. Eigenvalues below 1e-9 (relative, after the
            /// Frobenius normalization) count as structural zeros, so the
            /// ratio is invariant under any uniform rescaling of the matrix.
            /// A balanced form (sphere, cylinder, cone, linear plane at a
            /// sane scale) gives a ratio of order 1e-1 or more; an unbalanced
            /// encoding collapses toward zero: a plane z = h mixes a
            /// scale-free coupling 1/2 with the scale-linear term h, so its
            /// ratio degrades as 1/(4h^2).
            double MinNonzeroEigenRatio(const Mat4& m) {
                long double norm2 = 0.0L;
                for (int i = 0; i < 16; ++i) {
                    const long double x = m.data[i];
                    norm2 += x * x;
                }
                const long double inv = 1.0L / std::sqrt(norm2);
                Eigen::Matrix<long double, 4, 4> a;
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        a(i, j) = static_cast<long double>(m(i, j)) * inv;
                    }
                }
                Eigen::SelfAdjointEigenSolver<Eigen::Matrix<long double, 4, 4>>
                    solver(a);
                const auto& ev = solver.eigenvalues();
                long double largest = 0.0L;
                long double smallest = std::numeric_limits<long double>::max();
                bool has_nonzero = false;
                for (int i = 0; i < 4; ++i) {
                    const long double x = std::abs(ev[i]);
                    largest = std::max(largest, x);
                    if (x > 1e-9L) {
                        smallest = std::min(smallest, x);
                        has_nonzero = true;
                    }
                }
                if (!has_nonzero || largest <= 0.0L) return 0.0;
                return static_cast<double>(smallest / largest);
            }

            /// Proportionality check: T = c*S (the quadrics coincide).
            bool MatricesProportional(const EMat4& S, const EMat4& T,
                double rel_tol, double& c_out) {
                long double ss = 0.0L, tt = 0.0L, st = 0.0L;
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        const long double s = S(i, j);
                        const long double t = T(i, j);
                        ss += s * s;
                        tt += t * t;
                        st += s * t;
                    }
                }
                if (!(tt > 0.0L) || !(ss > 0.0L)) return false;
                const long double c = st / tt;
                long double diff = 0.0L;
                long double scale = 0.0L;
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        const long double d = static_cast<long double>(S(i, j)) - c * T(i, j);
                        diff = std::max(diff, std::abs(d));
                        scale = std::max(scale, std::abs(static_cast<long double>(S(i, j))));
                        scale = std::max(scale, std::abs(c * T(i, j)));
                    }
                }
                c_out = static_cast<double>(c);
                return diff <= static_cast<long double>(rel_tol) * std::max(scale, 1e-300L);
            }

            /// True when both surfaces and both UV domains pass validity checks.
            bool ValidateInput(const IntersectionInput& input, double tol) {
                if (!input.surface1.IsValid(tol) || !input.surface2.IsValid(tol)) return false;
                if (!input.uv1.IsValid() || !input.uv2.IsValid()) return false;
                return true;
            }

            /// Rebuilds the affine matrix A: X_world = A * X_norm directly from norm.
            /// Independent of the scale convention used inside NormalizationData.
            EMat4 WorldFromNormMatrix(const NormalizationData& norm) {
                const Vec3 o = norm.ToWorld(Vec3{ 0.0, 0.0, 0.0 });
                const Vec3 ex = norm.ToWorld(Vec3{ 1.0, 0.0, 0.0 });
                const Vec3 ey = norm.ToWorld(Vec3{ 0.0, 1.0, 0.0 });
                const Vec3 ez = norm.ToWorld(Vec3{ 0.0, 0.0, 1.0 });
                EMat4 A = EMat4::Identity();
                for (int i = 0; i < 3; ++i) {
                    A(i, 0) = ex[i] - o[i];
                    A(i, 1) = ey[i] - o[i];
                    A(i, 2) = ez[i] - o[i];
                    A(i, 3) = o[i];
                }
                return A;
            }

            /// M_norm = A^T * M_world * A.
            Mat4 NormalizeMatrix(const Mat4& M, const NormalizationData& norm) {
                const EMat4 A = WorldFromNormMatrix(norm);
                const EMat4 Me = ToEigen(M);
                return ToMat4(A.transpose() * Me * A);
            }
}  // namespace

            /// Re-expresses both surfaces (matrices, radii, frame origins) in the
            /// normalized space defined by norm.
            IntersectionInput NormalizeInput(const IntersectionInput& input, NormalizationData& norm) {
                if (!norm.applied) return input;
                IntersectionInput r = input;
                r.surface1.matrix = NormalizeMatrix(input.surface1.matrix, norm);
                r.surface2.matrix = NormalizeMatrix(input.surface2.matrix, norm);
                r.surface1.radius = input.surface1.radius * norm.scale;
                r.surface2.radius = input.surface2.radius * norm.scale;
                r.surface1.frame.origin = norm.ToNormalized(input.surface1.frame.origin);
                r.surface2.frame.origin = norm.ToNormalized(input.surface2.frame.origin);
                return r;
            }

            /// M_world = T^(-T) * M_local * T^(-1), with T the local-to-world
            /// transform built from frame.
            Mat4 ApplyFrameToMatrix(const Mat4& M_local, const LocalFrame& frame) {
                EMat4 T = EMat4::Identity();
                T(0, 0) = frame.axis_x[0]; T(0, 1) = frame.axis_y[0]; T(0, 2) = frame.axis_z[0]; T(0, 3) = frame.origin[0];
                T(1, 0) = frame.axis_x[1]; T(1, 1) = frame.axis_y[1]; T(1, 2) = frame.axis_z[1]; T(1, 3) = frame.origin[1];
                T(2, 0) = frame.axis_x[2]; T(2, 1) = frame.axis_y[2]; T(2, 2) = frame.axis_z[2]; T(2, 3) = frame.origin[2];

                EMat4 Ti = EMat4::Identity();
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                        Ti(i, j) = T(j, i);
                for (int i = 0; i < 3; ++i)
                    Ti(i, 3) = -(Ti(i, 0) * frame.origin[0] + Ti(i, 1) * frame.origin[1] + Ti(i, 2) * frame.origin[2]);

                const EMat4 Me = ToEigen(M_local);
                return ToMat4(Ti.transpose() * Me * Ti);
            }

namespace {
            /// Quadric matrix expressed directly in the working (normalized) frame.
            /// C: X_local = C * X_work; M_work = C^T * M_local * C.
            /// Avoids intermediate world coordinates and cancellation for large
            /// frame-origin offsets.
            Mat4 MatrixInWorkingFrame(const Mat4& M_local, const LocalFrame& frame,
                const NormalizationData& norm) {
                const long double s = (norm.scale > 0.0) ? norm.scale : 1.0L;
                const Vec3 axes[3] = { frame.axis_x, frame.axis_y, frame.axis_z };
                Eigen::Matrix<long double, 4, 4> C = Eigen::Matrix<long double, 4, 4>::Identity();
                for (int i = 0; i < 3; ++i) {
                    for (int k = 0; k < 3; ++k) C(i, k) = static_cast<long double>(axes[i][k]) / s;
                    long double t = 0.0L;
                    for (int k = 0; k < 3; ++k) {
                        t += static_cast<long double>(axes[i][k]) *
                            (static_cast<long double>(norm.translation[k]) -
                             static_cast<long double>(frame.origin[k]));
                    }
                    C(i, 3) = t;
                }
                Eigen::Matrix<long double, 4, 4> M;
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j)
                        M(i, j) = static_cast<long double>(M_local(i, j));
                const Eigen::Matrix<long double, 4, 4> W = C.transpose() * M * C;
                Mat4 out{};
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j)
                        out(i, j) = static_cast<double>(W(i, j));
                return out;
            }

            // =============================================================================
            // Canonical parameterization of a ruled quadric
            //
            // Q_R is reduced to diag(1,1,-1,-1) [(2,2)] or diag(1,1,-1,0) [(2,1)].
            // Three identities are required: X0ᵀQX0 = 0, X1ᵀQX1 = 0, X0ᵀQX1 = 0.
            //
            // (2,2):  X0(u) = (1-u², 2u, 1+u², 0),  X1(u) = (2u, u²-1, 0, 1+u²)
            //         cross = (1-u²)(2u) + (2u)(u²-1) = 0  ✓
            // (2,1):  cone with apex (0,0,0,1); its rulings are lines through
            //         the apex: X0(u) = (1-u², 2u, 1+u², 0),  X1 = (0,0,0,1)
            // =============================================================================
            bool BuildRuledQuadricParameterization(
                const PencilQuadricData& QR,
                std::array<EVec4, 4>& base_coefs,
                std::array<EVec4, 4>& dir_coefs,
                EMat4& P)
            {
                if (!IsRuledInertia(QR.inertia)) return false;
                if (QR.eigenvalues.size() != 4) return false;

                std::vector<int> pos, neg, zer;
                const double ztol = std::max(QR.zero_tol, 1e-15);
                for (int i = 0; i < 4; ++i) {
                    const double lam = QR.eigenvalues[i];
                    if (std::abs(lam) < ztol) zer.push_back(i);
                    else if (lam > 0.0) pos.push_back(i);
                    else neg.push_back(i);
                }

                std::vector<int> order;
                if (QR.inertia == InertiaType::Inertia22) {
                    if (pos.size() != 2 || neg.size() != 2) return false;
                    order = { pos[0], pos[1], neg[0], neg[1] };
                }
                else {
                    // The sign of the quadric does not change the set X^T Q X = 0:
                    // any order with the diagonal pattern (+,+,-,0) works, up to
                    // a global sign.
                    if (pos.size() == 2 && neg.size() == 1 && zer.size() == 1) {
                        order = { pos[0], pos[1], neg[0], zer[0] };
                    }
                    else if (pos.size() == 1 && neg.size() == 2 && zer.size() == 1) {
                        order = { neg[0], neg[1], pos[0], zer[0] };
                    }
                    else {
                        return false;
                    }
                }

                P = EMat4::Zero();
                for (int j = 0; j < 4; ++j) {
                    const int src = order[j];
                    const double lam = QR.eigenvalues[src];
                    const double k = (std::abs(lam) < ztol)
                        ? 1.0 : 1.0 / std::sqrt(std::abs(lam));
                    P.col(j) = QR.eigenvectors.col(src) * k;
                }

                // X0(u) = (1-u², 2u, 1+u², 0)
                base_coefs[0] = EVec4(1.0, 0.0, 1.0, 0.0);
                base_coefs[1] = EVec4(0.0, 2.0, 0.0, 0.0);
                base_coefs[2] = EVec4(-1.0, 0.0, 1.0, 0.0);
                base_coefs[3] = EVec4::Zero();

                if (QR.inertia == InertiaType::Inertia22) {
                    // X1(u) = (2u, u²-1, 0, 1+u²)
                    dir_coefs[0] = EVec4(0.0, -1.0, 0.0, 1.0);
                    dir_coefs[1] = EVec4(2.0, 0.0, 0.0, 0.0);
                    dir_coefs[2] = EVec4(0.0, 1.0, 0.0, 1.0);
                    dir_coefs[3] = EVec4::Zero();
                }
                else {
                    // X1 = cone apex
                    dir_coefs[0] = EVec4(0.0, 0.0, 0.0, 1.0);
                    dir_coefs[1] = EVec4::Zero();
                    dir_coefs[2] = EVec4::Zero();
                    dir_coefs[3] = EVec4::Zero();
                }
                return true;
            }

            /// Σ_ij cx[i]ᵀ M cy[j] u^(i+j); trims negligible tail coefficients
            /// relative to the largest one.
            std::vector<double> PolyBilinearForm(
                const EMat4& M,
                const std::array<EVec4, 4>& cx,
                const std::array<EVec4, 4>& cy)
            {
                std::vector<double> poly(7, 0.0);
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j)
                        poly[i + j] += cx[i].dot(M * cy[j]);
                double s = 0.0;
                for (double v : poly) s = std::max(s, std::abs(v));
                const double tol = std::max(s * 1e-14, 1e-300);
                while (poly.size() > 1 && std::abs(poly.back()) <= tol) poly.pop_back();
                return poly;
            }
}  // namespace

            // =============================================================================
            // All u-intervals on which Δ(u) >= 0
            // =============================================================================
            struct DomainInfo { Vec2 range; bool left_inf; bool right_inf; };

namespace {
            /// Splits the u-line at the real roots of poly and returns every
            /// interval between consecutive roots, with infinite-side flags.
            std::vector<DomainInfo> RootIntervals(const std::vector<double>& poly) {
                std::vector<DomainInfo> out;
                auto roots = math::RealRoots(poly, 1e-10);
                std::sort(roots.begin(), roots.end());
                roots.erase(std::unique(roots.begin(), roots.end(),
                    [](double a, double b) { return std::abs(a - b) < 1e-9; }), roots.end());

                double scale_t = 1.0;
                for (double r : roots) scale_t = std::max(scale_t, std::abs(r));
                const double cap = kUCap * scale_t;

                if (roots.empty()) {
                    out.push_back({ Vec2{ -cap, cap }, true, true });
                    return out;
                }
                out.push_back({ Vec2{ -cap, roots.front() }, true, false });
                for (size_t i = 0; i + 1 < roots.size(); ++i)
                    out.push_back({ Vec2{ roots[i], roots[i + 1] }, false, false });
                out.push_back({ Vec2{ roots.back(), cap }, false, true });
                return out;
            }

            /// Returns the u-intervals on which the discriminant polynomial is
            /// non-negative, probed between its consecutive real roots.
            std::vector<DomainInfo> DiscriminantDomains(const std::vector<double>& discr) {
                std::vector<DomainInfo> out;
                double maxc = 0.0;
                for (double c : discr) maxc = std::max(maxc, std::abs(c));
                if (maxc <= 0.0) return out;
                const double tol = maxc * 1e-12;

                auto roots = math::RealRoots(discr, 1e-10);
                std::sort(roots.begin(), roots.end());
                roots.erase(std::unique(roots.begin(), roots.end(),
                    [](double a, double b) { return std::abs(a - b) < 1e-9; }), roots.end());

                double scale_t = 1.0;
                for (double r : roots) scale_t = std::max(scale_t, std::abs(r));
                const double cap = kUCap * scale_t;

                auto positive_at = [&](double u) { return math::HornerEval(discr, u) >= -tol; };

                if (roots.empty()) {
                    if (positive_at(0.0)) out.push_back({ Vec2{ -cap, cap }, true, true });
                    return out;
                }
                if (positive_at(roots.front() - scale_t))
                    out.push_back({ Vec2{ -cap, roots.front() }, true, false });
                for (size_t i = 0; i + 1 < roots.size(); ++i) {
                    const double mid = 0.5 * (roots[i] + roots[i + 1]);
                    if (positive_at(mid))
                        out.push_back({ Vec2{ roots[i], roots[i + 1] }, false, false });
                }
                if (positive_at(roots.back() + scale_t))
                    out.push_back({ Vec2{ roots.back(), cap }, false, true });
                return out;
            }

            /// Largest absolute coefficient of a polynomial.
            double PolyMaxAbs(const std::vector<double>& p) {
                double m = 0.0;
                for (double x : p) m = std::max(m, std::abs(x));
                return m;
            }

            /// Sum of absolute coefficients of a polynomial.
            double PolySumAbs(const std::vector<double>& p) {
                double s = 0.0;
                for (double x : p) s += std::abs(x);
                return s;
            }

            /// True when all coefficients of p are negligible against scale.
            bool PolyIsZero(const std::vector<double>& p, double scale) {
                return PolyMaxAbs(p) <= 1e-12 * std::max(scale, 1e-300);
            }

            /// Builds an origin and two orthonormal spanning directions for the
            /// hyperplane l·X = 0.
            bool PlaneBasis(const EVec4& l, EVec4& p0, EVec4& U, EVec4& V) {
                const EVec3 n(l(0), l(1), l(2));
                const double nn = n.squaredNorm();
                if (!(nn > 1e-24)) return false;
                const EVec3 p = -l(3) * n / nn;
                EVec3 u = (std::abs(n.x()) < 0.9) ? n.cross(EVec3::UnitX())
                                                  : n.cross(EVec3::UnitY());
                if (u.norm() < 1e-12) return false;
                u.normalize();
                EVec3 v = n.cross(u);
                if (v.norm() < 1e-12) return false;
                v.normalize();
                p0 = EVec4(p.x(), p.y(), p.z(), 1.0);
                U = EVec4(u.x(), u.y(), u.z(), 0.0);
                V = EVec4(v.x(), v.y(), v.z(), 0.0);
                return true;
            }

            /// Intersects the plane-section conic of M with parameterization
            /// X(u) = p0 + u·U + v(u)·V; emits one DL curve per valid
            /// discriminant interval and branch. sep_tol is the smallest
            /// branch separation (in v units, normalized scale) that the
            /// requested spatial tolerance can still resolve; closer branches
            /// are declared a double root.
            std::vector<DupontLazardCurve> MakePlaneConicCurves(
                const EVec4& plane, const EMat4& M, double sep_tol) {
                std::vector<DupontLazardCurve> curves;
                EVec4 p0, U, V;
                if (!PlaneBasis(plane, p0, U, V)) return curves;

                std::array<EVec4, 4> base_coefs{};
                std::array<EVec4, 4> dir_coefs{};
                for (auto& c : base_coefs) c.setZero();
                for (auto& c : dir_coefs) c.setZero();
                base_coefs[0] = p0;
                base_coefs[1] = U;
                dir_coefs[0] = V;

                auto a_poly = PolyBilinearForm(M, dir_coefs, dir_coefs);
                auto b_poly = math::PolyScale(PolyBilinearForm(M, base_coefs, dir_coefs), 2.0);
                auto c_poly = PolyBilinearForm(M, base_coefs, base_coefs);
                auto discr = math::PolySub(math::PolyMul(b_poly, b_poly),
                    math::PolyScale(math::PolyMul(a_poly, c_poly), 4.0));

                const double coeff_scale = std::max({ PolyMaxAbs(a_poly),
                    PolyMaxAbs(b_poly), PolyMaxAbs(c_poly), 1e-300 });
                const bool a_zero = PolyIsZero(a_poly, coeff_scale);
                const bool b_zero = PolyIsZero(b_poly, coeff_scale);
                if (a_zero && b_zero) return curves;

                // Double root iff the branches are unresolvable: the
                // discriminant is cancellation noise, or the branch
                // separation sqrt(D) / a_scale falls below the requested
                // tolerance. A clean tiny discriminant (for example a
                // constant positive one from a thin line pair) is NOT a
                // double root: both branches are exact products with no
                // cancellation, so the roots are computable to ~1e-15
                // relative accuracy.
                const double discr_max = PolyMaxAbs(discr);
                const double cancel_lhs =
                    PolySumAbs(b_poly) * PolySumAbs(b_poly) +
                    4.0 * PolySumAbs(a_poly) * PolySumAbs(c_poly);
                const double a_scale = std::max(PolyMaxAbs(a_poly), 1e-300);
                const double tau = std::max(1e-9, sep_tol);
                const double sep = std::sqrt(std::max(discr_max, 0.0)) / a_scale;
                // Cancellation floor. The discriminant is a difference of
                // comparable terms; the coefficients themselves can carry
                // internal cancellation from mixed-sign bilinear sums, so
                // the floor uses sums of absolute coefficients instead of
                // single maxima. A clean constant discriminant (for example
                // the -4*a*c of a thin line pair, where b == 0) sits far
                // above this floor and keeps both branches.
                const double sep_noise = std::sqrt(1e-14 * cancel_lhs) / a_scale;
                // Default: the representation-noise rule. The discriminant
                // is a difference of comparable terms, so a value at or
                // below 1e-12 of the coefficient scale can still be an
                // exact tangency rounded away; such branches merge into a
                // double root.
                // Exception: b identically zero and the discriminant a
                // strictly positive constant. Then the discriminant is the
                // clean product -4*a*c of input constants (no cancellation
                // anywhere), its relative accuracy is ~1e-15, and the
                // separation sqrt(discr)/a_scale is real geometry: the
                // branches stay separate unless they fall below the noise
                // floor or the requested tolerance. This keeps the two
                // lines of a thin cylinder section alive at scene scales
                // where the coefficient rule alone would collapse them
                // (BUG-0003).
                const bool b_exact_zero = (PolyMaxAbs(b_poly) == 0.0);
                const bool clean_const_positive = b_exact_zero &&
                    discr.size() == 1 && discr[0] > 0.0;
                const bool discr_zero = clean_const_positive
                    ? ((sep - sep_noise) > tau ? false : true)
                    : (sep <= 1e-6 * coeff_scale / a_scale);
                ParamKind kind = ParamKind::TwoBranches;
                std::vector<DomainInfo> domains;
                if (a_zero) {
                    kind = ParamKind::Linear;
                    domains = RootIntervals(b_poly);
                }
                else if (discr_zero) {
                    kind = ParamKind::DoubleRoot;
                    domains = RootIntervals(a_poly);
                }
                else {
                    domains = DiscriminantDomains(discr);
                }

                const int branches = (kind == ParamKind::TwoBranches) ? 2 : 1;
                for (const auto& d : domains) {
                    if (d.range[0] >= d.range[1]) continue;
                    for (int branch = 0; branch < branches; ++branch) {
                        DupontLazardCurve c;
                        c.base_coefs = base_coefs;
                        c.dir_coefs = dir_coefs;
                        c.a_poly = a_poly;
                        c.b_poly = b_poly;
                        c.c_poly = c_poly;
                        c.discr = discr;
                        c.u_domain = d.range;
                        c.is_positive_branch = (branch == 0);
                        c.kind = kind;
                        c.closed_conic =
                            (kind == ParamKind::TwoBranches && d.left_inf && d.right_inf);
                        c.P = EMat4::Identity();
                        curves.push_back(std::move(c));
                    }
                }
                return curves;
            }

            /// Builds DL curves from a degenerate (rank-1 or rank-2) pencil member:
            /// the member factors into planes, and each plane cut of the partner
            /// quadric yields conic pieces.
            std::vector<DupontLazardCurve> BuildCurvesFromPlaneMember(
                const PencilQuadricData& QR, const EMat4& S, const EMat4& T,
                double sep_tol) {
                std::vector<DupontLazardCurve> curves;
                if (QR.eigenvalues.size() != 4) return curves;

                double c = 0.0;
                const EMat4& M = MatricesProportional(QR.matrix, S, 1e-9, c) ? T : S;

                // Inertia (1,1): the member is a pair of planes. The indefinite
                // part (a·u)² - (b·v)² factors into l1 = a·u + b·v and
                // l2 = a·u - b·v with a = √λ+, b = √λ− over eigenvectors u, v;
                // each plane cut of the partner quadric is a conic.
                if (QR.inertia == InertiaType::Inertia11) {
                    const double ztol = std::max(QR.zero_tol, 1e-15);
                    int ip = -1, in = -1;
                    for (int i = 0; i < 4; ++i) {
                        if (QR.eigenvalues[i] > ztol && ip < 0) ip = i;
                        if (QR.eigenvalues[i] < -ztol && in < 0) in = i;
                    }
                    if (ip < 0 || in < 0) return curves;
                    const double a = std::sqrt(QR.eigenvalues[ip]);
                    const double b = std::sqrt(-QR.eigenvalues[in]);
                    const EVec4 u = QR.eigenvectors.col(ip);
                    const EVec4 v = QR.eigenvectors.col(in);
                    const EVec4 l1 = a * u + b * v;
                    const EVec4 l2 = a * u - b * v;
                    auto c1 = MakePlaneConicCurves(l1, M, sep_tol);
                    auto c2 = MakePlaneConicCurves(l2, M, sep_tol);
                    curves.insert(curves.end(), c1.begin(), c1.end());
                    curves.insert(curves.end(), c2.begin(), c2.end());
                }
                else if (QR.inertia == InertiaType::Inertia10) {
                    int idx = -1;
                    const double ztol = std::max(QR.zero_tol, 1e-15);
                    for (int i = 0; i < 4; ++i)
                        if (std::abs(QR.eigenvalues[i]) > ztol) { idx = i; break; }
                    if (idx < 0) return curves;
                    const double a = std::sqrt(std::abs(QR.eigenvalues[idx]));
                    const EVec4 l = a * QR.eigenvectors.col(idx);
                    curves = MakePlaneConicCurves(l, M, sep_tol);
                }
                return curves;
            }
}  // namespace

            /// Builds DL curves from a non-degenerate ruled pencil member: the
            /// member is parameterized canonically and the partner quadric M is
            /// pulled back to a quadratic condition in the ruling root v(u).
            /// sep_tol is the resolvable branch separation (see
            /// MakePlaneConicCurves).
            std::vector<DupontLazardCurve> BuildCurvesFromRuledQuadric(
                const PencilQuadricData& QR, const EMat4& S, const EMat4& T,
                double sep_tol)
            {
                std::vector<DupontLazardCurve> curves;

                std::array<EVec4, 4> base_coefs{}, dir_coefs{};
                EMat4 P;
                if (!BuildRuledQuadricParameterization(QR, base_coefs, dir_coefs, P)) return curves;

                // If the selected pencil member is proportional to S, substituting
                // into S gives the identity 0=0; substitute into T instead.
                double prop_c = 0.0;
                const EMat4& M = MatricesProportional(QR.matrix, S, 1e-9, prop_c) ? T : S;
                const EMat4 Sp = P.transpose() * M * P;
                auto a_poly = PolyBilinearForm(Sp, dir_coefs, dir_coefs);
                auto b_poly = math::PolyScale(PolyBilinearForm(Sp, base_coefs, dir_coefs), 2.0);
                auto c_poly = PolyBilinearForm(Sp, base_coefs, base_coefs);
                auto discr = math::PolySub(math::PolyMul(b_poly, b_poly),
                    math::PolyScale(math::PolyMul(a_poly, c_poly), 4.0));

                const double coeff_scale = std::max({ PolyMaxAbs(a_poly),
                    PolyMaxAbs(b_poly), PolyMaxAbs(c_poly), 1e-300 });
                const bool a_zero = PolyIsZero(a_poly, coeff_scale);
                const bool b_zero = PolyIsZero(b_poly, coeff_scale);

                if (a_zero && b_zero) {
                    // c == 0: S vanishes identically on Q_R (coincident surfaces
                    // or a shared component). c != 0: no real points.
                    return curves;
                }

                // Double-root decision: see MakePlaneConicCurves. The
                // branches must be unresolvable (cancellation noise or
                // sub-tolerance separation) to merge into one.
                const double discr_max = PolyMaxAbs(discr);
                const double cancel_lhs =
                    PolySumAbs(b_poly) * PolySumAbs(b_poly) +
                    4.0 * PolySumAbs(a_poly) * PolySumAbs(c_poly);
                const double a_scale = std::max(PolyMaxAbs(a_poly), 1e-300);
                const double tau = std::max(1e-9, sep_tol);
                const double sep = std::sqrt(std::max(discr_max, 0.0)) / a_scale;
                // Cancellation floor. The discriminant is a difference of
                // comparable terms; the coefficients themselves can carry
                // internal cancellation from mixed-sign bilinear sums, so
                // the floor uses sums of absolute coefficients instead of
                // single maxima. A clean constant discriminant (for example
                // the -4*a*c of a thin line pair, where b == 0) sits far
                // above this floor and keeps both branches.
                const double sep_noise = std::sqrt(1e-14 * cancel_lhs) / a_scale;
                // Default: the representation-noise rule. The discriminant
                // is a difference of comparable terms, so a value at or
                // below 1e-12 of the coefficient scale can still be an
                // exact tangency rounded away; such branches merge into a
                // double root.
                // Exception: b identically zero and the discriminant a
                // strictly positive constant. Then the discriminant is the
                // clean product -4*a*c of input constants (no cancellation
                // anywhere), its relative accuracy is ~1e-15, and the
                // separation sqrt(discr)/a_scale is real geometry: the
                // branches stay separate unless they fall below the noise
                // floor or the requested tolerance. This keeps the two
                // lines of a thin cylinder section alive at scene scales
                // where the coefficient rule alone would collapse them
                // (BUG-0003).
                const bool b_exact_zero = (PolyMaxAbs(b_poly) == 0.0);
                const bool clean_const_positive = b_exact_zero &&
                    discr.size() == 1 && discr[0] > 0.0;
                const bool discr_zero = clean_const_positive
                    ? ((sep - sep_noise) > tau ? false : true)
                    : (sep <= 1e-6 * coeff_scale / a_scale);
                ParamKind kind = ParamKind::TwoBranches;
                std::vector<DomainInfo> domains;
                if (a_zero) {
                    kind = ParamKind::Linear;
                    domains = RootIntervals(b_poly);
                }
                else if (discr_zero) {
                    kind = ParamKind::DoubleRoot;
                    domains = RootIntervals(a_poly);
                }
                else {
                    domains = DiscriminantDomains(discr);
                }

                const int branches = (kind == ParamKind::TwoBranches) ? 2 : 1;
                curves.reserve(domains.size() * static_cast<size_t>(branches));
                for (const auto& d : domains) {
                    if (d.range[0] >= d.range[1]) continue;
                    for (int branch = 0; branch < branches; ++branch) {
                        DupontLazardCurve c;
                        c.base_coefs = base_coefs;
                        c.dir_coefs = dir_coefs;
                        c.a_poly = a_poly;
                        c.b_poly = b_poly;
                        c.c_poly = c_poly;
                        c.discr = discr;
                        c.u_domain = d.range;
                        c.is_positive_branch = (branch == 0);
                        c.kind = kind;
                        c.closed_conic =
                            (kind == ParamKind::TwoBranches && d.left_inf && d.right_inf);
                        c.P = P;
                        curves.push_back(std::move(c));
                    }
                }
                return curves;
            }

namespace {
            // =============================================================================
            // Point and tangent evaluation
            // =============================================================================
            /// Evaluates Σ coefs[i]·u^i component-wise.
            EVec4 EvalPolyVec4(const std::array<EVec4, 4>& coefs, double u) {
                EVec4 r = EVec4::Zero();
                double up = 1.0;
                for (int i = 0; i < 4; ++i) { r += up * coefs[i]; up *= u; }
                return r;
            }
}  // namespace

            /// Point of a Dupont-Lazard curve at parameter u; returns false outside
            /// the domain, past a negative discriminant, or at degenerate weights.
            bool EvaluateDl3d(const DupontLazardCurve& curve, double u, Vec3& point) {
                const double eps = 1e-9 * (1.0 + std::abs(u));
                if (u < curve.u_domain[0] - eps || u > curve.u_domain[1] + eps) return false;

                const double a = math::HornerEval(curve.a_poly, u);
                const double b = math::HornerEval(curve.b_poly, u);
                const double c = math::HornerEval(curve.c_poly, u);
                double D = math::HornerEval(curve.discr, u);

                const double scale = std::max({ std::abs(a), std::abs(b), std::abs(c), 1e-300 });
                if (D < 0.0) {
                    if (D < -1e-10 * scale * scale) return false;
                    D = 0.0;
                }

                double v = 0.0;
                if (curve.kind == ParamKind::DoubleRoot) {
                    if (std::abs(a) <= 1e-14 * scale) return false;
                    v = -b / (2.0 * a);
                }
                else if (curve.kind == ParamKind::Linear) {
                    if (std::abs(b) <= 1e-14 * scale) return false;
                    v = -c / b;
                }
                else if (std::abs(a) <= 1e-12 * scale && std::abs(b) > 1e-12 * scale) {
                    // Linear regime: a is negligible and b is significant. The
                    // b = 0 case never reaches this branch: the root
                    // v = +-sqrt(-c/a) is handled by the stable branch below.
                    v = -c / b;
                }
                else {
                    // Numerically stable formula without catastrophic cancellation.
                    const double sq = std::sqrt(D);
                    const double q = -0.5 * (b + ((b >= 0.0) ? sq : -sq));
                    double v_plus, v_minus;
                    if (std::abs(q) > 1e-300) {
                        const double r1 = q / a;
                        const double r2 = c / q;
                        if (b >= 0.0) { v_minus = r1; v_plus = r2; }
                        else { v_plus = r1; v_minus = r2; }
                    }
                    else {
                        v_plus = v_minus = -b / (2.0 * a);
                    }
                    v = curve.is_positive_branch ? v_plus : v_minus;
                }
                if (!std::isfinite(v)) return false;

                const EVec4 X0 = EvalPolyVec4(curve.base_coefs, u);
                const EVec4 X1 = EvalPolyVec4(curve.dir_coefs, u);

                // Runaway limiter along the ruling near a degeneration: when
                // |v|·|X1| exceeds |X0| by orders of magnitude the v-root has
                // escaped to a spurious far-away point, so the sample is rejected.
                const double m0 = std::max(X0.cwiseAbs().maxCoeff(), 1e-300);
                const double m1 = X1.cwiseAbs().maxCoeff();
                if (std::abs(v) * m1 > 1e6 * m0) return false;

                const EVec4 X = X0 + v * X1;
                const EVec4 Xw = curve.P * X;
                const double wscale = std::max(Xw.cwiseAbs().maxCoeff(), 1e-300);
                if (std::abs(Xw(3)) < 1e-14 * wscale) return false;

                point = { Xw(0) / Xw(3), Xw(1) / Xw(3), Xw(2) / Xw(3) };
                return std::isfinite(point[0]) && std::isfinite(point[1]) && std::isfinite(point[2]);
            }

namespace {
            /// Derivative of a polynomial evaluated by Horner's scheme.
            double PolyEvalDeriv(const std::vector<double>& c, double u) {
                if (c.size() < 2) return 0.0;
                double p = 0.0;
                for (int i = static_cast<int>(c.size()) - 1; i >= 1; --i)
                    p = p * u + static_cast<double>(i) * c[static_cast<size_t>(i)];
                return p;
            }

            /// Derivative d/du Σ coefs[i]·u^i.
            EVec4 EvalPolyVec4Deriv(const std::array<EVec4, 4>& coefs, double u) {
                EVec4 r = EVec4::Zero();
                double up = 1.0;
                for (int i = 1; i < 4; ++i) {
                    r += static_cast<double>(i) * up * coefs[i];
                    up *= u;
                }
                return r;
            }

            /// Tangent at a branch point of a TwoBranches curve: at a simple
            /// discriminant root the branch satisfies v - v0 ~ C*sqrt(u - u0),
            /// so the space curve leaves the root along the ruling X1(u0).
            /// A one-sided secant validates the ruling and fixes the
            /// orientation along increasing u; the secant direction itself
            /// covers degenerate rulings and roots of multiplicity above one.
            bool DlRulingTangent(const DupontLazardCurve& c, double u,
                double v0, Vec3& tangent) {
                const EVec4 X0 = EvalPolyVec4(c.base_coefs, u);
                const EVec4 X1 = EvalPolyVec4(c.dir_coefs, u);
                const EVec4 Y0 = c.P * (X0 + v0 * X1);
                const EVec4 Y1 = c.P * X1;
                const double w = Y0(3);
                const double wscale = std::max(Y0.cwiseAbs().maxCoeff(), 1e-300);
                Vec3 d{};
                bool have_ruling = false;
                if (std::abs(w) >= 1e-14 * wscale) {
                    const double n1 = Y1(3);
                    const Vec3 num{ Y1(0) * w - Y0(0) * n1,
                                    Y1(1) * w - Y0(1) * n1,
                                    Y1(2) * w - Y0(2) * n1 };
                    const double mag = Vlen(num);
                    const double s1 = Vlen(Vec3{ Y1(0) * w, Y1(1) * w, Y1(2) * w });
                    const double s0 = std::abs(n1) * Vlen(Vec3{ Y0(0), Y0(1), Y0(2) });
                    if (mag > 1e-12 * (s1 + s0)) {
                        d = { num[0] / mag, num[1] / mag, num[2] / mag };
                        have_ruling = true;
                    }
                }
                Vec3 p0;
                if (!EvaluateDl3d(c, u, p0)) return false;
                const double h = 1e-6 * (c.u_domain[1] - c.u_domain[0]);
                Vec3 sec{};
                bool sec_up = false;
                bool have_sec = false;
                for (const double s : { 1.0, -1.0 }) {
                    const double up = u + s * h;
                    if (up < c.u_domain[0] || up > c.u_domain[1]) continue;
                    Vec3 p1;
                    if (!EvaluateDl3d(c, up, p1)) continue;
                    const Vec3 dv = Vsub(p1, p0);
                    const double m = Vlen(dv);
                    if (m <= 0.0) continue;
                    sec = { dv[0] / m, dv[1] / m, dv[2] / m };
                    sec_up = s > 0.0;
                    have_sec = true;
                    break;
                }
                if (!have_sec) return false;
                if (have_ruling && std::abs(Vdot(d, sec)) >= 1.0 - 1e-3) {
                    tangent = (Vdot(d, sec) > 0.0) == sec_up
                        ? d : Vec3{ -d[0], -d[1], -d[2] };
                    return true;
                }
                tangent = sec_up ? sec : Vec3{ -sec[0], -sec[1], -sec[2] };
                return true;
            }
}  // namespace

            /// Unit tangent d/du of a Dupont-Lazard curve at u, via the implicit
            /// derivative dv/du of the ruling root; false near degeneracies.
            bool EvaluateDlTangent(const DupontLazardCurve& curve, double u, Vec3& tangent) {
                const double eps = 1e-9 * (1.0 + std::abs(u));
                if (u < curve.u_domain[0] - eps || u > curve.u_domain[1] + eps) return false;

                const double a = math::HornerEval(curve.a_poly, u);
                const double b = math::HornerEval(curve.b_poly, u);
                const double c = math::HornerEval(curve.c_poly, u);
                const double da = PolyEvalDeriv(curve.a_poly, u);
                const double db = PolyEvalDeriv(curve.b_poly, u);
                const double dc = PolyEvalDeriv(curve.c_poly, u);
                double D = math::HornerEval(curve.discr, u);
                const double scale = std::max({ std::abs(a), std::abs(b), std::abs(c), 1e-300 });
                if (D < 0.0) {
                    if (D < -1e-12 * scale * scale) return false;
                    D = 0.0;
                }

                double v = 0.0;
                double dv = 0.0;
                bool ok = true;
                if (curve.kind == ParamKind::DoubleRoot) {
                    if (std::abs(a) <= 1e-14 * scale) ok = false;
                    else {
                        v = -b / (2.0 * a);
                        dv = -(db * a - b * da) / (2.0 * a * a);
                    }
                }
                else if (curve.kind == ParamKind::Linear) {
                    if (std::abs(b) <= 1e-14 * scale) ok = false;
                    else {
                        v = -c / b;
                        dv = -(dc * b - c * db) / (b * b);
                    }
                }
                else if (std::abs(a) <= 1e-12 * scale && std::abs(b) > 1e-12 * scale) {
                    v = -c / b;
                    dv = -(dc * b - c * db) / (b * b);
                }
                else {
                    const double sq = std::sqrt(D);
                    const double q = -0.5 * (b + ((b >= 0.0) ? sq : -sq));
                    double v_plus, v_minus;
                    if (std::abs(q) > 1e-300) {
                        const double r1 = q / a;
                        const double r2 = c / q;
                        if (b >= 0.0) { v_minus = r1; v_plus = r2; }
                        else { v_plus = r1; v_minus = r2; }
                    }
                    else {
                        v_plus = v_minus = -b / (2.0 * a);
                    }
                    v = curve.is_positive_branch ? v_plus : v_minus;
                    const double denom = 2.0 * a * v + b;
                    if (std::abs(denom) <= 1e-14 * scale) {
                        // Branch point (D = 0, a domain edge): the branch
                        // satisfies v - v0 ~ C*sqrt(u - u0), so it leaves the
                        // root along the ruling X1(u0). The double-root formula
                        // is the fold-locus slope, wrong in general; it stays
                        // only as the last resort when both the ruling and the
                        // secant degenerate.
                        if (std::abs(a) <= 1e-14 * scale) return false;
                        if (DlRulingTangent(curve, u, v, tangent)) return true;
                        v = -b / (2.0 * a);
                        dv = -(db * a - b * da) / (2.0 * a * a);
                    }
                    else {
                        dv = -(da * v * v + db * v + dc) / denom;
                    }
                }
                if (!ok || !std::isfinite(v) || !std::isfinite(dv)) return false;

                const EVec4 X0 = EvalPolyVec4(curve.base_coefs, u);
                const EVec4 X1 = EvalPolyVec4(curve.dir_coefs, u);
                const EVec4 dX0 = EvalPolyVec4Deriv(curve.base_coefs, u);
                const EVec4 dX1 = EvalPolyVec4Deriv(curve.dir_coefs, u);
                const EVec4 X = X0 + v * X1;
                const EVec4 dX = dX0 + dv * X1 + v * dX1;

                const EVec4 Xw = curve.P * X;
                const EVec4 dXw = curve.P * dX;
                const double w = Xw(3);
                const double wscale = std::max(Xw.cwiseAbs().maxCoeff(), 1e-300);
                if (std::abs(w) < 1e-14 * wscale) return false;
                const double inv_w2 = 1.0 / (w * w);
                Vec3 d{ (dXw(0) * w - Xw(0) * dXw(3)) * inv_w2,
                        (dXw(1) * w - Xw(1) * dXw(3)) * inv_w2,
                        (dXw(2) * w - Xw(2) * dXw(3)) * inv_w2 };
                const double m = Vlen(d);
                if (m < 1e-300) return false;
                tangent = { d[0] / m, d[1] / m, d[2] / m };
                return true;
            }

            // =============================================================================
            // Denormalization
            // =============================================================================
            /// Maps a point from normalized space back to world space.
            Vec3 DenormalizePoint(const Vec3& p, const NormalizationData& norm) { return norm.ToWorld(p); }

            /// Re-normalizes a direction vector to unit length.
            Vec3 DenormalizeDirection(const Vec3& d) {
                const double m = Vlen(d);
                if (m < 1e-300) return d;
                return Vec3{ d[0] / m, d[1] / m, d[2] / m };
            }

            /// Maps sample points to world space and re-normalizes tangents.
            void DenormalizeSampled(SampledCurveData& data, const NormalizationData& norm) {
                if (!norm.applied) return;
                for (auto& p : data.points) p = DenormalizePoint(p, norm);
                for (auto& t : data.tangents) t = DenormalizeDirection(t);
            }

namespace {
            /// Converts one trimmed piece geometry from normalized coordinates to
            /// world coordinates, per geometry variant.
            void DenormalizeGeometry(CurveGeometry& g, const NormalizationData& norm) {
                if (!norm.applied) return;
                std::visit([&](auto& a) {
                    using T = std::decay_t<decltype(a)>;
                    if constexpr (std::is_same_v<T, SampledCurveData>) {
                        DenormalizeSampled(a, norm);
                    }
                    else if constexpr (std::is_same_v<T, LineData>) {
                        a.origin = DenormalizePoint(a.origin, norm);
                        a.direction = DenormalizeDirection(a.direction);
                    }
                    else if constexpr (std::is_same_v<T, CircleData>) {
                        a.center = DenormalizePoint(a.center, norm);
                        a.normal = DenormalizeDirection(a.normal);
                        a.axis_x = DenormalizeDirection(a.axis_x);
                        a.radius /= norm.scale;
                    }
                    else if constexpr (std::is_same_v<T, EllipseData>) {
                        a.center = DenormalizePoint(a.center, norm);
                        a.axis_x = DenormalizeDirection(a.axis_x);
                        a.axis_y = DenormalizeDirection(a.axis_y);
                        a.radius_x /= norm.scale;
                        a.radius_y /= norm.scale;
                    }
                    else if constexpr (std::is_same_v<T, ParabolaData>) {
                        a.origin = DenormalizePoint(a.origin, norm);
                        a.axis_x = DenormalizeDirection(a.axis_x);
                        a.axis_y = DenormalizeDirection(a.axis_y);
                        a.a /= norm.scale;
                    }
                    else if constexpr (std::is_same_v<T, HyperbolaData>) {
                        a.center = DenormalizePoint(a.center, norm);
                        a.axis_x = DenormalizeDirection(a.axis_x);
                        a.axis_y = DenormalizeDirection(a.axis_y);
                        a.a /= norm.scale;
                        a.b /= norm.scale;
                    }
                    else if constexpr (std::is_same_v<T, RawLevinCurve>) {
                        // Raw control matrices live in normalized homogeneous
                        // coordinates. Since x_world = x_norm / scale + translation,
                        // the left-multiplied denormalizer D carries
                        // D(3,3) = scale and D(i,3) = translation[i] * scale.
                        EMat4 D = EMat4::Identity();
                        D(3, 3) = norm.scale;
                        D(0, 3) = norm.translation[0] * norm.scale;
                        D(1, 3) = norm.translation[1] * norm.scale;
                        D(2, 3) = norm.translation[2] * norm.scale;
                        a.C1 = ToMat4(D * ToEigen(a.C1));
                        a.C2 = ToMat4(D * ToEigen(a.C2));
                    }
                    }, g);
            }
}  // namespace

            /// Denormalizes the geometry of every trimmed piece.
            void DenormalizeCurves(
                std::vector<std::pair<DupontLazardCurve, std::vector<TrimmedCurve>>>& curves,
                const NormalizationData& norm)
            {
                if (!norm.applied) return;
                for (auto& item : curves)
                    for (auto& tc : item.second)
                        DenormalizeGeometry(tc.geometry, norm);
            }

            // =============================================================================
            // World context: trimming, recognition, and parameterization in world space
            // =============================================================================
            struct WorldCtx {
                const IntersectionInput* in = nullptr;
                const NormalizationData* norm = nullptr;
                EMat4 S_norm = EMat4::Zero();
                EMat4 T_norm = EMat4::Zero();
                double geom_tol = 1e-9;
                double abs_tol = 0.0;
                double rel_tol = 1e-8;
                double l_ref = 1.0;
                double uv_v_tol = 1e-9;
            };

namespace {
            /// Evaluates a DL curve point at u and maps it to world coordinates.
            bool EvalWorld(const DupontLazardCurve& c, double u, const WorldCtx& w, Vec3& p) {
                Vec3 q;
                if (!EvaluateDl3d(c, u, q)) return false;
                p = DenormalizePoint(q, *w.norm);
                return true;
            }

            /// Geometric error |F| / |grad F| in matrix coordinates.
            double QuadricGeomError(const EMat4& M, const Vec3& p) {
                const long double x = p[0], y = p[1], z = p[2];
                const long double a00 = M(0, 0), a01 = M(0, 1), a02 = M(0, 2);
                const long double a11 = M(1, 1), a12 = M(1, 2), a22 = M(2, 2);
                const long double b0 = M(0, 3), b1 = M(1, 3), b2 = M(2, 3);
                const long double c = M(3, 3);
                const long double f = a00 * x * x + a11 * y * y + a22 * z * z
                    + 2.0L * (a01 * x * y + a02 * x * z + a12 * y * z)
                    + 2.0L * (b0 * x + b1 * y + b2 * z) + c;
                const long double gx = 2.0L * (a00 * x + a01 * y + a02 * z + b0);
                const long double gy = 2.0L * (a01 * x + a11 * y + a12 * z + b1);
                const long double gz = 2.0L * (a02 * x + a12 * y + a22 * z + b2);
                const long double gm = std::sqrt(gx * gx + gy * gy + gz * gz);
                if (!(gm > 0.0L)) return std::numeric_limits<double>::infinity();
                return static_cast<double>(std::abs(f) / gm);
            }

            /// Scale-normalized algebraic residual X^T M X at point p.
            double QuadricAlgebraicResidual(const EMat4& M, const Vec3& p) {
                const long double x = p[0], y = p[1], z = p[2];
                long double f = 0.0L;
                const long double X[4] = { x, y, z, 1.0L };
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j)
                        f += X[i] * static_cast<long double>(M(i, j)) * X[j];
                const long double den = std::max(static_cast<long double>(M.cwiseAbs().maxCoeff()),
                    1e-300L) * std::max(1.0L, x * x + y * y + z * z);
                return static_cast<double>(std::abs(f) / den);
            }

            /// Geometric error on BOTH quadrics in world units.
            bool ResidualOk(const Vec3& p, const WorldCtx& w) {
                const Vec3 pn = w.norm->ToNormalized(p);
                const double inv_scale = (w.norm->scale > 0.0) ? (1.0 / w.norm->scale) : 1.0;
                const double eS = QuadricGeomError(w.S_norm, pn) * inv_scale;
                const double eT = QuadricGeomError(w.T_norm, pn) * inv_scale;
                return (eS <= w.geom_tol) && (eT <= w.geom_tol);
            }

            /// True when the world point maps into the trimmed UV domain of both
            /// surfaces, using per-surface UV tolerances.
            bool InsideUv(const Vec3& p, const WorldCtx& w) {
                constexpr double kHalfPi = 1.57079632679489661923132169163975;
                auto contains = [&](const QuadricSurface& s, const UVDomain& d,
                    const Vec2& uv) {
                    const double u = UVDomain::wrap(uv[0], d.u_range, d.u_periodic);
                    const double v = UVDomain::wrap(uv[1], d.v_range, d.v_periodic);
                    double u_tol = 0.0;
                    double v_tol = 0.0;
                    UvPointTolerances(s, p, w.uv_v_tol, u_tol, v_tol);
                    bool u_ok = (u >= d.u_range[0] - u_tol) && (u <= d.u_range[1] + u_tol);
                    const bool v_ok = (v >= d.v_range[0] - v_tol) && (v <= d.v_range[1] + v_tol);
                    // Sphere poles: at |v| ≈ π/2 every u maps to the same point,
                    // so u carries no information and only v is range-checked.
                    if (s.type == SurfaceType::Sphere &&
                        std::abs(std::abs(uv[1]) - kHalfPi) <= v_tol) {
                        u_ok = true;
                    }
                    // Cone apex: axial and radial offsets within tol collapse to
                    // the apex, where u is undefined; accept any u there.
                    if (s.type == SurfaceType::Cone) {
                        const Vec3 rel{ p[0] - s.frame.origin[0], p[1] - s.frame.origin[1],
                                        p[2] - s.frame.origin[2] };
                        const double z = rel[0] * s.frame.axis_z[0] + rel[1] * s.frame.axis_z[1]
                            + rel[2] * s.frame.axis_z[2];
                        const double radial = std::sqrt(std::max(0.0,
                            rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2] - z * z));
                        if (std::abs(z) <= w.uv_v_tol && radial <= w.uv_v_tol) u_ok = true;
                    }
                    return u_ok && v_ok;
                };
                return contains(w.in->surface1, w.in->uv1,
                           trimming::SurfaceToUv(w.in->surface1, p)) &&
                       contains(w.in->surface2, w.in->uv2,
                           trimming::SurfaceToUv(w.in->surface2, p));
            }

            /// Sample acceptance: finite world point, residual within geom_tol on
            /// both quadrics, and (when trim) containment in both UV domains.
            bool Accepted(const DupontLazardCurve& c, double u, const WorldCtx& w, bool trim) {
                Vec3 p;
                if (!EvalWorld(c, u, w, p)) return false;
                if (!ResidualOk(p, w)) return false;
                if (trim && !InsideUv(p, w)) return false;
                return true;
            }

            // =============================================================================
            // Sampling (points produced directly in world coordinates)
            // =============================================================================
            /// Maps s in [0,1] onto the curve u-domain; uses a tan-based
            /// reparameterization for (semi-)infinite domains.
            double MapParam(const DupontLazardCurve& c, double s) {
                const double u0 = c.u_domain[0], u1 = c.u_domain[1];
                // Bounded domains interpolate linearly. Unbounded domains use
                // u = tan(0.5*(atan(u0) + s*(t1-t0))), spreading samples evenly
                // in the angle instead of clustering them near the tan
                // asymptote. The |u| < 50 threshold keeps moderate domains
                // linear: past it double loses resolution near the asymptote,
                // and only the tan map resolves the far tail.
                if (std::abs(u0) < 50.0 && std::abs(u1) < 50.0) return u0 + s * (u1 - u0);
                const double t0 = 2.0 * std::atan(u0);
                const double t1 = 2.0 * std::atan(u1);
                const double u = std::tan(0.5 * (t0 + s * (t1 - t0)));
                return std::min(std::max(u, u0), u1);
            }
}  // namespace

            struct Samples {
                std::vector<double> u;
                std::vector<Vec3> p;
                std::vector<Vec3> t;
            };

namespace {
            /// Appends one world-space sample (with optional tangent) when the
            /// parameter is within the cap and evaluation succeeds.
            void PushSample(const DupontLazardCurve& c, double u, const WorldCtx& w,
                bool with_tangents, Samples& s) {
                if (std::abs(u) > kUCap * 10.0) return;
                Vec3 p;
                if (!EvalWorld(c, u, w, p)) return;
                Vec3 t{ 0.0, 0.0, 0.0 };
                if (with_tangents) {
                    Vec3 tn;
                    if (EvaluateDlTangent(c, u, tn)) t = DenormalizeDirection(tn);
                }
                s.u.push_back(u); s.p.push_back(p); s.t.push_back(t);
            }

            /// Uniformly samples the curve, then adaptively refines segments that
            /// deviate, stretch, or turn too much, up to sample_max_count points.
            Samples SampleCurve(const DupontLazardCurve& c, const WorldCtx& w, const SolverConfig& cfg) {
                Samples s;
                const int n = std::max(2, cfg.sample_min_count);
                s.u.reserve(n); s.p.reserve(n); s.t.reserve(n);
                for (int i = 0; i < n; ++i)
                    PushSample(c, MapParam(c, static_cast<double>(i) / (n - 1)), w, cfg.sample_with_tangents, s);
                if (s.p.size() < 2) return s;

                Vec3 lo = s.p.front(), hi = s.p.front();
                for (const auto& p : s.p)
                    for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], p[k]); hi[k] = std::max(hi[k], p[k]); }
                const double diag = Vdist(lo, hi);
                const double target_tol = (cfg.absolute_tolerance > 0.0)
                    ? cfg.absolute_tolerance : cfg.relative_tolerance * std::max(diag, 1e-12);
                // dev_tol bounds the chord-vs-curve sagitta: 0.25 of the target
                // tolerance, floored by diag*1e-12 so the refiner never chases
                // deviations below double rounding noise. A segment is split
                // when its midpoint strays past dev_tol, when it spans more
                // than 5% of the bbox diagonal (sparsification guard), or when
                // the tangent turns past sample_angle_tolerance. 16 passes cap
                // the refinement cost at O(16 * max_total).
                const double dev_tol = std::max(0.25 * target_tol, diag * 1e-12);
                const int max_total = std::max(n, cfg.sample_max_count);

                for (int pass = 0; pass < 16; ++pass) {
                    if (static_cast<int>(s.p.size()) >= max_total) break;
                    Samples out;
                    out.u.push_back(s.u.front()); out.p.push_back(s.p.front()); out.t.push_back(s.t.front());
                    bool refined = false;
                    int insert_budget = max_total - static_cast<int>(s.p.size());
                    for (size_t i = 1; i < s.p.size(); ++i) {
                        const double um = 0.5 * (s.u[i - 1] + s.u[i]);
                        Vec3 pm;
                        bool need = (Vdist(s.p[i - 1], s.p[i]) > diag * 0.05);
                        Vec3 ta, tb;
                        if (EvaluateDlTangent(c, s.u[i - 1], ta) &&
                            EvaluateDlTangent(c, s.u[i], tb)) {
                            const double dot = std::clamp(Vdot(ta, tb), -1.0, 1.0);
                            if (std::acos(dot) > cfg.sample_angle_tolerance) need = true;
                        }
                        if (EvalWorld(c, um, w, pm)) {
                            const Vec3 mid{ 0.5 * (s.p[i - 1][0] + s.p[i][0]),
                                            0.5 * (s.p[i - 1][1] + s.p[i][1]),
                                            0.5 * (s.p[i - 1][2] + s.p[i][2]) };
                            if (Vdist(pm, mid) > dev_tol) need = true;
                            if (need && insert_budget > 0) {
                                --insert_budget;
                                Vec3 tm{ 0.0, 0.0, 0.0 };
                                if (cfg.sample_with_tangents) {
                                    Vec3 tn;
                                    if (EvaluateDlTangent(c, um, tn)) tm = DenormalizeDirection(tn);
                                }
                                out.u.push_back(um); out.p.push_back(pm); out.t.push_back(tm);
                                refined = true;
                            }
                        }
                        out.u.push_back(s.u[i]); out.p.push_back(s.p[i]); out.t.push_back(s.t[i]);
                    }
                    s = std::move(out);
                    if (!refined) break;
                }
                return s;
            }

            // =============================================================================
            // PARAMETERIZATION: natural arc length in world units
            // =============================================================================
            /// Total chord length of a polyline.
            double PolylineLength(const std::vector<Vec3>& p) {
                double L = 0.0;
                for (size_t i = 1; i < p.size(); ++i) L += Vdist(p[i - 1], p[i]);
                return L;
            }

            /// Diagonal of the bounding box of a point set.
            double BboxDiag(const std::vector<Vec3>& p) {
                if (p.empty()) return 0.0;
                Vec3 lo = p.front(), hi = p.front();
                for (const auto& q : p)
                    for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], q[k]); hi[k] = std::max(hi[k], q[k]); }
                return Vdist(lo, hi);
            }

            /// Total length including the closing segment (for periodic pieces).
            double FullLength(const SampledCurveData& d) {
                double L = PolylineLength(d.points);
                if (d.is_periodic && d.points.size() > 2)
                    L += Vdist(d.points.back(), d.points.front());
                return L;
            }

            /// Packs points and tangents into SampledCurveData with cumulative
            /// world arc-length parameters.
            SampledCurveData MakeSampled(const std::vector<Vec3>& ps,
                const std::vector<Vec3>& ts,
                bool with_tangents,
                bool closed) {
                SampledCurveData d;
                d.points = ps;
                if (with_tangents && ts.size() == ps.size()) d.tangents = ts;
                d.is_periodic = closed;
                d.parameters.assign(ps.size(), 0.0);
                double acc = 0.0;
                for (size_t i = 1; i < ps.size(); ++i) {
                    acc += Vdist(ps[i - 1], ps[i]);
                    d.parameters[i] = acc;      // world units, not normalized
                }
                return d;
            }
}  // namespace

            // =============================================================================
            // UV trimming
            // =============================================================================

namespace {
            /// Bisection to the trim boundary that returns the validated side u_in
            /// rather than the midpoint: after 60 iterations u_out and u_in are
            /// adjacent doubles whose midpoint can round to the invalid side and
            /// yield a point off the surfaces.
            double BisectBoundary(const DupontLazardCurve& c, double u_out, double u_in,
                const WorldCtx& w) {
                if (!Accepted(c, u_in, w, true)) return u_in;
                for (int it = 0; it < 60; ++it) {
                    const double m = 0.5 * (u_out + u_in);
                    if (m == u_out || m == u_in) break;      // machine resolution reached
                    if (Accepted(c, m, w, true)) u_in = m; else u_out = m;
                }
                return u_in;
            }

            SampledCurveData ConcatPieces(const SampledCurveData& a,
                const SampledCurveData& b, bool closed, double ct);

            /// Samples the pole arc of a closed conic beyond the domain cap:
            /// the tan-like parameter keeps converging to the pole, so points
            /// at |u| = 2^k * |from| bridge the unsampled arc. Each point must
            /// pass the residual and UV gates; sampling stops at the first
            /// rejected point. Points run from |from| toward the pole.
            std::vector<Vec3> PoleTail(const DupontLazardCurve& c, double from_u,
                const WorldCtx& w, const SolverConfig& cfg, std::vector<Vec3>* tangents) {
                std::vector<Vec3> pts;
                DupontLazardCurve ext = c;
                const double cap = std::abs(c.u_domain[1]);
                ext.u_domain = { -cap * 2097152.0, cap * 2097152.0 };
                const int sign = (from_u >= 0.0) ? 1 : -1;
                double u = std::abs(from_u);
                for (int k = 0; k < 20; ++k) {
                    u *= 2.0;
                    Vec3 p;
                    if (!EvalWorld(ext, sign * u, w, p)) break;
                    if (!ResidualOk(p, w) || !InsideUv(p, w)) break;
                    pts.push_back(p);
                    if (tangents != nullptr) {
                        Vec3 tn{ 0.0, 0.0, 0.0 };
                        if (cfg.sample_with_tangents && EvaluateDlTangent(ext, sign * u, tn))
                            tangents->push_back(DenormalizeDirection(tn));
                        else
                            tangents->push_back(Vec3{ 0.0, 0.0, 0.0 });
                    }
                }
                return pts;
            }

            /// Splits the samples into maximal UV-valid runs, adding fully
            /// validated boundary points at both ends of each run.
            std::vector<SampledCurveData> SplitByUv(const DupontLazardCurve& c, const Samples& s,
                const WorldCtx& w, const SolverConfig& cfg) {
                std::vector<SampledCurveData> out;
                if (s.p.size() < 2) return out;

                std::vector<char> ok(s.p.size(), 0);
                int nok = 0;
                for (size_t i = 0; i < s.p.size(); ++i) { ok[i] = (ResidualOk(s.p[i], w) && InsideUv(s.p[i], w)) ? 1 : 0; nok += ok[i]; }

                const double dup_tol = std::max(1e-12, w.geom_tol * 0.1);

                size_t i = 0;
                bool first_touch = false;
                bool last_touch = false;
                while (i < s.p.size()) {
                    if (!ok[i]) { ++i; continue; }
                    size_t j = i;
                    while (j + 1 < s.p.size() && ok[j + 1]) ++j;

                    std::vector<Vec3> ps, ts;

                    // Left run boundary: bisect to the domain edge and admit
                    // the point only after full validation (residual + UV).
                    if (i > 0) {
                        const double ua = BisectBoundary(c, s.u[i - 1], s.u[i], w);
                        Vec3 pa;
                        if (EvalWorld(c, ua, w, pa) && ResidualOk(pa, w) && InsideUv(pa, w)
                            && Vdist(pa, s.p[i]) > dup_tol) {
                            Vec3 ta{ 0.0, 0.0, 0.0 };
                            if (cfg.sample_with_tangents) {
                                Vec3 tn; if (EvaluateDlTangent(c, ua, tn)) ta = DenormalizeDirection(tn);
                            }
                            ps.push_back(pa); ts.push_back(ta);
                        }
                    }

                    for (size_t k = i; k <= j; ++k) { ps.push_back(s.p[k]); ts.push_back(s.t[k]); }

                    // Right run boundary: same validated bisection as on the left.
                    if (j + 1 < s.p.size()) {
                        const double ub = BisectBoundary(c, s.u[j + 1], s.u[j], w);
                        Vec3 pb;
                        if (EvalWorld(c, ub, w, pb) && ResidualOk(pb, w) && InsideUv(pb, w)
                            && Vdist(pb, s.p[j]) > dup_tol) {
                            Vec3 tb{ 0.0, 0.0, 0.0 };
                            if (cfg.sample_with_tangents) {
                                Vec3 tn; if (EvaluateDlTangent(c, ub, tn)) tb = DenormalizeDirection(tn);
                            }
                            ps.push_back(pb); ts.push_back(tb);
                        }
                    }

                    if (ps.size() >= 2)
                        out.push_back(MakeSampled(ps, ts, cfg.sample_with_tangents, false));
                    if (i == 0) first_touch = true;
                    if (j + 1 == s.p.size()) last_touch = true;
                    i = j + 1;
                }

                // A closed conic (constant positive discriminant) has a
                // tan-like parameter: its domain ends are adjacent on the
                // curve, and the finite domain cap leaves an unsampled arc
                // around the pole. When the UV band contains that pole, the
                // band split yields a run touching each domain end; those
                // runs are neighbors on the curve and join into one arc.
                // The pole arc itself is resampled: points at |u| beyond the
                // cap converge to the pole, so the seam stays on the curve
                // instead of a long chord that would hide real arc length
                // and block duplicate detection (BUG-0013).
                if (c.closed_conic && out.size() >= 2 && first_touch && last_touch) {
                    std::vector<Vec3> tail_p, tail_m, tns_p, tns_m;
                    const bool with_t =
                        cfg.sample_with_tangents && !out.front().tangents.empty();
                    tail_p = PoleTail(c, c.u_domain[1], w, cfg,
                        with_t ? &tns_p : static_cast<std::vector<Vec3>*>(nullptr));
                    tail_m = PoleTail(c, c.u_domain[0], w, cfg,
                        with_t ? &tns_m : static_cast<std::vector<Vec3>*>(nullptr));
                    std::vector<Vec3> ps = out.back().points;
                    std::vector<Vec3> ts = out.back().tangents;
                    ps.insert(ps.end(), tail_p.begin(), tail_p.end());
                    ts.insert(ts.end(), tns_p.begin(), tns_p.end());
                    for (size_t k = tail_m.size(); k-- > 0; ) {
                        ps.push_back(tail_m[k]);
                        ts.push_back(with_t ? tns_m[k] : Vec3{ 0.0, 0.0, 0.0 });
                    }
                    ps.insert(ps.end(), out.front().points.begin(), out.front().points.end());
                    ts.insert(ts.end(), out.front().tangents.begin(), out.front().tangents.end());
                    out.front() = MakeSampled(ps, ts, with_t, false);
                    out.pop_back();
                }
                return out;
            }

            // =============================================================================
            // Duplicate cleanup and closure
            // =============================================================================
            /// Drops near-duplicate points and reclassifies the piece as closed
            /// when its endpoint gap is within close_tol.
            void CleanupAndClose(SampledCurveData& d, double geom_tol) {
                if (d.points.size() < 2) return;
                const double diag0 = BboxDiag(d.points);
                // dup_tol merges repeated samples of one point: an absolute
                // 1e-12 floor, else a 1e-9 share of the piece diagonal. The end
                // gap declares closure under 10*geom_tol; the scale*1e-11 floor
                // treats sub-noise gaps as closed even for very tight requests.
                const double dup_tol = std::max(1e-12, diag0 * 1e-9);

                std::vector<Vec3> P, T;
                P.push_back(d.points[0]);
                if (!d.tangents.empty()) T.push_back(d.tangents[0]);
                for (size_t i = 1; i < d.points.size(); ++i) {
                    if (Vdist(d.points[i], P.back()) <= dup_tol) continue;
                    P.push_back(d.points[i]);
                    if (!d.tangents.empty()) T.push_back(d.tangents[i]);
                }
                if (P.size() < 2) { d.points.clear(); d.tangents.clear(); d.parameters.clear(); return; }

                const double scale = std::max(BboxDiag(P), PolylineLength(P));
                const double close_tol = std::max(geom_tol * 10.0, scale * 1e-11);
                const double gap = Vdist(P.front(), P.back());
                bool closed = (gap <= close_tol);
                if (closed) {
                    P.pop_back();
                    if (!T.empty()) T.pop_back();
                }
                if (P.size() < 2) { d.points.clear(); d.tangents.clear(); d.parameters.clear(); return; }
                d = MakeSampled(P, T, !T.empty(), closed);
            }

            // =============================================================================
            // Sanitary filtering BEFORE merging and resampling.
            // Resampling turns a single outlier that slipped past the filters
            // into a long straight tail of dozens of points, so such points
            // are cut out up front.
            // =============================================================================
            std::vector<SampledCurveData> Sanitize(const SampledCurveData& d, const WorldCtx& w) {
                std::vector<SampledCurveData> out;
                if (d.points.size() < 2) return out;

                bool all_ok = true;
                for (const auto& p : d.points) {
                    if (!ResidualOk(p, w)) { all_ok = false; break; }
                }
                if (all_ok) { out.push_back(d); return out; }

                const bool with_t = !d.tangents.empty();
                std::vector<Vec3> ps, ts;
                auto flush = [&]() {
                    if (ps.size() >= 2) out.push_back(MakeSampled(ps, ts, with_t, false));
                    ps.clear(); ts.clear();
                    };
                for (size_t k = 0; k < d.points.size(); ++k) {
                    if (ResidualOk(d.points[k], w)) {
                        ps.push_back(d.points[k]);
                        if (with_t) ts.push_back(d.tangents[k]);
                    }
                    else {
                        flush();
                    }
                }
                flush();
                return out;
            }

            /// ADR-0009 dual: one sample piece must be a single smooth branch.
            /// A ruled-member track can pass through a transversal branch
            /// intersection (a node); the polyline then carries a corner with
            /// an abrupt chord turn. Cuts are made only at singular points:
            /// smooth branches produce no turns, and merging across a
            /// transversal joint is forbidden by ADR-0009, so without the cut
            /// such a piece survives into recognition and reports a bogus
            /// degenerate conic.
            std::vector<SampledCurveData> SplitAtCorners(
                const SampledCurveData& d, const std::vector<Vec3>& singular,
                double geom_tol) {
                std::vector<SampledCurveData> out;
                const std::vector<Vec3>& p = d.points;
                if (p.size() < 3 || singular.empty()) {
                    out.push_back(d);
                    return out;
                }
                constexpr double kCosCorner = 0.5;
                double diag = 0.0;
                for (const auto& a : p)
                    for (const auto& b : p)
                        diag = std::max(diag, Vdist(a, b));
                const double near_tol = std::max(1e3 * geom_tol, 1e-4 * diag);
                auto near_singular = [&](const Vec3& q) {
                    for (const auto& s : singular)
                        if (Vdist(q, s) <= near_tol) return true;
                    return false;
                };
                const bool with_t = !d.tangents.empty();
                std::vector<Vec3> ps{p[0]}, ts;
                if (with_t) ts.push_back(d.tangents[0]);
                auto flush = [&]() {
                    if (ps.size() >= 2) out.push_back(MakeSampled(ps, ts, with_t, false));
                    ps.clear(); ts.clear();
                };
                for (std::size_t i = 1; i + 1 < p.size(); ++i) {
                    const Vec3 e1 = Vsub(p[i], p[i - 1]);
                    const Vec3 e2 = Vsub(p[i + 1], p[i]);
                    const double n1 = Vlen(e1), n2 = Vlen(e2);
                    const double c = (n1 > 0.0 && n2 > 0.0)
                        ? std::abs(Vdot(e1, e2)) / (n1 * n2) : 1.0;
                    ps.push_back(p[i]);
                    if (with_t) ts.push_back(d.tangents[i]);
                    if (c < kCosCorner && near_singular(p[i])) {
                        flush();
                        ps.push_back(p[i]);
                        if (with_t) ts.push_back(d.tangents[i]);
                    }
                }
                ps.push_back(p.back());
                if (with_t) ts.push_back(d.tangents.back());
                flush();
                return out;
            }

            /// Reverses the point order and flips tangents in place.
            void ReverseSampled(SampledCurveData& d) {
                std::reverse(d.points.begin(), d.points.end());
                std::reverse(d.tangents.begin(), d.tangents.end());
                for (auto& t : d.tangents) { t[0] = -t[0]; t[1] = -t[1]; t[2] = -t[2]; }
            }

            /// Concatenation a + b. Coincident ends are not duplicated.
            SampledCurveData ConcatPieces(const SampledCurveData& a, const SampledCurveData& b,
                bool closed, double ct) {
                std::vector<Vec3> ps = a.points;
                std::vector<Vec3> ts = a.tangents;
                const bool with_t = !ts.empty() && !b.tangents.empty();
                const size_t skip = (Vdist(a.points.back(), b.points.front()) <= ct) ? 1 : 0;
                for (size_t k = skip; k < b.points.size(); ++k) {
                    ps.push_back(b.points[k]);
                    if (with_t) ts.push_back(b.tangents[k]);
                }
                if (closed && ps.size() > 2 && Vdist(ps.front(), ps.back()) <= ct) {
                    ps.pop_back();
                    if (with_t) ts.pop_back();
                }
                return MakeSampled(ps, ts, with_t, closed);
            }

            // =============================================================================
            // Hausdorff-style deduplication
            // =============================================================================
            /// Distance from point p to segment [a, b].
            double SegDist(const Vec3& p, const Vec3& a, const Vec3& b) {
                const Vec3 ab = Vsub(b, a);
                const double l2 = Vdot(ab, ab);
                if (l2 < 1e-300) return Vdist(p, a);
                double t = Vdot(Vsub(p, a), ab) / l2;
                t = std::min(std::max(t, 0.0), 1.0);
                return Vdist(p, Vec3{ a[0] + t * ab[0], a[1] + t * ab[1], a[2] + t * ab[2] });
            }

            /// Maximum excess of the point distances of a over the sagitta
            /// estimate of polyline b. Polyline b approximates the curve within
            /// sagitta ≈ h·θ/8 (h: segment step, θ: tangent turn); the
            /// estimate is capped by the local step of a so that astronomically
            /// long segments do not absorb foreign branches. With
            /// relief_tail_edges the step cap does not apply to a pole-tail
            /// endpoint of a: such an endpoint is a parameterization artifact,
            /// not a trim boundary, and must not block the containment
            /// verdict (BUG-0013). The caller enables the relief only when b
            /// is strictly the wider piece; the overlap guard of
            /// MergeBranchPairs always keeps the strict rule.
            double OneSide(const SampledCurveData& a, const SampledCurveData& b,
                double b_length, bool relief_tail_edges = false) {
                double m = 0.0;
                const size_t na = a.points.size();
                const bool b_tangents = (b.tangents.size() == b.points.size());
                const double a_length = PolylineLength(a.points);
                const double a_mean_step =
                    (na >= 2 && a_length > 0.0) ? a_length / (na - 1) : 0.0;
                bool b_near_closed = false;
                if (!b.is_periodic && b.points.size() > 2 && b_length > 0.0) {
                    const double gap = Vdist(b.points.front(), b.points.back());
                    b_near_closed = (gap <= 0.1 * b_length);
                }
                for (size_t idx = 0; idx < na; ++idx) {
                    const Vec3& p = a.points[idx];
                    double h_local = 0.0;
                    if (idx > 0) h_local = Vdist(a.points[idx - 1], p);
                    if (idx + 1 < na)
                        h_local = std::max(h_local, Vdist(p, a.points[idx + 1]));
                    double d = std::numeric_limits<double>::max();
                    size_t bk = 1;
                    bool closing = false;
                    auto consider = [&](const Vec3& s1, const Vec3& s2, size_t k) {
                        const double dd = SegDist(p, s1, s2);
                        if (dd < d) {
                            d = dd;
                            bk = k;
                            closing = false;
                        }
                    };
                    for (size_t k = 1; k < b.points.size(); ++k)
                        consider(b.points[k - 1], b.points[k], k);
                    if ((b.is_periodic || b_near_closed) && b.points.size() > 2) {
                        const double dd_close = SegDist(p, b.points.back(), b.points.front());
                        if (dd_close < d) {
                            d = dd_close;
                            bk = b.points.size() - 1;
                            closing = true;
                        }
                    }
                    if (bk >= b.points.size()) bk = b.points.size() - 1;
                    const double hb = closing
                        ? Vdist(b.points.back(), b.points.front())
                        : Vdist(b.points[bk - 1], b.points[bk]);
                    double sag = 0.25 * hb;
                    if (b_tangents) {
                        const Vec3& t1 = b.tangents[bk - 1];
                        const Vec3& t2 = b.tangents[bk];
                        const double dot = std::clamp(Vdot(t1, t2), -1.0, 1.0);
                        sag = hb * std::acos(dot) / 8.0;
                    }
                    // An endpoint of a piece is where the piece was cut by the
                    // UV trim or by a parameterization seam; it carries no
                    // evidence about a distinct branch. Its distance must
                    // stay within the own error of b, without the step cap.
                    // The relief applies only to a pole-tail endpoint: its
                    // step is a small fraction of the piece average, so it
                    // cannot be a real trim boundary. Ordinary seam or trim
                    // endpoints keep the strict rule: rings are assembled
                    // from such pieces before dedup may swallow one.
                    const bool edge = (idx == 0 || idx + 1 == na);
                    const bool tail_edge =
                        relief_tail_edges && edge && h_local <= 0.25 * a_mean_step;
                    const double excess = tail_edge
                        ? std::max(0.0, d - sag)
                        : d - std::min(sag + h_local, 8.0 * h_local);
                    m = std::max(m, excess);
                }
                return m;
            }

            /// Strict one-sided containment: maximum excess of the point
            /// distances of a over the polyline b own error (chord sagittas) and
            /// the sag_cap ceiling. The tolerance does not scale with the
            /// sampling step of a, so the metric works for pieces of very
            /// different extents and densities.
            double MedianResidual(const SampledCurveData& a,
                const SampledCurveData& b) {
                const size_t nb = b.points.size();
                if (nb < 2 || a.points.empty())
                    return std::numeric_limits<double>::max();
                const double b_length = PolylineLength(b.points);
                bool b_near_closed = false;
                if (!b.is_periodic && nb > 2 && b_length > 0.0) {
                    b_near_closed = (Vdist(b.points.front(), b.points.back())
                        <= 0.1 * b_length);
                }
                std::vector<double> resid;
                resid.reserve(a.points.size());
                for (const Vec3& p : a.points) {
                    double d = std::numeric_limits<double>::max();
                    size_t bk = 1;
                    bool closing = false;
                    for (size_t k = 1; k < nb; ++k) {
                        const double dd = SegDist(p, b.points[k - 1], b.points[k]);
                        if (dd < d) { d = dd; bk = k; closing = false; }
                    }
                    if ((b.is_periodic || b_near_closed) && nb > 2) {
                        const double dd = SegDist(p, b.points.back(), b.points.front());
                        if (dd < d) { d = dd; bk = nb - 1; closing = true; }
                    }
                    if (bk >= nb) bk = nb - 1;
                    const double hb = closing
                        ? Vdist(b.points.back(), b.points.front())
                        : Vdist(b.points[bk - 1], b.points[bk]);
                    // True chord sagitta when the polyline carries tangents;
                    // a step-proportional bound otherwise. The sagitta is
                    // the polyline's own error and is never capped: two
                    // parallel curves a hair apart must not read as one.
                    double sag = 0.25 * hb;
                    if (b.tangents.size() == b.points.size()) {
                        const Vec3& t1 = b.tangents[bk - 1];
                        const Vec3& t2 = closing ? b.tangents.front()
                                                 : b.tangents[bk];
                        const double dot = std::clamp(Vdot(t1, t2), -1.0, 1.0);
                        sag = hb * std::acos(dot) / 8.0;
                    }
                    resid.push_back(std::max(0.0, d - sag));
                }
                // Lower median: for an even count the rank choice is
                // arbitrary, and the lower element reads as "at least half
                // the points sit within tolerance". This matters for
                // two-point fragments of a duplicate span, where one
                // endpoint can carry the vertex noise of a singular point
                // while the other sits on the shared curve.
                const size_t mid = (resid.size() - 1) / 2;
                std::nth_element(resid.begin(), resid.begin() + mid, resid.end());
                return resid[mid];
            }
            /// Joining branch pieces: closed loops and open arcs alike.
            ///   ss = A.start==B.start, se = A.start==B.end,
            ///   es = A.end  ==B.start, ee = A.end  ==B.end
            ///   (es && se) -> A + B            closed
            ///   (ee && ss) -> A + rev(B)       closed
            ///   (es)       -> A + B            arc
            ///   (se)       -> B + A            arc
            ///   (ss)       -> rev(B) + A       arc   ← our case
            ///   (ee)       -> A + rev(B)       arc
            /// Chord length at the start (back=false) or end (back=true) of a polyline.
            double EndStep(const SampledCurveData& d, bool back) {
                const size_t n = d.points.size();
                if (n < 2) return 0.0;
                return back ? Vdist(d.points[n - 2], d.points[n - 1])
                            : Vdist(d.points[0], d.points[1]);
            }

            /// Unit walking direction of a polyline at its start or end.
            Vec3 JointDir(const SampledCurveData& d, bool at_back) {
                const size_t n = d.points.size();
                if (n < 2) return { 0.0, 0.0, 0.0 };
                const Vec3 dir = at_back
                    ? Vsub(d.points[n - 1], d.points[n - 2])
                    : Vsub(d.points[1], d.points[0]);
                const double nrm = Vlen(dir);
                if (nrm < 1e-300) return { 0.0, 0.0, 0.0 };
                return Vec3{ dir[0] / nrm, dir[1] / nrm, dir[2] / nrm };
            }

            /// Traversal continuity at a joint. din: walking direction of the
            /// incoming piece at the joint, dout: walking direction of the
            /// outgoing piece (already accounting for the reversal of rev(b)).
            /// A joint is Accepted when the traversal continues: tangents point
            /// the same way, and a visible jump (if larger than the tolerance)
            /// points forward along the walk. A side jump (parallel lines) and
            /// a there-and-back walk (antiparallel tangents) are rejected.
            bool JointContinuity(const Vec3& din, const Vec3& dout,
                const Vec3& jump, double ct) {
                const double jn = Vlen(jump);
                const double dot = Vdot(din, dout);
                if (jn <= ct) return dot > 0.7;
                return (Vdot(jump, din) > 0.8 * jn || Vdot(jump, dout) > 0.8 * jn)
                    && dot > 0.7;
            }

            /// Greedily joins arc pieces whose endpoints meet within tolerance
            /// and whose joints pass the continuity test; repeats until stable.
            void MergeBranchPairs(std::vector<SampledCurveData>& v, double tol) {
                bool changed = true;
                while (changed) {
                    changed = false;
                    for (size_t i = 0; i < v.size() && !changed; ++i) {
                        if (v[i].is_periodic || v[i].points.size() < 2) continue;
                        for (size_t j = i + 1; j < v.size() && !changed; ++j) {
                            if (v[j].is_periodic || v[j].points.size() < 2) continue;
                            const double ct = std::max(tol * 10.0, 1e-11 * std::max(BboxDiag(v[i].points),
                                BboxDiag(v[j].points)));
                            // A joint between neighboring arcs of one member can
                            // gap by several sampling steps, so the endpoint
                            // tolerance scales with the local step of both
                            // polylines.
                            const double ct_end = std::max(ct, 4.0 * std::max(
                                std::max(EndStep(v[i], true), EndStep(v[i], false)),
                                std::max(EndStep(v[j], true), EndStep(v[j], false))));
                            const bool ss = Vdist(v[i].points.front(), v[j].points.front()) <= ct_end;
                            const bool se = Vdist(v[i].points.front(), v[j].points.back()) <= ct_end;
                            const bool es = Vdist(v[i].points.back(), v[j].points.front()) <= ct_end;
                            const bool ee = Vdist(v[i].points.back(), v[j].points.back()) <= ct_end;
                            if (!(ss || se || es || ee)) continue;
                            // A piece lying on top of another (mutually or on one
                            // side only) is not joined: concatenation would cover
                            // its extent twice and produce a degenerate
                            // there-and-back traversal. Partial containment (the
                            // copy covers part of the arc) is also rejected: that
                            // part would be walked twice after the join.
                            {
                                const double la = PolylineLength(v[i].points);
                                const double lb = PolylineLength(v[j].points);
                                if (la > 0.0 && lb > 0.0 &&
                                    (OneSide(v[i], v[j], lb) <= ct ||
                                     OneSide(v[j], v[i], la) <= ct)) {
                                    continue;
                                }
                            }
                            bool joints_ok = true;
                            if (es) {
                                joints_ok = joints_ok && JointContinuity(
                                    JointDir(v[i], true), JointDir(v[j], false),
                                    Vsub(v[j].points.front(), v[i].points.back()), ct);
                            }
                            if (se) {
                                joints_ok = joints_ok && JointContinuity(
                                    JointDir(v[j], true), JointDir(v[i], false),
                                    Vsub(v[i].points.front(), v[j].points.back()), ct);
                            }
                            if (ss) {
                                const Vec3 din = JointDir(v[j], false);
                                joints_ok = joints_ok && JointContinuity(
                                    Vec3{ -din[0], -din[1], -din[2] }, JointDir(v[i], false),
                                    Vsub(v[i].points.front(), v[j].points.front()), ct);
                            }
                            if (ee) {
                                const Vec3 dout = JointDir(v[j], true);
                                joints_ok = joints_ok && JointContinuity(
                                    JointDir(v[i], true), Vec3{ -dout[0], -dout[1], -dout[2] },
                                    Vsub(v[j].points.back(), v[i].points.back()), ct);
                            }
                            if (!joints_ok) continue;

                            SampledCurveData merged;
                            if (es && se) {
                                merged = ConcatPieces(v[i], v[j], true, ct);
                            }
                            else if (ee && ss) {
                                SampledCurveData b = v[j]; ReverseSampled(b);
                                merged = ConcatPieces(v[i], b, true, ct);
                            }
                            else if (es) {
                                merged = ConcatPieces(v[i], v[j], false, ct);
                            }
                            else if (se) {
                                merged = ConcatPieces(v[j], v[i], false, ct);
                            }
                            else if (ss) {
                                SampledCurveData b = v[j]; ReverseSampled(b);
                                merged = ConcatPieces(b, v[i], false, ct);
                            }
                            else if (ee) {
                                SampledCurveData b = v[j]; ReverseSampled(b);
                                merged = ConcatPieces(v[i], b, false, ct);
                            }
                            else {
                                continue;
                            }

                            v[i] = std::move(merged);
                            v.erase(v.begin() + static_cast<long>(j));
                            changed = true;   // restart: chains of more than two pieces
                        }
                    }
                }
            }
}  // namespace


namespace {
            /// Containment-based deduplication: a piece is removed when its
            /// points lie (within tolerance) on another piece of comparable
            /// extent. No periodicity precondition: overlapping decompositions
            /// of one curve (full circle + arcs) collapse to the most complete
            /// piece. Pieces of very different extents (parabolas with different
            /// u-domains) are not compared: their resolutions are incomparable
            /// and containment is unreliable.
            void Deduplicate(std::vector<SampledCurveData>& v, double geom_tol) {
                const size_t n = v.size();
                if (n < 2) return;

                std::vector<double> diag(n, 0.0);
                std::vector<double> length(n, 0.0);
                std::vector<char> near_closed(n, 0);
                std::vector<double> seam(n, 0.0);
                std::vector<double> sag(n, 0.0);
                for (size_t i = 0; i < n; ++i) {
                    diag[i] = BboxDiag(v[i].points);
                    length[i] = PolylineLength(v[i].points);
                    if (!v[i].is_periodic && v[i].points.size() > 2 && length[i] > 0.0 &&
                        Vdist(v[i].points.front(), v[i].points.back()) <= 0.1 * length[i]) {
                        near_closed[i] = 1;
                        seam[i] = 0.5 * Vdist(v[i].points.front(), v[i].points.back());
                    }
                    // Own error of the polyline: the largest chord sagitta. A
                    // true subset lying on the same curve can stick out of
                    // the bounding box of a chord-approximated superset by
                    // this amount, so the bbox gate must tolerate it.
                    const bool with_t = v[i].tangents.size() == v[i].points.size();
                    for (size_t k = 1; k < v[i].points.size(); ++k) {
                        const double hb = Vdist(v[i].points[k - 1], v[i].points[k]);
                        double s = 0.25 * hb;
                        if (with_t) {
                            const double dot = std::clamp(
                                Vdot(v[i].tangents[k - 1], v[i].tangents[k]), -1.0, 1.0);
                            s = hb * std::acos(dot) / 8.0;
                        }
                        sag[i] = std::max(sag[i], s);
                    }
                }

                std::vector<Vec3> lo(n), hi(n);
                for (size_t i = 0; i < n; ++i) {
                    if (v[i].points.empty()) continue;
                    lo[i] = v[i].points.front();
                    hi[i] = v[i].points.front();
                    for (const auto& p : v[i].points)
                        for (int k = 0; k < 3; ++k) {
                            lo[i][k] = std::min(lo[i][k], p[k]);
                            hi[i][k] = std::max(hi[i][k], p[k]);
                        }
                }

                auto bbox_inside = [&](size_t a, size_t b, double tol) {
                    // For a near-closed piece an extremum can fall into the
                    // parameterization seam, so the bbox comparison tolerance
                    // includes half of the seam of both sides.
                    const double t = std::max(tol, std::max(seam[a], seam[b]));
                    for (int k = 0; k < 3; ++k) {
                        if (lo[a][k] < lo[b][k] - t || hi[a][k] > hi[b][k] + t) return false;
                    }
                    return true;
                };

                std::vector<char> dup(n, 0);
                for (size_t i = 0; i < n; ++i) {
                    if (v[i].points.size() < 2) { dup[i] = 1; continue; }
                    for (size_t j = 0; j < n && !dup[i]; ++j) {
                        if (j == i || dup[j] || v[j].points.size() < 2) continue;
                        const double tol = std::max(std::max(geom_tol * 10.0,
                            std::max(diag[i], diag[j]) * 1e-11), 1e-14);
                        const double lmin = std::min(length[i], length[j]);
                        const double lmax = std::max(length[i], length[j]);
                        if (lmin <= 0.0) continue;
                        if (lmax > 10.0 * lmin) {
                            // Very different extents: the OneSide step tolerance
                            // grows with the short piece step, so containment is
                            // unreliable. Compare only via the median residual of
                            // the short piece against the long polyline: a
                            // reconstruction or stub lies on it within tolerance,
                            // a genuinely distinct short branch keeps a gap.
                            const double med = (length[i] <= length[j])
                                ? MedianResidual(v[i], v[j])
                                : MedianResidual(v[j], v[i]);
                            if (med > tol) continue;
                        }
                        const double bbox_tol = std::max({ tol,
                            1e-4 * std::max(diag[i], diag[j]), sag[i] + sag[j] });
                        if (!bbox_inside(i, j, bbox_tol)) continue;
                        // Distinct-branch gate: two branches of one conic
                        // (for example the two lines of a thin cylinder
                        // section) separate the pieces by a uniform gap on
                        // both sides, while two reconstructions of one curve
                        // agree within the tolerance at least in one
                        // direction. The median residual is scale-free:
                        // the uncapped local sagitta removes the
                        // discretization scale, and the median rejects the
                        // seam, kink, and boundary outliers that inflate a
                        // max-based metric. Require the symmetric median
                        // gap to stay within the geometry tolerance before
                        // the step-scaled containment checks run, otherwise
                        // the step allowance would absorb the gap and drop
                        // a genuinely distinct branch (BUG-0012, ADR-0017).
                        const double gap = std::min(
                            MedianResidual(v[i], v[j]),
                            MedianResidual(v[j], v[i]));
                        if (gap > tol) continue;
                        // The relief at the tail endpoints of i applies only
                        // when j is genuinely the wider piece. For mutually
                        // covering copies the strict rule stays: their arcs
                        // must survive to be joined into a ring by the merge
                        // stage, not collapsed by dedup.
                        const double back = OneSide(v[j], v[i], length[i]);
                        if (back <= tol &&
                            OneSide(v[i], v[j], length[j]) > tol) {
                            continue;
                        }
                        if (back > tol &&
                            OneSide(v[i], v[j], length[j], true) > tol) {
                            continue;
                        }
                        if (back > tol) {
                            dup[i] = 1;
                            continue;
                        }
                        // Mutual containment: both pieces cover one curve.
                        // The most complete piece wins: closed over open, then
                        // the longer one; on a tie, the earlier one. The loser
                        // is marked immediately, whichever side of the pair the
                        // scan came from.
                        bool i_wins = false;
                        bool tie = false;
                        if (v[i].is_periodic != v[j].is_periodic) {
                            i_wins = v[i].is_periodic;
                        }
                        else if (length[i] > length[j] * (1.0 + 1e-3)) {
                            i_wins = true;
                        }
                        else if (length[j] > length[i] * (1.0 + 1e-3)) {
                            i_wins = false;
                        }
                        else {
                            tie = true;
                        }
                        if (tie) {
                            if (j > i) dup[j] = 1; else dup[i] = 1;
                        }
                        else if (i_wins) {
                            dup[j] = 1;
                        }
                        else {
                            dup[i] = 1;
                        }
                    }
                }

                std::vector<SampledCurveData> out;
                out.reserve(n);
                for (size_t i = 0; i < n; ++i)
                    if (!dup[i]) out.push_back(std::move(v[i]));
                v = std::move(out);
            }

            // =============================================================================
            // Natural parameter domain for analytic curves
            // =============================================================================
            /// Recovers the natural parameter range of an analytic geometry from
            /// sample points: unwrapped angles for circles/ellipses, linear
            /// projections for lines/parabolas/hyperbolas.
            Vec2 AnalyticDomain(const CurveGeometry& g, const std::vector<Vec3>& pts) {
                if (pts.size() < 2) return { 0.0, 1.0 };
                double tmin = std::numeric_limits<double>::infinity();
                double tmax = -std::numeric_limits<double>::infinity();
                double prev = 0.0, offset = 0.0;
                bool first = true;

                auto acc_angle = [&](double ang) {
                    if (first) { prev = ang; offset = 0.0; first = false; }
                    else {
                        double dd = ang - prev;
                        while (dd > kPi) { dd -= kTwoPi; offset -= kTwoPi; }
                        while (dd < -kPi) { dd += kTwoPi; offset += kTwoPi; }
                        prev = ang;
                    }
                    const double val = ang + offset;
                    tmin = std::min(tmin, val); tmax = std::max(tmax, val);
                    };
                auto acc_lin = [&](double val) { tmin = std::min(tmin, val); tmax = std::max(tmax, val); };

                std::visit([&](const auto& a) {
                    using T = std::decay_t<decltype(a)>;
                    if constexpr (std::is_same_v<T, LineData>) {
                        for (const auto& p : pts) acc_lin(Vdot(Vsub(p, a.origin), a.direction));
                    }
                    else if constexpr (std::is_same_v<T, CircleData>) {
                        const Vec3 ay = Vcross(a.normal, a.axis_x);
                        for (const auto& p : pts) {
                            const Vec3 d = Vsub(p, a.center);
                            acc_angle(std::atan2(Vdot(d, ay), Vdot(d, a.axis_x)));
                        }
                    }
                    else if constexpr (std::is_same_v<T, EllipseData>) {
                        for (const auto& p : pts) {
                            const Vec3 d = Vsub(p, a.center);
                            const double cx = (a.radius_x > 1e-300) ? Vdot(d, a.axis_x) / a.radius_x : 0.0;
                            const double cy = (a.radius_y > 1e-300) ? Vdot(d, a.axis_y) / a.radius_y : 0.0;
                            acc_angle(std::atan2(cy, cx));
                        }
                    }
                    else if constexpr (std::is_same_v<T, ParabolaData>) {
                        for (const auto& p : pts) acc_lin(Vdot(Vsub(p, a.origin), a.axis_x));
                    }
                    else if constexpr (std::is_same_v<T, HyperbolaData>) {
                        for (const auto& p : pts) {
                            const double y = (a.b > 1e-300) ? Vdot(Vsub(p, a.center), a.axis_y) / a.b : 0.0;
                            acc_lin(std::asinh(y));
                        }
                    }
                    }, g);

                if (!std::isfinite(tmin) || !std::isfinite(tmax) || tmin >= tmax) return { 0.0, 1.0 };
                return { tmin, tmax };
            }

            /// Evaluates an analytic geometry at natural parameter t; false for
            /// non-analytic variants.
            bool AnalyticPointAt(const CurveGeometry& g, double t, Vec3& p) {
                return std::visit([&](const auto& a) -> bool {
                    using D = std::decay_t<decltype(a)>;
                    if constexpr (std::is_same_v<D, LineData>) {
                        p = Vec3{ a.origin[0] + t * a.direction[0],
                                  a.origin[1] + t * a.direction[1],
                                  a.origin[2] + t * a.direction[2] };
                        return true;
                    }
                    else if constexpr (std::is_same_v<D, CircleData>) {
                        const double c = std::cos(t);
                        const double s = std::sin(t);
                        const Vec3 ay = Vcross(a.normal, a.axis_x);
                        p = Vec3{ a.center[0] + a.radius * (c * a.axis_x[0] + s * ay[0]),
                                  a.center[1] + a.radius * (c * a.axis_x[1] + s * ay[1]),
                                  a.center[2] + a.radius * (c * a.axis_x[2] + s * ay[2]) };
                        return true;
                    }
                    else if constexpr (std::is_same_v<D, EllipseData>) {
                        const double c = std::cos(t);
                        const double s = std::sin(t);
                        p = Vec3{ a.center[0] + a.radius_x * c * a.axis_x[0] + a.radius_y * s * a.axis_y[0],
                                  a.center[1] + a.radius_x * c * a.axis_x[1] + a.radius_y * s * a.axis_y[1],
                                  a.center[2] + a.radius_x * c * a.axis_x[2] + a.radius_y * s * a.axis_y[2] };
                        return true;
                    }
                    else if constexpr (std::is_same_v<D, ParabolaData>) {
                        p = Vec3{ a.origin[0] + t * a.axis_x[0] + a.a * t * t * a.axis_y[0],
                                  a.origin[1] + t * a.axis_x[1] + a.a * t * t * a.axis_y[1],
                                  a.origin[2] + t * a.axis_x[2] + a.a * t * t * a.axis_y[2] };
                        return true;
                    }
                    else if constexpr (std::is_same_v<D, HyperbolaData>) {
                        const double c = std::cosh(t);
                        const double s = std::sinh(t);
                        const double x = a.branch * a.a * c;
                        p = Vec3{ a.center[0] + x * a.axis_x[0] + a.b * s * a.axis_y[0],
                                  a.center[1] + x * a.axis_x[1] + a.b * s * a.axis_y[1],
                                  a.center[2] + x * a.axis_x[2] + a.b * s * a.axis_y[2] };
                        return true;
                    }
                    else {
                        return false;
                    }
                }, g);
            }

            /// Validates a recognized analytic curve by checking the quadric
            /// residual at a dense set of domain samples.
            bool AnalyticCurveOnQuadrics(const CurveGeometry& g,
                const Vec2& domain, const WorldCtx& w, std::size_t source_points) {
                const double t0 = domain[0];
                const double span = domain[1] - domain[0];
                if (!(span > 0.0) || !std::isfinite(span)) return false;
                const std::size_t n = std::max<std::size_t>(32, 2 * source_points);
                for (std::size_t i = 0; i < n; ++i) {
                    const double t = t0 + span * static_cast<double>(i)
                        / static_cast<double>(n - 1);
                    Vec3 p;
                    if (!AnalyticPointAt(g, t, p)) return false;
                    if (!ResidualOk(p, w)) return false;
                }
                return true;
            }

            /// Finds singular points of the intersection: base points where a
            /// pencil member drops rank past the tolerance, plus degenerate
            /// kernels of S and T themselves (tangency vertices, cone apexes).
            std::vector<Vec3> FindSingularPoints(const EMat4& S, const EMat4& T, double tol, bool use_dd) {
                std::vector<Vec3> out;

                auto add_point = [&](const EMat4& Q, double rank_tol) {
                    Eigen::JacobiSVD<EMat4> svd(Q, Eigen::ComputeFullV);
                    const auto& sv = svd.singularValues();
                    if (sv.size() < 4 || sv(0) < kAbsoluteToleranceFloor) return;
                    if (sv(3) / sv(0) > rank_tol) return;
                    if (sv(2) / sv(0) <= rank_tol) return;

                    const EVec4 k = svd.matrixV().col(3);
                    if (std::abs(k(3)) < 1e-14 * std::max(k.cwiseAbs().maxCoeff(), 1e-300)) return;
                    const Vec3 p{ k(0) / k(3), k(1) / k(3), k(2) / k(3) };
                    if (!std::isfinite(p[0]) || !std::isfinite(p[1]) || !std::isfinite(p[2])) return;

                    const double alg_tol = std::max(tol * 10.0, 1e-9);
                    if (QuadricAlgebraicResidual(S, p) > alg_tol) return;
                    if (QuadricAlgebraicResidual(T, p) > alg_tol) return;

                    for (const auto& q : out)
                        if (Vdist(p, q) < 1e-7 * std::max(1.0, Vlen(p))) return;
                    out.push_back(p);
                };

                std::vector<DD> coefs_dd;
                math::ComputePencilPolynomialDd(S, T, coefs_dd);
                double mx = 0.0;
                for (const auto& c : coefs_dd) mx = std::max(mx, DdAbs(c));
                if (mx >= kAbsoluteToleranceFloor) {
                    std::vector<double> coefs;
                    coefs.reserve(coefs_dd.size());
                    for (const auto& c : coefs_dd) coefs.push_back(DdToDouble(c) / mx);
                    const auto roots = math::RealRootsWithMultiplicity(coefs, tol);
                    for (const auto& r : roots) {
                        double root = r.value;
                        if (use_dd) {
                            root = math::PolishRootDd(coefs_dd, r.value, std::max(tol, 1e-15));
                        }
                        // Rank tolerance 1e-5 for root-derived members: their
                        // matrices carry root-finding noise, so the kernel test
                        // must stay looser than for the raw inputs.
                        add_point(root * S - T, 1e-5);
                    }
                }

                // Members at infinity: S and T. The rank tolerance is tighter,
                // 1e-6, because their entries come straight from the input.
                // The canonicalization order is unknown at this level: for a
                // cone the kernel is the apex, for a cylinder the point at
                // infinity (dropped by w=0), for a plane the rank is below 3
                // (dropped by the rank check).
                add_point(S, 1e-6);
                add_point(T, 1e-6);
                return out;
            }
}  // namespace

            // =============================================================================
            // Analytic deduplication of recognized curves
            // =============================================================================

namespace {
            /// True when the parameter ranges overlap by at least frac of the
            /// smaller range.
            bool DomainsOverlap(const Vec2& a, const Vec2& b, double frac) {
                const double la = a[1] - a[0];
                const double lb = b[1] - b[0];
                if (!(la > 0.0) || !(lb > 0.0)) return false;
                const double ov = std::min(a[1], b[1]) - std::max(a[0], b[0]);
                return ov >= frac * std::min(la, lb);
            }

            /// Geometric equality test for two circle records within tol.
            bool SameCircle(const CircleData& a, const CircleData& b, double tol) {
                const double rmax = std::max(a.radius, b.radius);
                if (std::abs(a.radius - b.radius) > tol * (1.0 + rmax)) return false;
                if (Vdist(a.center, b.center) > tol * (1.0 + rmax)) return false;
                return std::abs(Vdot(a.normal, b.normal)) > 1.0 - 1e-9;
            }

            /// Geometric equality test for two line records within tol.
            bool SameLine(const LineData& a, const LineData& b, double tol) {
                if (std::abs(Vdot(a.direction, b.direction)) < 1.0 - 1e-9) return false;
                const Vec3 d = Vsub(b.origin, a.origin);
                const double along = Vdot(d, a.direction);
                const Vec3 perp{ d[0] - along * a.direction[0],
                                 d[1] - along * a.direction[1],
                                 d[2] - along * a.direction[2] };
                return Vlen(perp) <= tol;
            }

            /// Geometric equality test for two ellipse records within tol.
            bool SameEllipse(const EllipseData& a, const EllipseData& b, double tol) {
                const double rmax = std::max(std::max(a.radius_x, a.radius_y),
                    std::max(b.radius_x, b.radius_y));
                if (std::abs(a.radius_x - b.radius_x) > tol * (1.0 + rmax)) return false;
                if (std::abs(a.radius_y - b.radius_y) > tol * (1.0 + rmax)) return false;
                if (Vdist(a.center, b.center) > tol * (1.0 + rmax)) return false;
                if (std::abs(Vdot(a.axis_x, b.axis_x)) < 1.0 - 1e-9) return false;
                return std::abs(Vdot(a.axis_y, b.axis_y)) > 1.0 - 1e-9;
            }

            /// Geometric equality test for two parabola records within tol.
            bool SameParabola(const ParabolaData& a, const ParabolaData& b, double tol) {
                if (std::abs(a.a - b.a) > tol * (1.0 + std::abs(a.a))) return false;
                if (Vdist(a.origin, b.origin) > tol * (1.0 + std::abs(a.a))) return false;
                return std::abs(Vdot(a.axis_x, b.axis_x)) > 1.0 - 1e-9;
            }

            /// Geometric equality test for two hyperbola records within tol.
            bool SameHyperbola(const HyperbolaData& a, const HyperbolaData& b, double tol) {
                if (std::abs(a.a - b.a) > tol * (1.0 + std::max(a.a, b.a))) return false;
                if (std::abs(a.b - b.b) > tol * (1.0 + std::max(a.b, b.b))) return false;
                if (Vdist(a.center, b.center) > tol * (1.0 + std::max(a.a, b.a))) return false;
                // Compares the invariant rays branch*axis_x with sign: records of
                // opposite branches have antiparallel rays and never count as
                // duplicates, regardless of the axis_x/axis_y orientation of
                // the records.
                const Vec3 ray_a{ a.branch * a.axis_x[0], a.branch * a.axis_x[1],
                                  a.branch * a.axis_x[2] };
                const Vec3 ray_b{ b.branch * b.axis_x[0], b.branch * b.axis_x[1],
                                  b.branch * b.axis_x[2] };
                if (Vdot(ray_a, ray_b) < 1.0 - 1e-9) return false;
                return Vdot(a.axis_y, b.axis_y) > 1.0 - 1e-9;
            }

            /// <summary>
            /// Geometric size of a curve: radius for a circle, semi-major axis
            /// for an ellipse, half the domain length for a line, half the bbox
            /// diagonal for samples.
            /// </summary>
            double CurveExtent(const TrimmedCurve& tc) {
                if (const auto* c = std::get_if<CircleData>(&tc.geometry)) {
                    return c->radius;
                }
                if (const auto* e = std::get_if<EllipseData>(&tc.geometry)) {
                    return std::max(e->radius_x, e->radius_y);
                }
                if (std::holds_alternative<LineData>(tc.geometry)) {
                    return 0.5 * (tc.ParameterDomain[1] - tc.ParameterDomain[0]);
                }
                if (const auto* s = std::get_if<SampledCurveData>(&tc.geometry)) {
                    if (s->points.empty()) return 0.0;
                    Vec3 mn = s->points.front();
                    Vec3 mx = s->points.front();
                    for (const auto& p : s->points) {
                        for (int i = 0; i < 3; ++i) {
                            mn[i] = std::min(mn[i], p[i]);
                            mx[i] = std::max(mx[i], p[i]);
                        }
                    }
                    return 0.5 * std::max({mx[0] - mn[0], mx[1] - mn[1], mx[2] - mn[2]});
                }
                return std::numeric_limits<double>::infinity();
            }

            /// <summary>
            /// A curve whose extent stays within the tolerance is a point, not a
            /// curve. When a nearby singular point exists (a tangency), such a
            /// record duplicates the already reported point and is removed.
            /// </summary>
            bool DuplicatesSingularPoint(const TrimmedCurve& tc,
                                                  const std::vector<Vec3>& points,
                                                  double tol) {
                if (CurveExtent(tc) > tol) return false;
                Vec3 c{0.0, 0.0, 0.0};
                if (const auto* cir = std::get_if<CircleData>(&tc.geometry)) {
                    c = cir->center;
                } else if (const auto* e = std::get_if<EllipseData>(&tc.geometry)) {
                    c = e->center;
                } else if (const auto* s = std::get_if<SampledCurveData>(&tc.geometry)) {
                    if (s->points.empty()) return false;
                    c = s->points.front();
                } else {
                    const Vec2 d = tc.ParameterDomain;
                    Vec3 tmp{};
                    if (AnalyticPointAt(tc.geometry, 0.5 * (d[0] + d[1]), tmp)) c = tmp;
                    else return false;
                }
                const double near_tol = 2.0 * tol;
                for (const auto& p : points) {
                    if (Vdist(c, p) <= near_tol) return true;
                }
                return false;
            }

            /// <summary>
            /// Caps the sample point count at sample_max_count. Merging pieces
            /// can accumulate points beyond the limit, so long samples are
            /// thinned uniformly before result assembly.
            /// </summary>
            void DecimateToCap(std::vector<SampledCurveData>& pieces,
                                        const SolverConfig& cfg) {
                const size_t cap =
                    static_cast<size_t>(std::max(2, cfg.sample_max_count));
                for (auto& d : pieces) {
                    const size_t n = d.points.size();
                    if (n <= cap) continue;
                    SampledCurveData thinned;
                    thinned.is_periodic = d.is_periodic;
                    thinned.parameters.reserve(cap);
                    thinned.points.reserve(cap);
                    const double step =
                        static_cast<double>(n - 1) / static_cast<double>(cap - 1);
                    for (size_t i = 0; i < cap; ++i) {
                        const size_t idx = std::min(
                            n - 1, static_cast<size_t>(0.5 + i * step));
                        thinned.parameters.push_back(d.parameters[idx]);
                        thinned.points.push_back(d.points[idx]);
                        if (!d.tangents.empty()) {
                            thinned.tangents.push_back(d.tangents[idx]);
                        }
                    }
                    d = std::move(thinned);
                }
            }

            /// <summary>
            /// Replaces the end tangents of a finished sample with one-sided
            /// chord differences when the parameterization derivative degenerates
            /// at the domain boundary. Interior tangents are untouched, so the
            /// assembly heuristics keep working on the original data.
            /// </summary>
            void FixOutputEndpointTangents(SampledCurveData& d) {
                const size_t n = d.points.size();
                if (d.tangents.size() != n || n < 2) return;
                auto chord = [&](size_t i0, size_t i1) {
                    const Vec3 v = Vsub(d.points[i1], d.points[i0]);
                    const double len = Vlen(v);
                    if (!(len > 0.0)) return Vec3{0.0, 0.0, 0.0};
                    return Vec3{v[0] / len, v[1] / len, v[2] / len};
                };
                // Zero tangents fail the dot test and are replaced
                // unconditionally. The 0.5 bound keeps the patch away from
                // fold-adjacent coarse chords: near a discriminant root the
                // chord can turn up to 90 degrees from the ruling, which
                // leaves dot at ~cos(45 degrees) ~ 0.707 for correct
                // tangents.
                auto misaligned = [&](const Vec3& t, const Vec3& c) {
                    const double dot = std::clamp(Vdot(t, c), -1.0, 1.0);
                    return dot < 0.5;
                };
                const Vec3 cf = chord(0, 1);
                if (Vlen(cf) > 0.0 && misaligned(d.tangents[0], cf)) {
                    d.tangents[0] = cf;
                }
                const Vec3 cb = chord(n - 2, n - 1);
                if (Vlen(cb) > 0.0 && misaligned(d.tangents[n - 1], cb)) {
                    d.tangents[n - 1] = cb;
                }
            }

            /// Collapses recognized curves of the same geometry: a closed
            /// candidate replaces arcs; open duplicates require substantial
            /// parameter-range overlap.
            void DeduplicateAnalytic(std::vector<TrimmedCurve>& curves, double tol) {
                const size_t n = curves.size();
                if (n < 2) return;
                std::vector<char> dup(n, 0);
                for (size_t i = 0; i < n; ++i) {
                    if (dup[i] || !curves[i].IsAnalytic()) continue;
                    for (size_t j = i + 1; j < n; ++j) {
                        if (dup[j] || !curves[j].IsAnalytic()) continue;
                        const TrimmedCurve& a = curves[i];
                        const TrimmedCurve& b = curves[j];
                        bool same = false;
                        if (std::holds_alternative<CircleData>(a.geometry) &&
                            std::holds_alternative<CircleData>(b.geometry)) {
                            same = SameCircle(std::get<CircleData>(a.geometry),
                                std::get<CircleData>(b.geometry), tol);
                        }
                        else if (std::holds_alternative<LineData>(a.geometry) &&
                            std::holds_alternative<LineData>(b.geometry)) {
                            same = SameLine(std::get<LineData>(a.geometry),
                                std::get<LineData>(b.geometry), tol);
                        }
                        else if (std::holds_alternative<EllipseData>(a.geometry) &&
                            std::holds_alternative<EllipseData>(b.geometry)) {
                            same = SameEllipse(std::get<EllipseData>(a.geometry),
                                std::get<EllipseData>(b.geometry), tol);
                        }
                        else if (std::holds_alternative<ParabolaData>(a.geometry) &&
                            std::holds_alternative<ParabolaData>(b.geometry)) {
                            same = SameParabola(std::get<ParabolaData>(a.geometry),
                                std::get<ParabolaData>(b.geometry), tol);
                        }
                        else if (std::holds_alternative<HyperbolaData>(a.geometry) &&
                            std::holds_alternative<HyperbolaData>(b.geometry)) {
                            same = SameHyperbola(std::get<HyperbolaData>(a.geometry),
                                std::get<HyperbolaData>(b.geometry), tol);
                        }
                        if (!same) continue;

                        const bool a_closed = a.IsClosed();
                        const bool b_closed = b.IsClosed();
                        if (b_closed && !a_closed) {
                            dup[i] = 1;
                            break;
                        }
                        if (a_closed == b_closed &&
                            !DomainsOverlap(a.ParameterDomain, b.ParameterDomain, 0.8)) {
                            continue;
                        }
                        dup[j] = 1;
                    }
                }
                std::vector<TrimmedCurve> out;
                out.reserve(n);
                for (size_t i = 0; i < n; ++i)
                    if (!dup[i]) out.push_back(std::move(curves[i]));
                curves = std::move(out);
            }
}  // namespace

        } // namespace intersector
    } // namespace internal

    namespace internal {
        namespace intersector {

namespace {
            /// Sorts the surface pair into a canonical order so the pipeline
            /// output does not depend on the argument order.
            IntersectionInput CanonicalizeInput(const IntersectionInput& input) {
                // Determinism rationale: IntersectQuadrics(S, T) and
                // IntersectQuadrics(T, S) must produce the same result, so the
                // pair is sorted by a total key tuple: type rank first, then
                // -radius and -norm (the negation makes the larger, heavier
                // surface compare first without extra branches), then origin,
                // axes, and the raw matrix entries.
                auto key = [](const QuadricSurface& s) {
                    int type_rank = 0;
                    switch (s.type) {
                        case SurfaceType::Plane: type_rank = 0; break;
                        case SurfaceType::Sphere: type_rank = 1; break;
                        case SurfaceType::Cylinder: type_rank = 2; break;
                        case SurfaceType::Cone: type_rank = 3; break;
                    }
                    double norm = 0.0;
                    for (int i = 0; i < 16; ++i) norm = std::max(norm, std::abs(s.matrix.data[i]));
                    return std::make_tuple(type_rank, -s.radius, -norm,
                        s.frame.origin[0], s.frame.origin[1], s.frame.origin[2],
                        s.frame.axis_x[0], s.frame.axis_x[1], s.frame.axis_x[2],
                        s.frame.axis_y[0], s.frame.axis_y[1], s.frame.axis_y[2],
                        s.frame.axis_z[0], s.frame.axis_z[1], s.frame.axis_z[2],
                        s.matrix.data);
                };
                IntersectionInput canonical = input;
                if (key(canonical.surface2) < key(canonical.surface1)) {
                    std::swap(canonical.surface1, canonical.surface2);
                    std::swap(canonical.uv1, canonical.uv2);
                }
                return canonical;
            }
}  // namespace

        } // namespace intersector
    } // namespace internal

    // =============================================================================
    // Public functions
    // =============================================================================

    IntersectionOutput IntersectQuadrics(const IntersectionInput& input, const SolverConfig& config) {
        using namespace internal;
        using namespace internal::intersector;

        IntersectionOutput output;
        if (!config.IsValid()) { output.status = ErrorCode::InvalidInput; return output; }

        const double tol = config.relative_tolerance;
        if (!ValidateInput(input, tol)) {
            output.status = ErrorCode::InvalidInput; return output;
        }

        const IntersectionInput canonical = CanonicalizeInput(input);
        {
            auto matrix_max_abs = [](const Mat4& m) {
                double v = 0.0;
                for (int i = 0; i < 16; ++i) v = std::max(v, std::abs(m.data[i]));
                return v;
            };
            if (matrix_max_abs(canonical.surface1.matrix) <= kAbsoluteToleranceFloor ||
                matrix_max_abs(canonical.surface2.matrix) <= kAbsoluteToleranceFloor) {
                output.status = ErrorCode::UnsupportedInput;
                return output;
            }
        }
        {
            // A rank <= 1 symmetric form is a degenerate double plane (the
            // zero set l^2 = 0). The pencil determinant collapses in degree
            // and the member stage fragments the curve into thousands of
            // pieces, so such encodings are rejected up front. Proper
            // surfaces (plane through a linear term, sphere, cylinder,
            // cone) all have rank >= 2 and pass with a wide margin.
            if (IsRankDeficientForm(canonical.surface1.matrix) ||
                IsRankDeficientForm(canonical.surface2.matrix)) {
                output.status = ErrorCode::UnsupportedInput;
                return output;
            }
        }
        {
            // With normalization disabled the working matrices keep the
            // world scale. Past the member classification zero threshold
            // (kSingularZeroTol, degraded quadratically by unbalanced plane
            // encodings) the plane-pair member reads as a double plane and
            // the pipeline ends in a misleading NoIntersection. Such
            // unbalanced unnormalized forms are rejected up front; the
            // caller remedy is auto_normalize, which restores balanced
            // eigenvalue ratios (BUG-0002, ADR-0016).
            if (!config.auto_normalize) {
                const double zero_tol =
                    std::max(config.relative_tolerance, kSingularZeroTol);
                const double theta = 10.0 * zero_tol;
                if (MinNonzeroEigenRatio(canonical.surface1.matrix) <= theta ||
                    MinNonzeroEigenRatio(canonical.surface2.matrix) <= theta) {
                    output.status = ErrorCode::UnsupportedInput;
                    return output;
                }
            }
        }
        const ScaleInfo scale = ComputeScaleInfo(canonical, config);
        const double abs_tol = EffectiveAbsoluteTolerance(config, scale.l_ref);
        output.characteristic_length = scale.l_ref;
        output.scale_ratio = scale.d_ratio;
        output.requested_tolerance = abs_tol;
        output.condition = scale.d_ratio * scale.d_ratio;

        // Smallest branch separation (normalized units) that the requested
        // spatial tolerance can still resolve; conic branches closer than
        // this are declared a double root (BUG-0003, ADR-0017). The factor
        // four keeps sub-tolerance features from emitting near-coincident
        // duplicate curves.
        const double sep_tol = 4.0 * abs_tol / std::max(scale.l_ref, 1e-300);

        // 1. Quadric matrices expressed directly in the working (normalized) frames.
        NormalizationData norm;
        norm.scale = config.auto_normalize ? (1.0 / scale.l_ref) : 1.0;
        norm.translation = config.auto_normalize ? scale.origin : Vec3{};
        norm.applied = config.auto_normalize;
        const EMat4 S = ToEigen(MatrixInWorkingFrame(
            canonical.surface1.matrix, canonical.surface1.frame, norm));
        const EMat4 T = ToEigen(MatrixInWorkingFrame(
            canonical.surface2.matrix, canonical.surface2.frame, norm));

        // 2. Coincidence up to a non-zero scalar factor.
        {
            double c = 0.0;
            double prop_tol = std::max(config.relative_tolerance, 1e-12);
            if (abs_tol > 0.0) prop_tol = std::max(prop_tol, abs_tol / std::max(scale.l_ref, 1e-12) * 1e-3);
            if (MatricesProportional(S, T, prop_tol, c)) {
                output.status = ErrorCode::SurfacesCoincident;
                output.is_overlapped = true;
                return output;
            }
        }

        // 3. Evaluation context.
        WorldCtx wctx;
        wctx.in = &canonical;
        wctx.norm = &norm;
        wctx.S_norm = S;
        wctx.T_norm = T;
        const double machine_floor = 1e3 * std::numeric_limits<double>::epsilon() *
            std::max(1.0, scale.l_ref);
        const double geom_tol = (config.tolerance_mode == ToleranceMode::Relaxed)
            ? std::max(abs_tol, machine_floor) : abs_tol;
        wctx.abs_tol = abs_tol;
        wctx.rel_tol = config.relative_tolerance;
        wctx.l_ref = scale.l_ref;
        wctx.geom_tol = geom_tol;
        wctx.uv_v_tol = std::max(geom_tol, 1e-14);

        // Arithmetic: Double uses the companion matrix with polishing in double
        // only; the other modes use the double-double pencil determinant and
        // polishing.
        const bool use_dd = (config.precision_mode != PrecisionMode::Double);
        output.precision_used = use_dd ? PrecisionMode::DoubleDouble : PrecisionMode::Double;

        // 4. Singular points.
        output.singular_points = FindSingularPoints(S, T, tol, use_dd);
        if (norm.applied)
            for (auto& p : output.singular_points) p = DenormalizePoint(p, norm);

        // 5. Pencil members.
        const auto quadrics = inertia::BuildPencil(S, T, tol, use_dd);
        double raw_error = 0.0;
        int raw_candidates = 0;
        auto empty_status = [&](bool uv_trim_removed_all) {
            output.achieved_error = raw_error;
            // Everything removed by UV trimming: honestly no intersection
            // within the visible domains. Removal by residual under Strict
            // mode maps to ToleranceNotMet.
            if (raw_candidates > 0 && config.absolute_tolerance > 0.0 &&
                config.tolerance_mode == ToleranceMode::Strict && !uv_trim_removed_all) {
                return ErrorCode::ToleranceNotMet;
            }
            return output.singular_points.empty()
                ? ErrorCode::NoIntersection : ErrorCode::Success;
        };
        if (quadrics.empty()) {
            output.status = empty_status(false);
            return output;
        }

        // 6. DL curves: every ruled quadric × every Δ(u) >= 0 interval × both
        //    branches, sampled and split by UV. Analytic recognition needs
        //    samples free of DL domain artifacts: without UV trimming the
        //    u = ±1000 cap poisons the domains and yields the bow-tie of a
        //    degenerate conic member, so trimming is enabled whenever
        //    recognition is on.
        const bool uv_trim = config.trim_by_uv || config.recognize_analytic;
        std::vector<SampledCurveData> pieces;
        bool uv_has_samples = false;
        auto process_curve = [&](const DupontLazardCurve& c) {
            const auto s = SampleCurve(c, wctx, config);
            if (s.p.size() < 2) return;
            ++raw_candidates;
            if (uv_trim && !uv_has_samples) {
                for (const auto& p : s.p) {
                    if (InsideUv(p, wctx)) {
                        uv_has_samples = true;
                        break;
                    }
                }
            }
            const double inv_scale = (norm.scale > 0.0) ? (1.0 / norm.scale) : 1.0;
            for (const auto& p : s.p) {
                const Vec3 pn = norm.ToNormalized(p);
                const double eS = QuadricGeomError(S, pn) * inv_scale;
                const double eT = QuadricGeomError(T, pn) * inv_scale;
                // Off-surface samples (zero gradient) carry an infinite
                // error; they are already pruned downstream, and keeping
                // them here would corrupt the reported diagnostic.
                if (std::isfinite(eS)) raw_error = std::max(raw_error, eS);
                if (std::isfinite(eT)) raw_error = std::max(raw_error, eT);
            }
            if (uv_trim) {
                auto parts = SplitByUv(c, s, wctx, config);
                for (auto& p : parts) pieces.push_back(std::move(p));
            }
            else {
                std::vector<Vec3> ps, ts;
                for (size_t i = 0; i < s.p.size(); ++i) {
                    if (!ResidualOk(s.p[i], wctx)) continue;
                    ps.push_back(s.p[i]); ts.push_back(s.t[i]);
                }
                if (ps.size() >= 2)
                    pieces.push_back(MakeSampled(ps, ts, config.sample_with_tangents, false));
            }
        };
        auto process_member = [&](const PencilQuadricData& q) {
            if (q.inertia == InertiaType::Inertia11 || q.inertia == InertiaType::Inertia10) {
                for (const auto& c : BuildCurvesFromPlaneMember(q, S, T, sep_tol))
                    process_curve(c);
            }
            else if (IsRuledInertia(q.inertia)) {
                for (const auto& c : BuildCurvesFromRuledQuadric(q, S, T, sep_tol))
                    process_curve(c);
            }
        };
        auto member_rank = [](const PencilQuadricData& q) {
            if (q.inertia == InertiaType::Inertia11 || q.inertia == InertiaType::Inertia10) return 0;
            if (q.is_regular_sample && q.inertia == InertiaType::Inertia22) return 1;
            return 2;
        };
        for (int rank = 0; rank < 3; ++rank)
            for (const auto& q : quadrics)
                if (member_rank(q) == rank) process_member(q);
        const bool uv_trim_removed_all =
            uv_trim && raw_candidates > 0 && !uv_has_samples;
        if (pieces.empty()) {
            output.status = empty_status(uv_trim_removed_all);
            return output;
        }

        // 7. Cleanup → closure → sanitary filtering → corner split → merge →
        //    dedup → decimation.
        for (auto& d : pieces) CleanupAndClose(d, wctx.geom_tol);
        pieces.erase(std::remove_if(pieces.begin(), pieces.end(),
            [](const SampledCurveData& d) { return d.points.size() < 2; }), pieces.end());

        {
            std::vector<SampledCurveData> clean;
            clean.reserve(pieces.size());
            for (auto& d : pieces) {
                auto parts = Sanitize(d, wctx);
                for (auto& p : parts)
                    for (auto& q : SplitAtCorners(p, output.singular_points,
                             wctx.geom_tol))
                        clean.push_back(std::move(q));
            }
            pieces.swap(clean);
        }
        for (auto& d : pieces) CleanupAndClose(d, wctx.geom_tol);
        pieces.erase(std::remove_if(pieces.begin(), pieces.end(),
            [](const SampledCurveData& d) { return d.points.size() < 2; }), pieces.end());

        if (pieces.empty()) {
            output.status = empty_status(false);
            return output;
        }

        MergeBranchPairs(pieces, wctx.geom_tol);
        Deduplicate(pieces, wctx.geom_tol);
        MergeBranchPairs(pieces, wctx.geom_tol);
        Deduplicate(pieces, wctx.geom_tol);
        DecimateToCap(pieces, config);
        for (auto& d : pieces) {
            FixOutputEndpointTangents(d);
        }

        // 8. Analytic recognition (in world space), analytic dedup, and result
        //    assembly with angular-coverage domains.
        double achieved = 0.0;
        for (auto& d : pieces) {
            for (const auto& p : d.points) {
                const Vec3 pn = norm.ToNormalized(p);
                const double inv_scale = (norm.scale > 0.0) ? (1.0 / norm.scale) : 1.0;
                achieved = std::max(achieved, QuadricGeomError(S, pn) * inv_scale);
                achieved = std::max(achieved, QuadricGeomError(T, pn) * inv_scale);
            }

            TrimmedCurve tc;
            tc.is_periodic = d.is_periodic;
            tc.orientation = CurveOrientation::Forward;

            bool recognized = false;
            if (config.recognize_analytic && d.points.size() >= 5) {
                const auto rec = recognize::RecognizeCurveFromPoints(d.points, config);
                if (rec.recognized) {
                    CurveGeometry g = rec.ToCurveGeometry();
                    if (d.is_periodic && (std::holds_alternative<CircleData>(g) ||
                                          std::holds_alternative<EllipseData>(g))) {
                        // Periodicity of a piece does not guarantee full-circle
                        // coverage: arc merging can produce a closed fragment.
                        // The domain comes from the actual angular coverage of
                        // the points.
                        const Vec2 span = AnalyticDomain(g, d.points);
                        // Angular coverage tolerance for domain emission: a
                        // span within kCoverageTol of 2π is promoted to the
                        // full [0, 2π] period.
                        constexpr double kCoverageTol = 0.05;
                        if (span[1] - span[0] >=
                            kTwoPi - kCoverageTol) {
                            tc.ParameterDomain = { 0.0, kTwoPi };
                        }
                        else {
                            tc.ParameterDomain = span;
                        }
                    }
                    else {
                        tc.ParameterDomain = AnalyticDomain(g, d.points);
                    }
                    if (AnalyticCurveOnQuadrics(g, tc.ParameterDomain, wctx,
                            d.points.size())) {
                        tc.geometry = std::move(g);
                        recognized = true;
                    }
                }
            }
            if (recognized &&
                !std::holds_alternative<CircleData>(tc.geometry) &&
                !std::holds_alternative<EllipseData>(tc.geometry)) {
                tc.is_periodic = false;
            }
            if (!recognized) {
                tc.ParameterDomain = { d.parameters.front(), FullLength(d) };
                tc.geometry = std::move(d);
            }
            output.curves.push_back(std::move(tc));
        }

        DeduplicateAnalytic(output.curves, std::max(wctx.geom_tol, scale.l_ref * 1e-9));
        output.curves.erase(
            std::remove_if(output.curves.begin(), output.curves.end(),
                [&](const TrimmedCurve& tc) {
                    return DuplicatesSingularPoint(tc, output.singular_points,
                                                     wctx.geom_tol);
                }),
            output.curves.end());

        output.achieved_error = achieved;
        if (config.absolute_tolerance > 0.0 && achieved > abs_tol
            && config.tolerance_mode == ToleranceMode::Strict) {
            output.status = ErrorCode::ToleranceNotMet;
        }
        else {
            output.status = ErrorCode::Success;
        }
        return output;
    }

    ErrorCode CheckIntersection(bool& isIntersected, const IntersectionInput& input, const SolverConfig& config) {
        isIntersected = false;
        if (!config.IsValid()) return ErrorCode::InvalidInput;

        const IntersectionOutput out = IntersectQuadrics(input, config);
        if (out.status == ErrorCode::InvalidInput) return ErrorCode::InvalidInput;
        if (out.status == ErrorCode::SurfacesCoincident) {
            isIntersected = true;
            return ErrorCode::Success;
        }
        if (!out.curves.empty() || !out.singular_points.empty()) {
            isIntersected = true;
            return ErrorCode::Success;
        }
        if (out.status == ErrorCode::ToleranceNotMet ||
            out.status == ErrorCode::IllConditioned ||
            out.status == ErrorCode::UnsupportedInput) {
            return out.status;
        }
        return ErrorCode::NoIntersection;
    }

} // namespace levins_lib