// =============================================================================
// levins_lib — pencil of quadrics and inertia-based classification
// =============================================================================
#include "levin_internal.h"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace levins_lib {
    namespace internal {
        namespace inertia {

            /// <summary>Classifies a quadric by the signs of its eigenvalues.</summary>
            /// <param name="eigenvalues">Four eigenvalues of the quadric matrix</param>
            /// <param name="tol">User tolerance folded into the zero threshold</param>
            /// <returns>Inertia type; Undefined when the input is not 4 eigenvalues</returns>
            InertiaType ClassifyInertia(
                const std::vector<double>& eigenvalues, double tol) {

                if (eigenvalues.size() != 4) return InertiaType::Undefined;

                double scale = 0.0;
                for (double e : eigenvalues) scale = std::max(scale, std::abs(e));

                const double eps = std::max(AdaptiveTolerance(scale), tol);

                int pos = 0, neg = 0;
                for (double e : eigenvalues) {
                    if (e > eps) ++pos;
                    else if (e < -eps) ++neg;
                }

                const int mx = std::max(pos, neg);
                const int mn = std::min(pos, neg);

                if (mx == 4 && mn == 0) return InertiaType::Inertia40;
                if (mx == 3 && mn == 0) return InertiaType::Inertia30;
                if (mx == 2 && mn == 2) return InertiaType::Inertia22;
                if (mx == 2 && mn == 1) return InertiaType::Inertia21;
                if (mx == 2 && mn == 0) return InertiaType::Inertia20;
                if (mx == 1 && mn == 1) return InertiaType::Inertia11;
                if (mx == 1 && mn == 0) return InertiaType::Inertia10;
                if (mx == 3 && mn == 1) return InertiaType::Inertia31;
                if (mx == 0 && mn == 0) return InertiaType::Inertia00;
                return InertiaType::Undefined;
            }

            /// <summary>Computes the eigendecomposition of a symmetric 4x4 matrix.</summary>
            /// <param name="M">Quadric matrix, symmetric within a scale-relative tolerance</param>
            /// <param name="eigenvalues">Output: four eigenvalues</param>
            /// <param name="eigenvectors">Output: matching eigenvectors as columns</param>
            /// <returns>Success; InvalidInput when M is not symmetric; InternalError when the solver fails</returns>
            ErrorCode ComputeEigendecomposition(
                const EMat4& M,
                std::vector<double>& eigenvalues,
                EMat4& eigenvectors) {

                const double sym_tol = std::max(kAbsoluteToleranceFloor,
                    1e-12 * M.cwiseAbs().maxCoeff());
                for (int i = 0; i < 4; ++i)
                    for (int j = i + 1; j < 4; ++j)
                        if (std::abs(M(i, j) - M(j, i)) > sym_tol)
                            return ErrorCode::InvalidInput;

                Eigen::SelfAdjointEigenSolver<EMat4> solver(M);
                if (solver.info() != Eigen::Success) return ErrorCode::InternalError;

                const auto eigs = solver.eigenvalues();
                eigenvalues.resize(4);
                for (int i = 0; i < 4; ++i) eigenvalues[i] = eigs[i];
                eigenvectors = solver.eigenvectors();
                return ErrorCode::Success;
            }

namespace {
            /// <summary>Scales the eigenvalues so that the largest magnitude is 1.</summary>
            void NormalizeQuadric(PencilQuadricData& quadric) {
                if (quadric.eigenvalues.empty()) return;

                auto max_it = std::max_element(
                    quadric.eigenvalues.begin(), quadric.eigenvalues.end(),
                    [](double a, double b) { return std::abs(a) < std::abs(b); });

                if (std::abs(*max_it) < kAbsoluteToleranceFloor) return;

                const double inv_max = 1.0 / std::abs(*max_it);
                for (double& e : quadric.eigenvalues) e *= inv_max;
            }

            /// <summary>Sorts the eigenvalues and matching eigenvectors by decreasing magnitude.</summary>
            void SortEigenvalues(PencilQuadricData& quadric) {
                if (quadric.eigenvalues.size() != 4) return;

                std::vector<std::size_t> indices(4);
                std::iota(indices.begin(), indices.end(), 0);

                std::sort(indices.begin(), indices.end(),
                    [&quadric](std::size_t i1, std::size_t i2) {
                        return std::abs(quadric.eigenvalues[i1]) > std::abs(quadric.eigenvalues[i2]);
                    });

                std::vector<double> SortedEigs(4);
                for (std::size_t i = 0; i < 4; ++i)
                    SortedEigs[i] = quadric.eigenvalues[indices[i]];
                quadric.eigenvalues = SortedEigs;

                EMat4 sorted_vecs = quadric.eigenvectors;
                for (std::size_t i = 0; i < 4; ++i)
                    sorted_vecs.col(i) = quadric.eigenvectors.col(indices[i]);
                quadric.eigenvectors = sorted_vecs;
            }

            /// <summary>Runs the per-member pipeline: decompose, normalize, sort, classify.</summary>
            /// <param name="q">Pencil member with the matrix already set</param>
            /// <param name="tol">User tolerance for the zero-eigenvalue threshold</param>
            /// <returns>true when the member is classified successfully</returns>
            bool ProcessSingleQuadric(PencilQuadricData& q, double tol) {
                if (ComputeEigendecomposition(q.matrix, q.eigenvalues, q.eigenvectors)
                    != ErrorCode::Success) return false;

                NormalizeQuadric(q);
                SortEigenvalues(q);
                q.zero_tol = std::max(AdaptiveTolerance(1.0), tol);

                q.inertia = ClassifyInertia(q.eigenvalues, tol);
                if (q.inertia == InertiaType::Undefined) return false;
                return true;
            }

            /// <summary>Checks that every entry of the matrix is finite.</summary>
            bool MatrixIsFinite(const EMat4& M) {
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j)
                        if (!std::isfinite(M(i, j))) return false;
                return true;
            }

            /// <summary>Classifies a pencil member and appends it, respecting the member cap.</summary>
            /// <param name="Q">Quadric matrix lambda*S - T (or S for the member at infinity)</param>
            /// <param name="lambda">Pencil parameter of the member</param>
            /// <param name="tol">User tolerance for classification</param>
            /// <param name="regular">Whether the member is a regular sample</param>
            /// <param name="at_infinity">Whether the member is the member at infinity</param>
            /// <param name="quadrics">Output member list</param>
            void TryAddMember(const EMat4& Q, double lambda, double tol,
                bool regular, bool at_infinity, std::vector<PencilQuadricData>& quadrics) {
                if (quadrics.size() >= kMaxPencilQuadrics) return;
                if (!MatrixIsFinite(Q)) return;

                PencilQuadricData q;
                q.lambda = lambda;
                q.matrix = Q;
                q.is_regular_sample = regular;
                q.is_at_infinity = at_infinity;
                if (ProcessSingleQuadric(q, tol)) quadrics.push_back(q);
            }

            /// <summary>Checks that a regular pencil member is non-degenerate.</summary>
            /// <remarks>
            /// A regular member must be non-singular: the determinant is tested
            /// relative to the matrix scale so that a lambda near a root of the
            /// pencil polynomial is not mistaken for a (2,2) member.
            /// </remarks>
            bool RegularMemberOk(const EMat4& Q, double tol) {
                const double scale = std::max(Q.cwiseAbs().maxCoeff(), 1e-300);
                const double det = Q.determinant();
                const double det_scale = scale * scale * scale * scale;
                return std::abs(det) > std::max(tol, 1e-12) * det_scale;
            }

            /// <summary>Returns the largest absolute coefficient of a polynomial.</summary>
            double PolyMaxAbsVal(const std::vector<double>& c) {
                double m = 0.0;
                for (const double x : c) m = std::max(m, std::abs(x));
                return m;
            }
}  // namespace

            /// <summary>Builds the classified members of the pencil det(lambda*S - T).</summary>
            /// <param name="S">First quadric matrix</param>
            /// <param name="T">Second quadric matrix</param>
            /// <param name="tol">User tolerance for roots and classification</param>
            /// <param name="use_dd">Whether to compute the pencil polynomial in double-double</param>
            /// <returns>
            /// Singular members at the real roots, the member at infinity, and
            /// regular (2,2) members covering the remaining RP^1 intervals;
            /// empty when S or T is not symmetric.
            /// </returns>
            std::vector<PencilQuadricData> BuildPencil(
                const EMat4& S, const EMat4& T, double tol, bool use_dd) {

                const double sym_tol = std::max(kAbsoluteToleranceFloor,
                    1e-12 * std::max(S.cwiseAbs().maxCoeff(), T.cwiseAbs().maxCoeff()));
                for (int i = 0; i < 4; ++i)
                    for (int j = i + 1; j < 4; ++j)
                        if (std::abs(S(i, j) - S(j, i)) > sym_tol ||
                            std::abs(T(i, j) - T(j, i)) > sym_tol)
                            return {};

                std::vector<PencilQuadricData> quadrics;
                quadrics.reserve(kMaxPencilQuadrics);

                // A shared positive scale preserves the lambda parameter.
                const double common = std::max({ S.cwiseAbs().maxCoeff(),
                    T.cwiseAbs().maxCoeff(), 1e-300 });
                const EMat4 Sn = S / common;
                const EMat4 Tn = T / common;

                std::vector<double> coefs;
                std::vector<DD> coefs_dd;
                bool degenerate = false;
                if (use_dd) {
                    math::ComputePencilPolynomialDd(Sn, Tn, coefs_dd);
                    double max_coef = 0.0;
                    for (const auto& c : coefs_dd) max_coef = std::max(max_coef, DdAbs(c));
                    degenerate = (max_coef < 1e-300);
                    if (!degenerate) {
                        coefs.reserve(coefs_dd.size());
                        for (const auto& c : coefs_dd)
                            coefs.push_back(DdToDouble(c) / max_coef);
                    }
                }
                else {
                    math::ComputePencilPolynomial(Sn, Tn, coefs);
                    const double max_coef = PolyMaxAbsVal(coefs);
                    degenerate = (max_coef < 1e-300);
                    if (!degenerate) {
                        for (double& c : coefs) c /= max_coef;
                    }
                }

                if (degenerate) {
                    // det(lambda*S - T) == 0: degenerate pencil.
                    TryAddMember(-Tn, 0.0, tol, true, false, quadrics);
                    TryAddMember(Sn, 0.0, tol, true, true, quadrics);
                    TryAddMember(Sn - Tn, 1.0, tol, true, false, quadrics);
                    return quadrics;
                }

                auto roots_with_mult = math::RealRootsWithMultiplicity(coefs, tol);
                std::vector<double> roots;
                roots.reserve(roots_with_mult.size());
                for (const auto& r : roots_with_mult) {
                    double value = r.value;
                    if (use_dd) {
                        value = math::PolishRootDd(coefs_dd, value, std::max(tol, 1e-15));
                    }
                    roots.push_back(value);
                }
                std::sort(roots.begin(), roots.end());
                // Merge near-coincident roots: a multiple root of the pencil
                // polynomial is polished from several starting values and can
                // come back as values a few ulps apart. Collapsing values that
                // agree within the relative 1e-12 window emits each multiple
                // root as a single lambda, so the singular member it defines
                // is added once.
                roots.erase(std::unique(roots.begin(), roots.end(),
                    [](double a, double b) {
                        return std::abs(a - b) <= 1e-12 * std::max(1.0, std::max(std::abs(a), std::abs(b)));
                    }), roots.end());

                // 1. Singular members: cones, plane pairs, points. The zero
                // eigenvalue of a pencil member is polished only to ~sqrt(eps),
                // so classification uses the relaxed threshold kSingularZeroTol.
                const double singular_tol = std::max(tol, kSingularZeroTol);
                for (double lambda : roots) {
                    TryAddMember(lambda * Sn - Tn, lambda, singular_tol, false, false, quadrics);
                }
                // Member at infinity: S.
                TryAddMember(Sn, 0.0, singular_tol, false, true, quadrics);

                // 2. Regular ruled (2,2) members over the RP^1 intervals.
                //    When the midpoint sample fails, the interval is dosed in
                //    quarters so that no RP^1 interval is left without a member.
                auto add_regular = [&](double lambda, bool at_infinity) -> bool {
                    const EMat4 Q = at_infinity ? Sn : (lambda * Sn - Tn);
                    if (!RegularMemberOk(Q, tol)) return false;

                    PencilQuadricData q;
                    q.lambda = lambda;
                    q.matrix = Q;
                    q.is_regular_sample = true;
                    q.is_at_infinity = at_infinity;
                    if (!ProcessSingleQuadric(q, tol)) return false;
                    if (q.inertia != InertiaType::Inertia22) return false;
                    quadrics.push_back(std::move(q));
                    return true;
                };

                auto fill_interval = [&](double lo, double hi) {
                    if (add_regular(0.5 * (lo + hi), false)) return;
                    for (double f : { 0.25, 0.75 }) {
                        if (add_regular(lo + f * (hi - lo), false)) return;
                    }
                };

                if (roots.empty()) {
                    fill_interval(0.0, 1.0);
                    add_regular(-1.0, false);
                    add_regular(2.0, false);
                    add_regular(0.0, true);
                }
                else {
                    const double left = roots.front() - std::max(1.0, std::abs(roots.front()));
                    fill_interval(left, roots.front());
                    for (size_t i = 0; i + 1 < roots.size(); ++i)
                        fill_interval(roots[i], roots[i + 1]);
                    const double right = roots.back() + std::max(1.0, std::abs(roots.back()));
                    fill_interval(roots.back(), right);
                    add_regular(0.0, true);
                }

                return quadrics;
            }

        } // namespace inertia
    } // namespace internal
} // namespace levins_lib