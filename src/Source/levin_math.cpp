// =============================================================================
// levins_lib — mathematical core
// (polynomials, roots, Horner scheme, Sturm theorem, pencil polynomial)
// Dependency: Eigen (included only through levin_internal.h)
// =============================================================================
#include "levin_internal.h"
#include <algorithm>
#include <complex>
#include <cmath>

namespace levins_lib {
    namespace internal {
        namespace math {

            // =============================================================================
            // Internal module constants
            // =============================================================================

namespace {
            /// Relative backward-residual threshold for accepting a root (double stage).
            /// A root is Accepted if |P(x)| <= kBackwardErr * Σ|c_i·x^i|.
            constexpr double kBackwardErr = 1e-8;

            /// Relative residual threshold in double-double arithmetic.
            /// A true (including multiple) root after polishing gives |P(x)| ~ eps·Σ|c_i x^i|;
            /// a spurious root from a complex pair with |Im| > ~3e-7 gives |P(x)| ~ Im² > 1e-13.
            constexpr double kResidualDD = 1e-13;

            /// Lower threshold for the imaginary part. A multiple root of order m
            /// splits into a cluster with spread ~eps^(1/m): ~1e-8 for m=2,
            /// ~1e-5 for m=3. The threshold 1e-6 keeps double roots (tangencies);
            /// candidates with a larger imaginary part go through cluster
            /// recovery with a residual check.
            constexpr double kImagFloor = 1e-6;

            /// Upper relative threshold for the imaginary part in cluster recovery
            /// of missed multiple roots (cluster spread of a root of multiplicity
            /// 4 is ~1e-4).
            constexpr double kClusterImagRel = 1e-2;

            /// Relative tolerance for trimming leading zero coefficients
            /// (see TrimPoly).
            constexpr double kTrimRel = 1e-14;
}  // namespace

            // =============================================================================
            // Horner scheme
            // =============================================================================

            /// <summary>
            /// Evaluates a polynomial by the Horner scheme without allocations.
            /// Coefficients in ascending degree: c[0] + c[1]*x + ... + c[n]*x^n.
            /// </summary>
            double HornerEval(const std::vector<double>& c, double x) {
                if (c.empty()) return 0.0;
                double p = c.back();
                for (int i = static_cast<int>(c.size()) - 2; i >= 0; --i) {
                    p = p * x + c[i];
                }
                return p;
            }

            /// <summary>
            /// Evaluates a polynomial and its derivatives up to order maxOrder
            /// in one pass of the extended Horner scheme.
            /// </summary>
            /// <returns>Array: [0]=P(x), [1]=P'(x), [2]=P''(x), ...</returns>
            std::vector<double> HornerDerivatives(
                const std::vector<double>& c, double x, int maxOrder) {

                if (maxOrder < 0) return {};
                std::vector<double> result(static_cast<size_t>(maxOrder) + 1, 0.0);
                if (c.empty()) return result;

                const size_t sz = c.size();
                const size_t deg = sz - 1;
                const size_t order = std::min(static_cast<size_t>(maxOrder), deg);

                result[0] = c[deg];
                for (size_t j = deg; j > 0; --j) {
                    const size_t szmj = sz - j;
                    const size_t limit = std::min(order, szmj);
                    for (size_t i = limit; i > 0; --i) {
                        result[i] = result[i] * x + result[i - 1];
                    }
                    result[0] = result[0] * x + c[j - 1];
                }

                // The result holds P^(k)/k! — multiply by factorials
                double factorial = 1.0;
                for (size_t k = 2; k <= order; ++k) {
                    factorial *= static_cast<double>(k);
                    result[k] *= factorial;
                }
                return result;
            }

            // =============================================================================
            // Coefficient preparation
            // =============================================================================

            /// <summary>
            /// Returns the effective degree of a polynomial, ignoring leading
            /// zero coefficients.
            /// </summary>
            /// <returns>Polynomial degree, or -1 for the zero polynomial</returns>
            int EffectiveDegree(const std::vector<double>& c, double tol) {
                for (int i = static_cast<int>(c.size()) - 1; i >= 0; --i) {
                    if (std::abs(c[i]) > tol) return i;
                }
                return -1;
            }

namespace {
            /// <summary>Largest absolute coefficient (polynomial scale).</summary>
            double PolyMaxAbs(const std::vector<double>& c) {
                double s = 0.0;
                for (const double x : c) s = std::max(s, std::abs(x));
                return s;
            }

            /// <summary>
            /// Σ|c_i|·|x|^i by the Horner scheme — scale of the polynomial terms
            /// at a point. Used as the denominator of the relative backward
            /// residual.
            /// </summary>
            double PolyAbsTerms(const std::vector<double>& c, double x) {
                if (c.empty()) return 0.0;
                const double ax = std::abs(x);
                double p = std::abs(c.back());
                for (int i = static_cast<int>(c.size()) - 2; i >= 0; --i) {
                    p = p * ax + std::abs(c[i]);
                }
                return p;
            }

            /// <summary>
            /// Relative trimming of leading zero coefficients: the cut tolerance
            /// is max(|c|max * kTrimRel, 1e-300). The relative floor keeps the
            /// significant high-order terms of small-scale polynomials, which an
            /// absolute floor would discard.
            /// </summary>
            void TrimPoly(std::vector<double>& p) {
                const double s = PolyMaxAbs(p);
                const double tol = std::max(s * kTrimRel, 1e-300);
                while (p.size() > 1 && std::abs(p.back()) <= tol) p.pop_back();
            }
}  // namespace

            // =============================================================================
            // Companion matrix and root finding
            // =============================================================================

namespace {
            /// <summary>Builds the companion matrix of a monic polynomial.</summary>
            EMatX CompanionMatrix(const std::vector<double>& monic) {
                const int n = static_cast<int>(monic.size()) - 1;
                EMatX m = EMatX::Zero(n, n);
                for (int k = 0; k < n - 1; ++k) m(k, k + 1) = 1.0;
                for (int k = 0; k < n; ++k) m(n - 1, k) = -monic[k];
                return m;
            }

            /// <summary>
            /// Finds all complex roots as the eigenvalues of the companion matrix.
            /// </summary>
            std::vector<std::complex<double>> all_complex_roots(
                const std::vector<double>& c, double tol) {

                std::vector<std::complex<double>> roots;

                const int deg = EffectiveDegree(c, tol);
                if (deg < 1) return roots;

                const double lead = c[static_cast<size_t>(deg)];
                if (std::abs(lead) < 1e-300) return roots;

                std::vector<double> monic(static_cast<size_t>(deg) + 1);
                for (int i = 0; i <= deg; ++i) {
                    monic[static_cast<size_t>(i)] = c[static_cast<size_t>(i)] / lead;
                }

                const EMatX comp = CompanionMatrix(monic);
                Eigen::EigenSolver<EMatX> solver(comp, /*computeEigenvectors=*/false);
                if (solver.info() != Eigen::Success) return roots;

                const auto eigenvalues = solver.eigenvalues();
                roots.reserve(static_cast<size_t>(eigenvalues.size()));
                for (int i = 0; i < eigenvalues.size(); ++i) {
                    roots.emplace_back(eigenvalues(i).real(), eigenvalues(i).imag());
                }
                return roots;
            }
}  // namespace

            // =============================================================================
            // Root polishing by the Newton-Raphson method
            // =============================================================================

namespace {
            /// <summary>
            /// Polishes a root by the Newton-Raphson method with multiplicity.
            /// For a root of multiplicity m the step is: x -= m * P(x) / P'(x).
            /// </summary>
            double PolishRoot(const std::vector<double>& c, double root,
                int multiplicity, double tol) {
                constexpr int kMaxIterations = 20;
                double x = root;
                if (multiplicity < 1) multiplicity = 1;

                for (int iter = 0; iter < kMaxIterations; ++iter) {
                    const auto vals = HornerDerivatives(c, x, 1);
                    const double p = vals[0];
                    const double dp = vals[1];
                    if (std::abs(dp) < 1e-300) break;

                    const double step = static_cast<double>(multiplicity) * p / dp;
                    x -= step;
                    if (!std::isfinite(x)) return root;
                    if (std::abs(step) < tol * std::max(1.0, std::abs(x))) break;
                }
                return x;
            }

            /// <summary>
            /// Root check by the relative backward residual (double stage).
            /// </summary>
            bool RootResidualOk(const std::vector<double>& c, double x) {
                if (!std::isfinite(x)) return false;
                const double terms = PolyAbsTerms(c, x);
                const double val = std::abs(HornerEval(c, x));
                if (terms <= 0.0) return val <= 0.0;
                return val <= kBackwardErr * terms;
            }

            /// <summary>
            /// Root check by the residual in double-double arithmetic.
            /// The DD estimate of |P(x)| separates a true root
            /// (residual at the coefficient-noise level ~eps·Σ|c_i x^i|)
            /// from a spurious root of a complex pair (residual ~Im²·Σ|c_i x^i|).
            /// </summary>
            bool RootResidualOkDd(const std::vector<double>& c, double x) {
                if (!std::isfinite(x)) return false;
                DD p{};
                const DD xd = DdFromDouble(x);
                for (int i = static_cast<int>(c.size()) - 1; i >= 0; --i) {
                    p = DdAdd(DdMul(p, xd), DdFromDouble(c[static_cast<size_t>(i)]));
                }
                long double terms = 0.0L;
                long double xp = 1.0L;
                const long double ax = static_cast<long double>(std::abs(x));
                for (const double ci : c) {
                    terms += static_cast<long double>(std::abs(ci)) * xp;
                    xp *= ax;
                }
                if (terms <= 0.0L) return DdToDouble(p) == 0.0;
                return DdAbs(p) <= kResidualDD * static_cast<double>(terms);
            }
}  // namespace

            // =============================================================================
            // Grouping roots by multiplicity
            // =============================================================================

namespace {
            /// <summary>
            /// Groups sorted roots: close roots merge into one with a multiplicity
            /// equal to the number of merged values. The group value is averaged.
            /// </summary>
            std::vector<RootWithMultiplicity> GroupRoots(
                std::vector<double> sorted_roots, double tol) {

                std::vector<RootWithMultiplicity> groups;
                if (sorted_roots.empty()) return groups;

                groups.push_back({ sorted_roots.front(), 1 });
                for (size_t i = 1; i < sorted_roots.size(); ++i) {
                    const double gap = std::abs(sorted_roots[i] - groups.back().value);
                    const double local_tol = tol * std::max(1.0, std::abs(sorted_roots[i]));
                    if (gap <= local_tol) {
                        const int n = groups.back().multiplicity;
                        groups.back().value = (groups.back().value * n + sorted_roots[i]) / (n + 1);
                        groups.back().multiplicity += 1;
                    }
                    else {
                        groups.push_back({ sorted_roots[i], 1 });
                    }
                }
                return groups;
            }
}  // namespace

            // =============================================================================
            // Root finding: cluster recovery of missed multiple roots
            // =============================================================================

            /// Complex root candidate with a small imaginary part kept aside
            /// for cluster recovery.
            struct ComplexCandidate {
                double re = 0.0;
                double im = 0.0;
            };

namespace {
            /// <summary>
            /// Groups candidates with a small imaginary part by their real parts.
            /// A cluster of a root of multiplicity m spreads over a circle of
            /// radius ~eps^(1/m), so the merge tolerance is tied to the imaginary
            /// part of the pair.
            /// </summary>
            std::vector<RootWithMultiplicity> ClusterCandidates(
                const std::vector<ComplexCandidate>& cands) {
                std::vector<ComplexCandidate> sorted = cands;
                std::sort(sorted.begin(), sorted.end(),
                    [](const ComplexCandidate& a, const ComplexCandidate& b) {
                        return a.re < b.re;
                    });
                std::vector<std::vector<ComplexCandidate>> clusters;
                for (const auto& cand : sorted) {
                    if (!clusters.empty()) {
                        auto& cur = clusters.back();
                        const double gap_tol = 4.0 * std::max(std::abs(cur.back().im),
                            std::abs(cand.im)) + 1e-12;
                        if (std::abs(cand.re - cur.back().re) <=
                            gap_tol * std::max(1.0, std::abs(cand.re))) {
                            cur.push_back(cand);
                            continue;
                        }
                    }
                    clusters.push_back({ cand });
                }

                std::vector<RootWithMultiplicity> groups;
                for (const auto& cl : clusters) {
                    double sum = 0.0;
                    for (const auto& cand : cl) sum += cand.re;
                    groups.push_back({ sum / static_cast<double>(cl.size()),
                        static_cast<int>(cl.size()) });
                }
                return groups;
            }

            /// <summary>
            /// Number of distinct real roots on [-R, R] by the Sturm theorem.
            /// R is the Cauchy bound; for a polynomial with multiple roots the
            /// Sturm chain terminates at gcd(P, P') and counts distinct roots.
            /// </summary>
            int SturmDistinctRealRoots(const std::vector<double>& c, double tol) {
                double lead = 0.0;
                double max_other = 0.0;
                if (!c.empty()) lead = std::abs(c.back());
                for (size_t i = 0; i + 1 < c.size(); ++i)
                    max_other = std::max(max_other, std::abs(c[i]));
                if (!(lead > 0.0)) return 0;
                const double radius = 1.0 + max_other / lead;
                const auto count = CountRealRootsOnInterval(c, -radius, radius, tol);
                return count.value_or(0);
            }
}  // namespace

            /// <summary>
            /// Finds all real roots of a polynomial with polishing and grouping
            /// by multiplicity.
            /// Pipeline: normalization -> companion matrix -> selection of real roots ->
            ///           grouping -> polishing -> residual check (DD) ->
            ///           Sturm control -> cluster recovery of multiple roots.
            /// </summary>
            std::vector<RootWithMultiplicity> RealRootsWithMultiplicity(
                const std::vector<double>& c, double tol) {

                if (c.empty()) return {};

                // Step 0: normalization — removes the dependence of tolerances
                // on the data scale
                const double cscale = PolyMaxAbs(c);
                if (cscale <= 0.0) return {};
                std::vector<double> cn = c;
                for (double& x : cn) x /= cscale;
                TrimPoly(cn);

                // Step 1: all complex roots
                const auto complex_roots = all_complex_roots(cn, tol);
                if (complex_roots.empty()) return {};

                // Step 2: selection of real roots (threshold by root magnitude,
                // not by coefficient scale)
                // Candidates with |Im| slightly above the threshold are kept
                // for cluster recovery.
                std::vector<double> real_vals;
                std::vector<ComplexCandidate> cluster_cands;
                real_vals.reserve(complex_roots.size());
                for (const auto& r : complex_roots) {
                    const double rel = std::max(1.0, std::abs(r.real()));
                    const double imag_tol = std::max(tol, kImagFloor) * rel;
                    if (std::abs(r.imag()) <= imag_tol) {
                        real_vals.push_back(r.real());
                    }
                    else if (std::abs(r.imag()) <= kClusterImagRel * rel) {
                        cluster_cands.push_back({ r.real(), r.imag() });
                    }
                }
                if (real_vals.empty() && cluster_cands.empty()) return {};

                // Step 3: sorting and grouping by multiplicity
                std::sort(real_vals.begin(), real_vals.end());
                auto groups = GroupRoots(std::move(real_vals), tol);

                // Step 4: polishing + backward residual check (double, then DD)
                std::vector<RootWithMultiplicity> result;
                result.reserve(groups.size());
                for (auto& g : groups) {
                    g.value = PolishRoot(cn, g.value, g.multiplicity, tol);
                    if (RootResidualOk(cn, g.value) && RootResidualOkDd(cn, g.value))
                        result.push_back(g);
                }
                std::sort(result.begin(), result.end(),
                    [](const RootWithMultiplicity& a, const RootWithMultiplicity& b) {
                        return a.value < b.value;
                    });

                // Step 5: cluster recovery of multiple roots and completeness
                // control by Sturm. A cluster near an Accepted root raises its
                // multiplicity (companion points of a root of multiplicity m
                // spread into complex directions ~eps^(1/m)); a new root is
                // added only when Sturm requires more distinct roots than found.
                if (cluster_cands.empty()) return result;
                const int expected = SturmDistinctRealRoots(cn, tol);

                for (auto& raw : ClusterCandidates(cluster_cands)) {
                    auto ub = std::lower_bound(result.begin(), result.end(), raw.value,
                        [](const RootWithMultiplicity& a, double v) { return a.value < v; });
                    const double merge_tol =
                        std::max(10.0 * tol, 1e-3) * std::max(1.0, std::abs(raw.value));
                    RootWithMultiplicity* target = nullptr;
                    if (ub != result.end() &&
                        std::abs(ub->value - raw.value) <= merge_tol) {
                        target = &*ub;
                    }
                    else if (ub != result.begin()) {
                        auto prev = std::prev(ub);
                        if (std::abs(prev->value - raw.value) <= merge_tol) target = &*prev;
                    }

                    const int total_mult = (target != nullptr)
                        ? target->multiplicity + raw.multiplicity
                        : raw.multiplicity;
                    const double value = PolishRoot(cn, raw.value, total_mult, tol);
                    if (!RootResidualOk(cn, value) || !RootResidualOkDd(cn, value)) continue;

                    if (target != nullptr) {
                        target->value = value;
                        target->multiplicity = std::max(target->multiplicity, total_mult);
                    }
                    else if (expected > static_cast<int>(result.size())) {
                        result.insert(ub, {value, total_mult});
                    }
                }

                std::sort(result.begin(), result.end(),
                    [](const RootWithMultiplicity& a, const RootWithMultiplicity& b) {
                        return a.value < b.value;
                    });
                return result;
            }

            /// <summary>
            /// Finds all real roots of a polynomial (simplified interface
            /// without multiplicities).
            /// </summary>
            std::vector<double> RealRoots(const std::vector<double>& c, double tol) {
                const auto with_mult = RealRootsWithMultiplicity(c, tol);
                std::vector<double> result;
                result.reserve(with_mult.size());
                for (const auto& r : with_mult) result.push_back(r.value);
                return result;
            }

            // =============================================================================
            // Sturm theorem: exact count of real roots on an interval
            // =============================================================================

namespace {
            /// <summary>
            /// Polynomial division with remainder:
            /// dividend = quotient * divisor + remainder.
            /// Returns the remainder. Coefficients in ascending degree.
            /// </summary>
            std::vector<double> PolyMod(
                const std::vector<double>& dividend,
                const std::vector<double>& divisor) {

                int deg_a = static_cast<int>(dividend.size()) - 1;
                int deg_b = static_cast<int>(divisor.size()) - 1;
                while (deg_a >= 0 && std::abs(dividend[deg_a]) < 1e-300) --deg_a;
                while (deg_b >= 0 && std::abs(divisor[deg_b]) < 1e-300) --deg_b;

                if (deg_a < 0 || deg_b < 0 || deg_a < deg_b) return dividend;

                std::vector<double> rem = dividend;
                rem.resize(static_cast<size_t>(deg_a) + 1);

                const double lead_b = divisor[static_cast<size_t>(deg_b)];
                if (std::abs(lead_b) < 1e-300) return dividend;

                for (int i = deg_a; i >= deg_b; --i) {
                    const double coeff = rem[static_cast<size_t>(i)] / lead_b;
                    for (int j = 0; j <= deg_b; ++j) {
                        rem[static_cast<size_t>(i - deg_b + j)] -= coeff * divisor[static_cast<size_t>(j)];
                    }
                }
                TrimPoly(rem);
                return rem;
            }
}  // namespace

            /// <summary>
            /// Builds the Sturm chain: P_0 = P, P_1 = P', P_{k+1} = -rem(P_{k-1}, P_k).
            /// </summary>
            std::vector<std::vector<double>> sturm_chain(
                const std::vector<double>& c, double tol) {

                std::vector<std::vector<double>> chain;
                if (c.empty()) return chain;

                std::vector<double> p0 = c;
                while (p0.size() > 1 && std::abs(p0.back()) < tol) p0.pop_back();
                if (p0.size() <= 1) return chain;

                std::vector<double> p1(p0.size() - 1);
                for (size_t i = 1; i < p0.size(); ++i) {
                    p1[i - 1] = p0[i] * static_cast<double>(i);
                }
                while (p1.size() > 1 && std::abs(p1.back()) < tol) p1.pop_back();
                if (p1.empty()) return chain;

                chain.push_back(std::move(p0));
                chain.push_back(std::move(p1));

                constexpr int kMaxChainLength = 32;
                for (int iter = 0; iter < kMaxChainLength; ++iter) {
                    const auto& prev = chain[chain.size() - 2];
                    const auto& curr = chain[chain.size() - 1];

                    std::vector<double> rem = PolyMod(prev, curr);

                    bool is_zero = true;
                    for (const double x : rem) {
                        if (std::abs(x) > tol) { is_zero = false; break; }
                    }
                    if (is_zero) break;

                    for (double& x : rem) x = -x;
                    chain.push_back(std::move(rem));
                    if (chain.back().size() == 1) break;
                }
                return chain;
            }

            /// <summary>
            /// Counts sign variations of the Sturm chain at a point t.
            /// Zero values (within the tolerance) are ignored.
            /// </summary>
            int SignVariations(
                const std::vector<std::vector<double>>& chain, double t, double tol) {

                if (chain.empty()) return 0;

                int variations = 0;
                int last_sign = 0;
                for (const auto& poly : chain) {
                    const double val = HornerEval(poly, t);
                    int current_sign = 0;
                    if (val > tol) current_sign = 1;
                    else if (val < -tol) current_sign = -1;

                    if (current_sign != 0) {
                        if (last_sign != 0 && current_sign != last_sign) ++variations;
                        last_sign = current_sign;
                    }
                }
                return variations;
            }

            /// <summary>
            /// Number of distinct real roots on the interval (a, b] by the Sturm
            /// theorem: N = V(a) - V(b). Used as a validator of the
            /// companion-matrix results.
            /// </summary>
            std::optional<int> CountRealRootsOnInterval(
                const std::vector<double>& c, double a, double b, double tol) {

                if (a >= b) return std::nullopt;
                const auto chain = sturm_chain(c, tol);
                if (chain.empty()) return std::nullopt;

                const int va = SignVariations(chain, a, tol);
                const int vb = SignVariations(chain, b, tol);
                return va - vb;
            }

            // =============================================================================
            // Coefficients of the pencil polynomial det(λS − T)
            //
            //   det(λS − T) = c₀ + c₁λ + c₂λ² + c₃λ³ + c₄λ⁴
            //
            // Row i of (λS − T) is λ·s_i − t_i. By multilinearity of the
            // determinant, a term with k rows taken from (−T) and (4−k) rows
            // from λS contributes
            //
            //     λ^(4−k) · (−1)^k · det(mixed matrix).
            //
            // Hence (m = 4−k is the degree of λ, k = 4−m is the number of T rows):
            //
            //     c₀ : k=4, sign +  →  det(T)
            //     c₁ : k=3, sign −  →  −Σ det(1 row of S, 3 rows of T)
            //     c₂ : k=2, sign +  →  +Σ det(2 rows of S, 2 rows of T)
            //     c₃ : k=1, sign −  →  −Σ det(3 rows of S, 1 row of T)
            //     c₄ : k=0, sign +  →  det(S)
            //
            // c₁ is assembled from determinants with exactly one row of S;
            // one row of T instead swaps the coefficient roles and yields the
            // reversed polynomial (roots 1/λ instead of λ). For two cylinders
            // det(S)=det(T)=0, so both non-zero roots follow from c₁ and c₃
            // alone.
            // =============================================================================
            /// <summary>
            /// Fills coefs with the coefficients c₀..c₄ of det(λS − T) in
            /// ascending powers of λ.
            /// </summary>
            void ComputePencilPolynomial(
                const EMat4& S, const EMat4& T, std::vector<double>& coefs) {

                coefs.assign(5, 0.0);

                EVec4 s[4], t[4];
                for (int i = 0; i < 4; ++i) {
                    s[i] = S.row(i);
                    t[i] = T.row(i);
                }

                auto det = [](const EVec4& r0, const EVec4& r1,
                    const EVec4& r2, const EVec4& r3) {
                        EMat4 m;
                        m.row(0) = r0; m.row(1) = r1;
                        m.row(2) = r2; m.row(3) = r3;
                        return m.determinant();
                    };

                coefs[0] = T.determinant();

                // c₁ : exactly one row of S, three of T
                coefs[1] = -(det(s[0], t[1], t[2], t[3]) +
                    det(t[0], s[1], t[2], t[3]) +
                    det(t[0], t[1], s[2], t[3]) +
                    det(t[0], t[1], t[2], s[3]));

                // c₂ : exactly two rows of S, two of T
                coefs[2] = det(s[0], s[1], t[2], t[3]) +
                    det(s[0], t[1], s[2], t[3]) +
                    det(s[0], t[1], t[2], s[3]) +
                    det(t[0], s[1], s[2], t[3]) +
                    det(t[0], s[1], t[2], s[3]) +
                    det(t[0], t[1], s[2], s[3]);

                // c₃ : exactly three rows of S, one of T
                coefs[3] = -(det(t[0], s[1], s[2], s[3]) +
                    det(s[0], t[1], s[2], s[3]) +
                    det(s[0], s[1], t[2], s[3]) +
                    det(s[0], s[1], s[2], t[3]));

                coefs[4] = S.determinant();
            }

namespace {
            // =============================================================================
            // det(lambda*S - T) in double-double
            // =============================================================================
            /// <summary>Determinant of a 3x3 matrix in double-double arithmetic
            /// (row-major m[3][3]).</summary>
            DD Det3Dd(const DD m[3][3]) {
                const DD a = DdMul(m[0][0], DdSub(DdMul(m[1][1], m[2][2]),
                    DdMul(m[1][2], m[2][1])));
                const DD b = DdMul(m[0][1], DdSub(DdMul(m[1][0], m[2][2]),
                    DdMul(m[1][2], m[2][0])));
                const DD c = DdMul(m[0][2], DdSub(DdMul(m[1][0], m[2][1]),
                    DdMul(m[1][1], m[2][0])));
                return DdAdd(DdSub(a, b), c);
            }

            /// <summary>Determinant of a 4x4 matrix in double-double arithmetic
            /// by cofactor expansion along the first row (rows r[4][4]).</summary>
            DD Det4Dd(const DD r[4][4]) {
                DD sum{};
                for (int j = 0; j < 4; ++j) {
                    DD minor[3][3];
                    int mi = 0;
                    for (int i = 1; i < 4; ++i) {
                        int mj = 0;
                        for (int k = 0; k < 4; ++k) {
                            if (k == j) continue;
                            minor[mi][mj++] = r[i][k];
                        }
                        ++mi;
                    }
                    DD term = DdMul(r[0][j], Det3Dd(minor));
                    if (j % 2 == 1) term = DdNeg(term);
                    sum = DdAdd(sum, term);
                }
                return sum;
            }
}  // namespace

            /// <summary>
            /// Coefficients c₀..c₄ of det(λS − T) computed in double-double
            /// arithmetic; the term structure matches ComputePencilPolynomial.
            /// </summary>
            void ComputePencilPolynomialDd(const EMat4& S, const EMat4& T,
                std::vector<DD>& coefs) {
                coefs.assign(5, DD{});
                DD s[4][4], t[4][4];
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        s[i][j] = DdFromDouble(S(i, j));
                        t[i][j] = DdFromDouble(T(i, j));
                    }
                }
                auto det = [](const DD r0[4], const DD r1[4],
                    const DD r2[4], const DD r3[4]) {
                    DD m[4][4];
                    for (int j = 0; j < 4; ++j) {
                        m[0][j] = r0[j]; m[1][j] = r1[j];
                        m[2][j] = r2[j]; m[3][j] = r3[j];
                    }
                    return Det4Dd(m);
                };

                coefs[0] = det(t[0], t[1], t[2], t[3]);
                coefs[1] = DdNeg(DdAdd(DdAdd(det(s[0], t[1], t[2], t[3]),
                    det(t[0], s[1], t[2], t[3])),
                    DdAdd(det(t[0], t[1], s[2], t[3]), det(t[0], t[1], t[2], s[3]))));
                coefs[2] = DdAdd(DdAdd(DdAdd(det(s[0], s[1], t[2], t[3]),
                    det(s[0], t[1], s[2], t[3])),
                    DdAdd(det(s[0], t[1], t[2], s[3]), det(t[0], s[1], s[2], t[3]))),
                    DdAdd(det(t[0], s[1], t[2], s[3]), det(t[0], t[1], s[2], s[3])));
                coefs[3] = DdNeg(DdAdd(DdAdd(det(t[0], s[1], s[2], s[3]),
                    det(s[0], t[1], s[2], s[3])),
                    DdAdd(det(s[0], s[1], t[2], s[3]), det(s[0], s[1], s[2], t[3]))));
                coefs[4] = det(s[0], s[1], s[2], s[3]);
            }

namespace {
            /// <summary>Horner evaluation of a double-double polynomial at x.</summary>
            DD DdPolyEval(const std::vector<DD>& c, DD x) {
                DD p{};
                for (int i = static_cast<int>(c.size()) - 1; i >= 0; --i)
                    p = DdAdd(DdMul(p, x), c[static_cast<size_t>(i)]);
                return p;
            }

            /// <summary>Coefficients of the derivative of a double-double
            /// polynomial.</summary>
            std::vector<DD> DdPolyDerivative(const std::vector<DD>& c) {
                if (c.size() <= 1) return { DD{} };
                std::vector<DD> d(c.size() - 1);
                for (size_t i = 1; i < c.size(); ++i)
                    d[i - 1] = DdMul(DdFromDouble(static_cast<double>(i)), c[i]);
                return d;
            }
}  // namespace

            /// <summary>
            /// Polishes a root of the pencil polynomial in double-double
            /// arithmetic. Multiplicity is estimated from the first derivative
            /// whose value exceeds 1e-6 of the term scale; the Newton step is
            /// scaled by it.
            /// </summary>
            /// <returns>Polished root</returns>
            double PolishRootDd(const std::vector<DD>& coefs, double root, double tol) {
                if (coefs.size() <= 1) return root;
                auto derivs = DdPolyDerivative(coefs);
                DD x = DdFromDouble(root);
                const double xabs = std::max(1.0, std::abs(root));
                long double scale_ld = 0.0L;
                long double xp = 1.0L;
                for (const auto& c : coefs) {
                    scale_ld += static_cast<long double>(DdAbs(c)) * xp;
                    xp *= static_cast<long double>(xabs);
                }
                const double scale = static_cast<double>(scale_ld);

                int multiplicity = 1;
                {
                    auto d = coefs;
                    for (int k = 1; k <= 4 && d.size() > 1; ++k) {
                        d = DdPolyDerivative(d);
                        const double v = DdAbs(DdPolyEval(d, x));
                        if (v > 1e-6 * scale) { multiplicity = k; break; }
                        multiplicity = k + 1;
                    }
                    multiplicity = std::max(1, std::min(4, multiplicity));
                }

                for (int iter = 0; iter < 60; ++iter) {
                    const DD p = DdPolyEval(coefs, x);
                    const DD dp = DdPolyEval(derivs, x);
                    if (DdAbs(dp) < 1e-300) break;
                    const DD step = DdMul(DdFromDouble(static_cast<double>(multiplicity)),
                        DdDiv(p, dp));
                    x = DdSub(x, step);
                    const double sx = DdToDouble(step);
                    if (!std::isfinite(sx)) return root;
                    if (std::abs(sx) <= std::max(tol, 1e-16) *
                        std::max(1.0, std::abs(DdToDouble(x)))) break;
                }
                return DdToDouble(x);
            }

            // =============================================================================
            // Polynomial arithmetic (for Dupont-Lazar)
            // Tail trimming is RELATIVE (see TrimPoly).
            // =============================================================================

            /// <summary>Product of polynomials; the result is tail-trimmed
            /// (see TrimPoly).</summary>
            std::vector<double> PolyMul(const std::vector<double>& A, const std::vector<double>& B) {
                if (A.empty() || B.empty()) return { 0.0 };
                std::vector<double> C(A.size() + B.size() - 1, 0.0);
                for (size_t i = 0; i < A.size(); ++i) {
                    for (size_t j = 0; j < B.size(); ++j) {
                        C[i + j] += A[i] * B[j];
                    }
                }
                TrimPoly(C);
                return C;
            }

            /// <summary>Scales polynomial coefficients by s; the result is
            /// tail-trimmed.</summary>
            std::vector<double> PolyScale(const std::vector<double>& A, double s) {
                if (A.empty()) return { 0.0 };
                std::vector<double> R = A;
                for (auto& x : R) x *= s;
                TrimPoly(R);
                return R;
            }

            /// <summary>Coefficient-wise difference A - B; the result is
            /// tail-trimmed.</summary>
            std::vector<double> PolySub(const std::vector<double>& A, const std::vector<double>& B) {
                std::vector<double> R(std::max(A.size(), B.size()), 0.0);
                for (size_t i = 0; i < A.size(); ++i) R[i] += A[i];
                for (size_t i = 0; i < B.size(); ++i) R[i] -= B[i];
                TrimPoly(R);
                return R;
            }

        } // namespace math
    } // namespace internal
} // namespace levins_lib