#pragma once
// =============================================================================
// levins_lib — INTERNAL implementation types (not a public contract)
// =============================================================================
#include "levin_types.h"
#include "levin_surfaces.h"
#include "levin_curves.h"
#include "levin_double_double.h"

#pragma warning (push, 0)
#include <Eigen/Dense>
#include <unsupported/Eigen/Polynomials>
#pragma warning (pop)

#include <vector>
#include <optional>
#include <array>
#include <limits>
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace levins_lib {
    namespace internal {

        // =============================================================================
        // Tolerance constants
        // =============================================================================
        constexpr double kMachineEps = std::numeric_limits<double>::epsilon();
        constexpr double kRelativeToleranceMultiplier = 1e-12;
        constexpr double kAbsoluteToleranceFloor = 1e-15;
        constexpr double kSingularZeroTol = 1e-6;  ///< relaxed zero threshold for singular members: their zero eigenvalue is polished only to ~sqrt(eps)
        constexpr std::size_t kMaxPencilQuadrics = 32;  ///< hard cap on the number of emitted pencil members

        /// <summary>
        /// Computes a scale-relative tolerance with an absolute floor.
        /// </summary>
        /// <param name="scale">Characteristic length of the problem</param>
        /// <returns>max(|scale| * kRelativeToleranceMultiplier, kAbsoluteToleranceFloor)</returns>
        inline double AdaptiveTolerance(double scale) {
            return std::max(std::abs(scale) * kRelativeToleranceMultiplier,
                kAbsoluteToleranceFloor);
        }

        // =============================================================================
        // Eigen aliases
        // =============================================================================
        using EMat2 = Eigen::Matrix2d;
        using EMat3 = Eigen::Matrix3d;
        using EMat4 = Eigen::Matrix4d;
        using EVec2 = Eigen::Vector2d;
        using EVec3 = Eigen::Vector3d;
        using EVec4 = Eigen::Vector4d;
        using EVecX = Eigen::VectorXd;
        using EMatX = Eigen::MatrixXd;

        // =============================================================================
        // Conversion
        // =============================================================================
        /// <summary>
        /// Converts a library 4x4 matrix to an Eigen 4x4 matrix.
        /// </summary>
        /// <param name="m">Matrix in the library representation</param>
        /// <returns>Equivalent Eigen matrix</returns>
        inline EMat4 ToEigen(const Mat4& m) {
            EMat4 e;
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    e(i, j) = m(i, j);
            return e;
        }
        /// <summary>
        /// Converts an Eigen 4x4 matrix to the library representation.
        /// </summary>
        /// <param name="e">Eigen matrix</param>
        /// <returns>Equivalent library matrix</returns>
        inline Mat4 ToMat4(const EMat4& e) {
            Mat4 m{};
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    m(i, j) = e(i, j);
            return m;
        }
        /// <summary>
        /// Converts a library 3D vector to an Eigen vector.
        /// </summary>
        /// <param name="v">Vector in the library representation</param>
        /// <returns>Equivalent Eigen vector</returns>
        inline EVec3 ToEigen(const Vec3& v) { return EVec3(v[0], v[1], v[2]); }
        /// <summary>
        /// Converts an Eigen 3D vector to the library representation.
        /// </summary>
        /// <param name="v">Eigen vector</param>
        /// <returns>Equivalent library vector</returns>
        inline Vec3 ToVec3(const EVec3& v) { return Vec3{ v.x(), v.y(), v.z() }; }

        // =============================================================================
        // Inertia classification
        // =============================================================================
        /// <summary>
        /// Inertia signature (p, q): counts of positive and negative eigenvalues.
        /// The larger count comes first; Inertia00 is the zero matrix.
        /// </summary>
        enum class InertiaType {
            Undefined,
            Inertia40, Inertia30, Inertia22, Inertia21,
            Inertia20, Inertia11, Inertia10, Inertia31,
            Inertia00
        };

        /// <summary>
        /// Reports whether the Dupont-Lazard construction applies to the quadric.
        /// </summary>
        /// <param name="inertia">Inertia signature of the pencil member</param>
        /// <returns>true for ruled quadrics: (2,2) and (2,1)</returns>
        inline bool IsRuledInertia(InertiaType inertia) {
            return inertia == InertiaType::Inertia22 || inertia == InertiaType::Inertia21;
        }

        // =============================================================================
        // Normalization
        //   x_norm  = scale * (x_world - translation)
        //   x_world = x_norm / scale + translation
        // =============================================================================
        struct NormalizationData {
            double scale = 1.0;  ///< uniform scale factor
            Vec3 translation{};
            bool applied = false;  ///< false disables both mappings (identity)

            /// <summary>
            /// Maps a world point to normalized coordinates:
            /// x_norm = scale * (x_world - translation).
            /// </summary>
            /// <param name="p">Point in world coordinates</param>
            /// <returns>Point in normalized coordinates; unchanged when not applied</returns>
            Vec3 ToNormalized(const Vec3& p) const {
                if (!applied) return p;
                return Vec3{ (p[0] - translation[0]) * scale,
                             (p[1] - translation[1]) * scale,
                             (p[2] - translation[2]) * scale };
            }
            /// <summary>
            /// Maps a normalized point back to world coordinates:
            /// x_world = x_norm / scale + translation.
            /// </summary>
            /// <param name="p">Point in normalized coordinates</param>
            /// <returns>Point in world coordinates; unchanged when not applied</returns>
            Vec3 ToWorld(const Vec3& p) const {
                if (!applied) return p;
                return Vec3{ p[0] / scale + translation[0],
                             p[1] / scale + translation[1],
                             p[2] / scale + translation[2] };
            }
        };

        // =============================================================================
        // Quadric member of a pencil
        // =============================================================================
        struct PencilQuadricData {
            EMat4 matrix = EMat4::Zero();
            double lambda = 0.0;  ///< pencil parameter: sample lambda or root of det(λS − T)
            double zero_tol = 1e-12;
            std::vector<double> eigenvalues;  ///< sorted by decreasing |value| and scaled so the maximum is 1
            EMat4 eigenvectors = EMat4::Identity();
            InertiaType inertia = InertiaType::Undefined;
            bool is_regular_sample = false; ///< member sampled inside an interval of RP¹, not at a root of det(λS − T)
            bool is_at_infinity = false;    ///< member at λ = ∞: the matrix holds S itself
        };

        // =============================================================================
        // Dupont-Lazard: X(u,v) = X0(u) + v * X1(u)
        //   X0(u) = Σ base_coefs[k] u^k,  X1(u) = Σ dir_coefs[k] u^k
        //   substituted into S: a(u)v² + b(u)v + c(u) = 0,  Δ = b² − 4ac
        // =============================================================================
        /// <summary>
        /// Case analysis of a(u)v² + b(u)v + c(u) = 0 along a generator.
        /// </summary>
        enum class ParamKind {
            TwoBranches,   ///< a != 0, Delta != 0
            DoubleRoot,    ///< a != 0, Delta == 0: v = -b/(2a)
            Linear,        ///< a == 0, b != 0: v = -c/b
            WholeLine      ///< a == b == c == 0: entire generator
        };

        struct DupontLazardCurve {
            std::array<EVec4, 4> base_coefs{};
            std::array<EVec4, 4> dir_coefs{};
            std::vector<double> a_poly;
            std::vector<double> b_poly;
            std::vector<double> c_poly;
            std::vector<double> discr;  ///< coefficients of Δ(u) = b² − 4ac
            Vec2 u_domain = { 0.0, 0.0 };
            bool is_positive_branch = true;  ///< selects the v branch with +sqrt(Δ)
            ParamKind kind = ParamKind::TwoBranches;
            /// True for a TwoBranches curve whose u-domain is unbounded on
            /// both sides: the tan-like parameter closes on itself, so the
            /// first and last samples are adjacent across the domain ends.
            bool closed_conic = false;
            EMat4 P = EMat4::Identity();  ///< basis change from parameterization coordinates to homogeneous world

            /// <summary>
            /// Checks that the curve carries a non-empty u-domain.
            /// </summary>
            /// <returns>true when u_domain[0] < u_domain[1]</returns>
            bool IsValid() const { return u_domain[0] < u_domain[1]; }
        };

        // =============================================================================
        // Math module
        // =============================================================================
        namespace math {

            struct RootWithMultiplicity {
                double value = 0.0;  ///< root location
                int multiplicity = 1;  ///< geometric multiplicity, 1 for a simple root
            };

            /// <summary>
            /// Evaluates a polynomial at x by the Horner scheme.
            /// </summary>
            /// <param name="c">Coefficients in ascending degree order: c[0] + c[1]x + c[2]x² + ...</param>
            /// <param name="x">Evaluation point</param>
            /// <returns>Polynomial value; 0 for an empty coefficient list</returns>
            double HornerEval(const std::vector<double>& c, double x);
            /// <summary>
            /// Evaluates the polynomial and its derivatives at x in one pass of the
            /// extended Horner scheme.
            /// </summary>
            /// <param name="c">Coefficients in ascending degree order</param>
            /// <param name="x">Evaluation point</param>
            /// <param name="maxOrder">Highest derivative order; clamped to the degree</param>
            /// <returns>Array: [0] = P(x), [1] = P'(x), [2] = P''(x), ...</returns>
            std::vector<double> HornerDerivatives(const std::vector<double>& c, double x, int maxOrder);
            /// <summary>
            /// Returns the effective degree, ignoring trailing leading coefficients
            /// that are zero within tol.
            /// </summary>
            /// <param name="c">Coefficients in ascending degree order</param>
            /// <param name="tol">Threshold below which a coefficient counts as zero</param>
            /// <returns>Effective degree; -1 for the zero polynomial or an empty list</returns>
            int EffectiveDegree(const std::vector<double>& c, double tol);
            /// <summary>
            /// Computes all real roots with multiplicities: companion-matrix eigenvalues,
            /// grouping of near-equal candidates, cluster recovery of multiple roots and
            /// a Sturm completeness check.
            /// </summary>
            /// <param name="c">Coefficients in ascending degree order</param>
            /// <param name="tol">Zero, clustering and imaginary-part threshold</param>
            /// <returns>Distinct real roots sorted ascending, each with its multiplicity</returns>
            std::vector<RootWithMultiplicity> RealRootsWithMultiplicity(const std::vector<double>& c, double tol);
            /// <summary>
            /// Computes all distinct real roots without multiplicity information.
            /// </summary>
            /// <param name="c">Coefficients in ascending degree order</param>
            /// <param name="tol">Zero, clustering and imaginary-part threshold</param>
            /// <returns>Distinct real roots sorted ascending</returns>
            std::vector<double> RealRoots(const std::vector<double>& c, double tol);
            /// <summary>
            /// Builds the Sturm chain: P₀ = P, P₁ = P', P_{k+1} = -rem(P_{k-1}, P_k).
            /// </summary>
            /// <param name="c">Coefficients in ascending degree order</param>
            /// <param name="tol">Zero threshold for trimming and termination</param>
            /// <returns>Chain of polynomials; empty when the input degree is below 1</returns>
            std::vector<std::vector<double>> sturm_chain(const std::vector<double>& c, double tol);
            /// <summary>
            /// Counts the sign variations of the Sturm chain evaluated at t.
            /// </summary>
            /// <param name="chain">Sturm chain</param>
            /// <param name="t">Evaluation point</param>
            /// <param name="tol">Values within tol of zero count as zero and are skipped</param>
            /// <returns>Number of sign variations</returns>
            int SignVariations(const std::vector<std::vector<double>>& chain, double t, double tol);
            /// <summary>
            /// Counts distinct real roots on (a, b] by the Sturm theorem, N = V(a) - V(b).
            /// Used as a validator for the companion-matrix root finder.
            /// </summary>
            /// <param name="c">Coefficients in ascending degree order</param>
            /// <param name="a">Left endpoint</param>
            /// <param name="b">Right endpoint</param>
            /// <param name="tol">Zero threshold of the Sturm chain</param>
            /// <returns>Root count; nullopt when a >= b or the chain degenerates</returns>
            std::optional<int> CountRealRootsOnInterval(const std::vector<double>& c,
                double a, double b, double tol);

            /// <summary>
            /// Expands the pencil determinant by multilinearity:
            /// det(λS − T) = c₀ + c₁λ + c₂λ² + c₃λ³ + c₄λ⁴, with c₀ = det(T), c₄ = det(S).
            /// </summary>
            /// <param name="S">Matrix of the first quadric</param>
            /// <param name="T">Matrix of the second quadric</param>
            /// <param name="coefs">Output coefficients in ascending degree order, size 5</param>
            void ComputePencilPolynomial(const EMat4& S, const EMat4& T, std::vector<double>& coefs);
            /// <summary>
            /// Same pencil determinant det(λS − T) with coefficients accumulated in
            /// double-double arithmetic for extra accuracy.
            /// </summary>
            /// <param name="S">Matrix of the first quadric</param>
            /// <param name="T">Matrix of the second quadric</param>
            /// <param name="coefs">Output DD coefficients in ascending degree order, size 5</param>
            void ComputePencilPolynomialDd(const EMat4& S, const EMat4& T, std::vector<DD>& coefs);
            /// <summary>
            /// Refines a root of the DD pencil polynomial by multiplicity-adjusted
            /// Newton iterations in double-double arithmetic.
            /// </summary>
            /// <param name="coefs">DD coefficients of det(λS − T), ascending degree order</param>
            /// <param name="root">Initial root estimate</param>
            /// <param name="tol">Convergence threshold on the Newton step</param>
            /// <returns>Polished root; the input estimate on divergence or degenerate input</returns>
            double PolishRootDd(const std::vector<DD>& coefs, double root, double tol);

            /// <summary>
            /// Multiplies two polynomials given in ascending degree order.
            /// </summary>
            /// <param name="A">First operand</param>
            /// <param name="B">Second operand</param>
            /// <returns>Coefficients of the product</returns>
            std::vector<double> PolyMul(const std::vector<double>& A, const std::vector<double>& B);
            /// <summary>
            /// Multiplies every coefficient of a polynomial by a scalar.
            /// </summary>
            /// <param name="A">Polynomial coefficients</param>
            /// <param name="s">Scale factor</param>
            /// <returns>Scaled coefficients</returns>
            std::vector<double> PolyScale(const std::vector<double>& A, double s);
            /// <summary>
            /// Subtracts polynomial B from polynomial A coefficient-wise.
            /// </summary>
            /// <param name="A">Minuend</param>
            /// <param name="B">Subtrahend</param>
            /// <returns>Coefficients of A − B</returns>
            std::vector<double> PolySub(const std::vector<double>& A, const std::vector<double>& B);

        } // namespace math

        // =============================================================================
        // Separate UV tolerances
        //   Angular coordinates (radians) get the linear tolerance divided by the
        //   arc radius at the point; linear coordinates get the tolerance as is.
        // =============================================================================
        /// <summary>
        /// Splits a linear tolerance into per-coordinate UV tolerances at a point.
        /// </summary>
        /// <param name="surface">Quadric owning the UV parameterization</param>
        /// <param name="point">Reference point on the surface</param>
        /// <param name="linear_tol">Linear tolerance in world units</param>
        /// <param name="u_tol">Output tolerance of the angular coordinate (radians)</param>
        /// <param name="v_tol">Output tolerance of the linear coordinate</param>
        inline void UvPointTolerances(const QuadricSurface& surface, const Vec3& point,
            double linear_tol, double& u_tol, double& v_tol) {
            u_tol = linear_tol;
            v_tol = linear_tol;
            constexpr double kPiHalf = 1.57079632679489661923132169163975;
            const double r = surface.radius;
            switch (surface.type) {
            case SurfaceType::Sphere:
                if (r > linear_tol) { u_tol = linear_tol / r; v_tol = u_tol; }
                break;
            case SurfaceType::Cylinder:
                if (r > linear_tol) u_tol = linear_tol / r;
                break;
            case SurfaceType::Cone: {
                const Vec3 d{ point[0] - surface.frame.origin[0],
                              point[1] - surface.frame.origin[1],
                              point[2] - surface.frame.origin[2] };
                const double z = d[0] * surface.frame.axis_z[0] +
                    d[1] * surface.frame.axis_z[1] + d[2] * surface.frame.axis_z[2];
                const double rr = std::max(0.0,
                    d[0] * d[0] + d[1] * d[1] + d[2] * d[2] - z * z);
                const double arc_r = std::max(std::sqrt(rr), linear_tol);
                u_tol = std::min(linear_tol / arc_r, kPiHalf);
                break;
            }
            case SurfaceType::Plane:
            default:
                break;
            }
        }

        // =============================================================================
        // Inertia module
        // =============================================================================
        namespace inertia {
            /// <summary>
            /// Builds pencil members λS − T at the roots of det(λS − T) and at regular
            /// sample lambdas in every interval of RP¹, plus the member S at λ = ∞.
            /// </summary>
            /// <param name="S">Matrix of the first quadric</param>
            /// <param name="T">Matrix of the second quadric</param>
            /// <param name="tol">Zero threshold for classification and root filtering</param>
            /// <param name="use_dd">Compute the pencil polynomial in double-double arithmetic</param>
            /// <returns>Pencil members with eigendecomposition and inertia; empty when S or T
            /// is not symmetric; a degenerate pencil yields the fixed members −T, S, S − T</returns>
            std::vector<PencilQuadricData> BuildPencil(const EMat4& S, const EMat4& T,
                double tol, bool use_dd = true);
            /// <summary>
            /// Computes the eigendecomposition of a symmetric 4x4 matrix.
            /// </summary>
            /// <param name="M">Symmetric matrix</param>
            /// <param name="eigenvalues">Output eigenvalues in ascending order, size 4</param>
            /// <param name="eigenvectors">Output matrix whose columns are unit eigenvectors</param>
            /// <returns>Success; InvalidInput when M is not symmetric, InternalError when the solver fails</returns>
            ErrorCode ComputeEigendecomposition(const EMat4& M, std::vector<double>& eigenvalues, EMat4& eigenvectors);
            /// <summary>
            /// Counts positive and negative eigenvalues within a tolerance and maps
            /// the counts to an inertia type.
            /// </summary>
            /// <param name="eigenvalues">Exactly 4 eigenvalues</param>
            /// <param name="tol">Zero threshold, combined with the adaptive tolerance</param>
            /// <returns>Inertia type (p, q) with p >= q; Undefined when the list does not hold 4 values</returns>
            InertiaType ClassifyInertia(const std::vector<double>& eigenvalues, double tol);
        } // namespace inertia

        // =============================================================================
        // Trimming module (legacy, works on RawLevinCurve)
        // =============================================================================
        namespace trimming {

            struct TrimmedSegment {
                double t_start = 0.0;
                double t_end = 0.0;
                bool is_periodic = false;
            };

            /// <summary>
            /// Maps a world point to the UV coordinates of a quadric: u is the angle
            /// in [0, 2π) for surfaces of revolution, (x, y) in the local frame for a plane.
            /// </summary>
            /// <param name="surface">Target quadric</param>
            /// <param name="point">World point</param>
            /// <returns>(u, v) coordinates of the point</returns>
            Vec2 SurfaceToUv(const QuadricSurface& surface, const Vec3& point);
            /// <summary>
            /// Evaluates the surface point at UV coordinates; inverse of SurfaceToUv.
            /// </summary>
            /// <param name="surface">Quadric</param>
            /// <param name="uv">UV coordinates</param>
            /// <returns>World point on the surface</returns>
            Vec3 SurfaceFromUv(const QuadricSurface& surface, const Vec2& uv);
            /// <summary>
            /// Finds parameters t where the curve crosses the periodic u-seam bounds
            /// of the UV domain (periodic surfaces only).
            /// </summary>
            /// <param name="curve">Raw Levin curve</param>
            /// <param name="surface">Quadric owning the UV domain</param>
            /// <param name="uv_domain">UV domain with periodic u bounds</param>
            /// <param name="tol">Crossing detection and deduplication tolerance</param>
            /// <returns>Sorted, deduplicated seam-crossing parameters</returns>
            std::vector<double> FindPeriodCrossings(const RawLevinCurve& curve, const QuadricSurface& surface,
                const UVDomain& uv_domain, double tol);
            /// <summary>
            /// Finds parameters t where the curve crosses any of the four UV domain
            /// boundary values.
            /// </summary>
            /// <param name="curve">Raw Levin curve</param>
            /// <param name="surface">Quadric owning the UV domain</param>
            /// <param name="uv_domain">Restricting UV domain</param>
            /// <param name="tol">Crossing detection and deduplication tolerance</param>
            /// <returns>Sorted, deduplicated boundary-crossing parameters</returns>
            std::vector<double> FindBoundaryRoots(const RawLevinCurve& curve, const QuadricSurface& surface,
                const UVDomain& uv_domain, double tol);
            /// <summary>
            /// Checks that the curve point at t lies inside both surface UV domains,
            /// with per-surface angular and linear tolerances.
            /// </summary>
            /// <param name="curve">Raw Levin curve</param>
            /// <param name="surface1">First quadric</param>
            /// <param name="uv1">UV domain of the first quadric</param>
            /// <param name="surface2">Second quadric</param>
            /// <param name="uv2">UV domain of the second quadric</param>
            /// <param name="t">Curve parameter</param>
            /// <param name="tol">Linear inclusion tolerance</param>
            /// <returns>true when both domains contain the point; false when evaluation fails</returns>
            bool PointInBothUvDomains(const RawLevinCurve& curve,
                const QuadricSurface& surface1, const UVDomain& uv1,
                const QuadricSurface& surface2, const UVDomain& uv2,
                double t, double tol);
            /// <summary>
            /// Splits the curve parameter range at all seam and boundary crossings and
            /// keeps the segments whose midpoint lies inside both UV domains.
            /// </summary>
            /// <param name="curve">Raw Levin curve</param>
            /// <param name="surface1">First quadric</param>
            /// <param name="uv1">UV domain of the first quadric</param>
            /// <param name="surface2">Second quadric</param>
            /// <param name="uv2">UV domain of the second quadric</param>
            /// <param name="tol">Splitting and inclusion tolerance</param>
            /// <returns>Trimmed segments inside both domains, in parameter order</returns>
            std::vector<TrimmedSegment> TrimCurveByUv(const RawLevinCurve& curve,
                const QuadricSurface& surface1, const UVDomain& uv1,
                const QuadricSurface& surface2, const UVDomain& uv2,
                double tol);
        } // namespace trimming

        // =============================================================================
        // Recognition module
        // =============================================================================
        namespace recognize {

            /// <summary>Analytic curve types matched against samples.</summary>
            enum class RecognizedType { None, Line, Circle, Ellipse, Parabola, Hyperbola };

            struct RecognitionResult {
                RecognizedType type = RecognizedType::None;  ///< best-fit type; None when recognition failed
                double error = std::numeric_limits<double>::infinity();  ///< fitting error of the best candidate
                bool recognized = false;
                LineData line;
                CircleData circle;
                EllipseData ellipse;
                ParabolaData parabola;
                HyperbolaData hyperbola;

                /// <summary>
                /// Converts the recognized data to the public curve geometry variant.
                /// </summary>
                /// <returns>The matching analytic geometry; an empty SampledCurveData for None</returns>
                CurveGeometry ToCurveGeometry() const;
            };

            /// <summary>
            /// Fits analytic curves to 3D sample points and returns the best candidate
            /// by minimal error. Requires at least 5 points lying in a common plane;
            /// a genuinely spatial curve is rejected.
            /// </summary>
            /// <param name="points_3d">Sampled points of the intersection curve</param>
            /// <param name="config">Solver tolerances</param>
            /// <returns>Best-fit result; recognized = false when nothing fits</returns>
            RecognitionResult RecognizeCurve(const std::vector<Vec3>& points_3d, const SolverConfig& config);
            /// <summary>
            /// Alias of RecognizeCurve kept for call-site readability.
            /// </summary>
            /// <param name="points_3d">Sampled points of the intersection curve</param>
            /// <param name="config">Solver tolerances</param>
            /// <returns>See RecognizeCurve</returns>
            RecognitionResult RecognizeCurveFromPoints(const std::vector<Vec3>& points_3d, const SolverConfig& config);

        } // namespace recognize

        // =============================================================================
        // Main pipeline (Dupont-Lazard)
        // =============================================================================
        namespace intersector {

            /// <summary>
            /// Returns the reference length of the input: the local size of the
            /// smaller surface.
            /// </summary>
            /// <param name="input">Intersection input with both quadrics</param>
            /// <returns>Positive characteristic length used for normalization and tolerances</returns>
            double ComputeCharacteristicLength(const IntersectionInput& input);
            /// <summary>
            /// Expresses both quadrics in normalized coordinates.
            /// </summary>
            /// <param name="input">Input in world coordinates</param>
            /// <param name="norm">Normalization data; the input is returned unchanged when not applied</param>
            /// <returns>Copy of the input with matrices, radii and frame origins normalized</returns>
            IntersectionInput NormalizeInput(const IntersectionInput& input, NormalizationData& norm);

            /// <summary>
            /// Transforms a quadric matrix from a local frame to world coordinates.
            /// </summary>
            /// <param name="M_local">Quadric matrix in local coordinates</param>
            /// <param name="frame">Frame providing the local-to-world transform T</param>
            /// <returns>M_world = T^(-T) * M_local * T^(-1)</returns>
            Mat4 ApplyFrameToMatrix(const Mat4& M_local, const LocalFrame& frame);

            /// <summary>
            /// Builds Dupont-Lazard curves: parameterizes the ruled member QR as
            /// X(u,v) = X0(u) + v·X1(u), substitutes it into the other source quadric
            /// (into T when QR ∝ S) and solves a(u)v² + b(u)v + c(u) = 0 per u-interval.
            /// </summary>
            /// <param name="QR">Ruled pencil member with inertia (2,2) or (2,1)</param>
            /// <param name="S">Matrix of the first source quadric</param>
            /// <param name="T">Matrix of the second source quadric</param>
            /// <param name="sep_tol">Smallest resolvable branch separation in normalized v units</param>
            /// <returns>One curve per valid u-interval and branch; empty when QR cannot be parameterized</returns>
            std::vector<DupontLazardCurve> BuildCurvesFromRuledQuadric(
                const PencilQuadricData& QR, const EMat4& S, const EMat4& T,
                double sep_tol);

            /// <summary>
            /// Evaluates the 3D point of a Dupont-Lazard curve at parameter u.
            /// </summary>
            /// <param name="curve">Dupont-Lazard curve</param>
            /// <param name="u">Parameter, expected inside curve.u_domain</param>
            /// <param name="point">Output 3D point in normalized coordinates</param>
            /// <returns>true on success; false outside the domain (small slack allowed)
            /// or where Δ(u) < 0 beyond tolerance</returns>
            bool EvaluateDl3d(const DupontLazardCurve& curve, double u, Vec3& point);
            /// <summary>
            /// Evaluates the unit tangent of a Dupont-Lazard curve at parameter u.
            /// </summary>
            /// <param name="curve">Dupont-Lazard curve</param>
            /// <param name="u">Parameter, expected inside curve.u_domain</param>
            /// <param name="tangent">Output unit tangent in normalized coordinates</param>
            /// <returns>true on success; false outside the domain, where Δ(u) < 0,
            /// or at degenerate points</returns>
            bool EvaluateDlTangent(const DupontLazardCurve& curve, double u, Vec3& tangent);

            /// <summary>
            /// Maps a point from normalized coordinates back to world coordinates.
            /// </summary>
            /// <param name="p">Point in normalized coordinates</param>
            /// <param name="norm">Normalization data</param>
            /// <returns>Point in world coordinates</returns>
            Vec3 DenormalizePoint(const Vec3& p, const NormalizationData& norm);
            /// <summary>
            /// Maps a direction from normalized to world coordinates by re-normalizing
            /// it to unit length; directions are unaffected by translation and scale.
            /// </summary>
            /// <param name="d">Direction in normalized coordinates</param>
            /// <returns>Unit direction in world orientation; unchanged for a near-zero input</returns>
            Vec3 DenormalizeDirection(const Vec3& d);
            /// <summary>
            /// Denormalizes points and tangents of a sampled curve in place.
            /// </summary>
            /// <param name="data">Sampled curve data</param>
            /// <param name="norm">Normalization data</param>
            void DenormalizeSampled(SampledCurveData& data, const NormalizationData& norm);
            /// <summary>
            /// Denormalizes the geometry of every trimmed curve in place.
            /// </summary>
            /// <param name="curves">Dupont-Lazard curves paired with their trimmed outputs</param>
            /// <param name="norm">Normalization data</param>
            void DenormalizeCurves(
                std::vector<std::pair<DupontLazardCurve, std::vector<TrimmedCurve>>>& curves,
                const NormalizationData& norm);

        } // namespace intersector
    } // namespace internal
} // namespace levins_lib
