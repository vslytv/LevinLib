// =============================================================================
// levins_lib — standalone library for quadric surface intersection
// Module: recognition of analytic curves
// Strategy: combined approach (invariants + least squares)
// Implementation: complete for all types, ranked by fit quality
// =============================================================================

#include "levin_internal.h"
#include "levin_intersector.h"
#include "levin_sampling.h"
#include <algorithm>
#include <cmath>

namespace levins_lib {
    namespace internal {
        namespace recognize {

            // =============================================================================
            // Helper structures
            // =============================================================================

            /// <summary>Plane fitted to a set of points.</summary>
            struct PlaneData {
                Vec3 normal{};
                Vec3 point{};
                Vec3 axis_x{};     ///< Local X axis on the plane
                Vec3 axis_y{};     ///< Local Y axis on the plane
                bool valid = false;
            };

            /// <summary>Conic coefficients: Ax² + Bxy + Cy² + Dx + Ey + F = 0.</summary>
            struct ConicCoeffs {
                double A = 0.0, B = 0.0, C = 0.0;
                double D = 0.0, E = 0.0, F = 0.0;
            };

            /// <summary>Candidate for a recognized curve with a quality estimate.</summary>
            struct RecognitionCandidate {
                RecognizedType type = RecognizedType::None;
                double error = std::numeric_limits<double>::infinity();
                LineData line;
                CircleData circle;
                EllipseData ellipse;
                ParabolaData parabola;
                HyperbolaData hyperbola;
            };

            // =============================================================================
            // Plane fitting from points
            // =============================================================================

namespace {
            /// <summary>
            /// Fits a plane by the Newell method (Ericson, p. 494) in centroid
            /// coordinates: the accumulated normal has the dimension of area,
            /// so the degeneracy threshold is tied to the squared extent of the
            /// points, and the result is additionally validated by the
            /// point-to-plane distances.
            /// </summary>
            PlaneData FitPlaneNewell(const std::vector<Vec3>& points, double tol) {
                PlaneData plane;
                if (points.size() < 3) return plane;

                Vec3 centroid = { 0.0, 0.0, 0.0 };
                const size_t n = points.size();
                for (const auto& p : points) {
                    centroid[0] += p[0];
                    centroid[1] += p[1];
                    centroid[2] += p[2];
                }
                centroid[0] /= static_cast<double>(n);
                centroid[1] /= static_cast<double>(n);
                centroid[2] /= static_cast<double>(n);

                Vec3 normal = { 0.0, 0.0, 0.0 };
                double extent = 0.0;
                for (size_t i = 0; i < n; ++i) {
                    const size_t j = (i + 1) % n;
                    const Vec3 q_i{ points[i][0] - centroid[0],
                                    points[i][1] - centroid[1],
                                    points[i][2] - centroid[2] };
                    const Vec3 q_j{ points[j][0] - centroid[0],
                                    points[j][1] - centroid[1],
                                    points[j][2] - centroid[2] };
                    normal[0] += (q_i[1] - q_j[1]) * (q_i[2] + q_j[2]);
                    normal[1] += (q_i[2] - q_j[2]) * (q_i[0] + q_j[0]);
                    normal[2] += (q_i[0] - q_j[0]) * (q_i[1] + q_j[1]);
                    extent = std::max(extent, std::sqrt(
                        q_i[0] * q_i[0] + q_i[1] * q_i[1] + q_i[2] * q_i[2]));
                }

                const double mag = std::sqrt(
                    normal[0] * normal[0] +
                    normal[1] * normal[1] +
                    normal[2] * normal[2]);
                const double area_floor = extent * extent * 1e-12;
                if (mag <= area_floor || extent <= 0.0) return plane;

                plane.normal[0] = normal[0] / mag;
                plane.normal[1] = normal[1] / mag;
                plane.normal[2] = normal[2] / mag;

                plane.point = centroid;

                const double dist_tol = std::max(tol * 10.0, extent * 1e-9);
                for (const auto& p : points) {
                    const Vec3 d{ p[0] - plane.point[0], p[1] - plane.point[1],
                                  p[2] - plane.point[2] };
                    const double dist = std::abs(d[0] * plane.normal[0] +
                        d[1] * plane.normal[1] + d[2] * plane.normal[2]);
                    if (dist > dist_tol) return plane;
                }

                plane.valid = true;
                return plane;
            }

            /// <summary>
            /// Fits a plane by PCA (eigendecomposition of the covariance matrix).
            /// The normal is the eigenvector with the smallest eigenvalue;
            /// the solver returns eigenvalues in ascending order, so it is column 0.
            /// </summary>
            PlaneData FitPlanePca(const std::vector<Vec3>& points, double tol) {
                (void)tol;
                PlaneData plane;
                if (points.size() < 3) return plane;

                Vec3 centroid = { 0.0, 0.0, 0.0 };
                for (const auto& p : points) {
                    centroid[0] += p[0];
                    centroid[1] += p[1];
                    centroid[2] += p[2];
                }
                const double n = static_cast<double>(points.size());
                centroid[0] /= n;
                centroid[1] /= n;
                centroid[2] /= n;

                EMat3 cov = EMat3::Zero();
                for (const auto& p : points) {
                    EVec3 d(p[0] - centroid[0], p[1] - centroid[1], p[2] - centroid[2]);
                    cov += d * d.transpose();
                }

                Eigen::SelfAdjointEigenSolver<EMat3> solver(cov);
                if (solver.info() != Eigen::Success) return plane;

                EVec3 normal = solver.eigenvectors().col(0);

                plane.normal = { normal.x(), normal.y(), normal.z() };
                plane.point = centroid;
                plane.valid = true;

                return plane;
            }

            /// <summary>
            /// Builds a local coordinate frame on the plane.
            /// The X axis is the cross product of the normal with the coordinate
            /// axis least aligned with it, the Y axis completes the right-handed pair.
            /// </summary>
            void BuildPlaneFrame(PlaneData& plane) {
                if (std::abs(plane.normal[0]) < 0.9) {
                    plane.axis_x[0] = 0.0;
                    plane.axis_x[1] = plane.normal[2];
                    plane.axis_x[2] = -plane.normal[1];
                }
                else {
                    plane.axis_x[0] = -plane.normal[2];
                    plane.axis_x[1] = 0.0;
                    plane.axis_x[2] = plane.normal[0];
                }

                const double mag_x = std::sqrt(
                    plane.axis_x[0] * plane.axis_x[0] +
                    plane.axis_x[1] * plane.axis_x[1] +
                    plane.axis_x[2] * plane.axis_x[2]);
                plane.axis_x[0] /= mag_x;
                plane.axis_x[1] /= mag_x;
                plane.axis_x[2] /= mag_x;

                plane.axis_y[0] = plane.normal[1] * plane.axis_x[2] - plane.normal[2] * plane.axis_x[1];
                plane.axis_y[1] = plane.normal[2] * plane.axis_x[0] - plane.normal[0] * plane.axis_x[2];
                plane.axis_y[2] = plane.normal[0] * plane.axis_x[1] - plane.normal[1] * plane.axis_x[0];
            }

            /// <summary>
            /// Fits a plane: Newell first, PCA as fallback.
            /// </summary>
            PlaneData FitPlane(const std::vector<Vec3>& points, double tol) {
                auto plane = FitPlaneNewell(points, tol);
                if (!plane.valid) {
                    plane = FitPlanePca(points, tol);
                }
                if (plane.valid) {
                    BuildPlaneFrame(plane);
                }
                return plane;
            }
}  // namespace

            // =============================================================================
            // Projection of 3D points onto a plane to 2D
            // =============================================================================

namespace {
            /// <summary>
            /// Projects 3D points onto the plane and returns 2D coordinates.
            /// </summary>
            std::vector<Vec2> ProjectToPlane(
                const std::vector<Vec3>& points_3d,
                const PlaneData& plane) {

                std::vector<Vec2> points_2d;
                points_2d.reserve(points_3d.size());

                for (const auto& p : points_3d) {
                    Vec3 d;
                    d[0] = p[0] - plane.point[0];
                    d[1] = p[1] - plane.point[1];
                    d[2] = p[2] - plane.point[2];

                    const double u = d[0] * plane.axis_x[0] + d[1] * plane.axis_x[1] + d[2] * plane.axis_x[2];
                    const double v = d[0] * plane.axis_y[0] + d[1] * plane.axis_y[1] + d[2] * plane.axis_y[2];

                    points_2d.push_back({ u, v });
                }

                return points_2d;
            }
}  // namespace

            // =============================================================================
            // Scaling of 2D points
            // =============================================================================

namespace {
            /// <summary>
            /// Scales 2D points to improve the conditioning of the linear system.
            /// Isotropic normalization: the centroid moves to the origin and the
            /// mean distance from it is set to sqrt(2).
            /// </summary>
            std::vector<Vec2> ScalePoints2d(
                const std::vector<Vec2>& points_2d,
                Vec2& center,
                double& scale) {

                center = { 0.0, 0.0 };
                for (const auto& p : points_2d) {
                    center[0] += p[0];
                    center[1] += p[1];
                }
                const double n = static_cast<double>(points_2d.size());
                center[0] /= n;
                center[1] /= n;

                double avg_radius = 0.0;
                for (const auto& p : points_2d) {
                    const double dx = p[0] - center[0];
                    const double dy = p[1] - center[1];
                    avg_radius += std::sqrt(dx * dx + dy * dy);
                }
                avg_radius /= n;

                scale = (avg_radius > kAbsoluteToleranceFloor)
                    ? (std::sqrt(2.0) / avg_radius)
                    : 1.0;

                std::vector<Vec2> scaled;
                scaled.reserve(points_2d.size());
                for (const auto& p : points_2d) {
                    scaled.push_back({
                        (p[0] - center[0]) * scale,
                        (p[1] - center[1]) * scale
                        });
                }

                return scaled;
            }

            /// <summary>
            /// Inverse transform: from scaled 2D back to the original 2D.
            /// </summary>
            Vec2 UnscalePoint2d(const Vec2& p_scaled, const Vec2& center, double scale) {
                return {
                    p_scaled[0] / scale + center[0],
                    p_scaled[1] / scale + center[1]
                };
            }

            /// <summary>
            /// Inverse transform: from 2D plane coordinates to world 3D coordinates.
            /// </summary>
            Vec3 LiftTo3d(const Vec2& uv, const PlaneData& plane) {
                return {
                    plane.point[0] + uv[0] * plane.axis_x[0] + uv[1] * plane.axis_y[0],
                    plane.point[1] + uv[0] * plane.axis_x[1] + uv[1] * plane.axis_y[1],
                    plane.point[2] + uv[0] * plane.axis_x[2] + uv[1] * plane.axis_y[2]
                };
            }
}  // namespace

            // =============================================================================
            // Least-squares solution of the conic system
            // =============================================================================

namespace {
            /// <summary>
            /// Fits the conic Ax² + Bxy + Cy² + Dx + Ey + F = 0 by least squares.
            /// Uses an SVD to find the null space of the design matrix.
            /// </summary>
            std::optional<ConicCoeffs> SolveConicSystem(
                const std::vector<Vec2>& points_2d,
                double tol,
                double& rank_ratio) {

                if (points_2d.size() < 5) return std::nullopt;

                const size_t n = points_2d.size();
                EMatX A = EMatX::Zero(static_cast<int>(n), 6);

                for (size_t i = 0; i < n; ++i) {
                    const double x = points_2d[i][0];
                    const double y = points_2d[i][1];
                    A(i, 0) = x * x;
                    A(i, 1) = x * y;
                    A(i, 2) = y * y;
                    A(i, 3) = x;
                    A(i, 4) = y;
                    A(i, 5) = 1.0;
                }

                // Homogeneous fit: the coefficient vector is the right singular
                // vector with the smallest singular value, minimizing ||A·c||
                // subject to ||c|| = 1.
                Eigen::JacobiSVD<EMatX> svd(A, Eigen::ComputeFullV);

                const auto& sv = svd.singularValues();
                if (sv.size() == 0 || sv(0) < kAbsoluteToleranceFloor) {
                    return std::nullopt;
                }
                // Ratio of the 4th to the largest singular value: near zero
                // flags a degenerate, almost collinear point configuration.
                rank_ratio = (sv.size() > 3) ? sv(3) / sv(0) : 0.0;

                EVecX coeffs = svd.matrixV().col(5);

                const double norm = coeffs.norm();
                if (norm < tol) return std::nullopt;
                coeffs /= norm;

                ConicCoeffs result;
                result.A = coeffs(0);
                result.B = coeffs(1);
                result.C = coeffs(2);
                result.D = coeffs(3);
                result.E = coeffs(4);
                result.F = coeffs(5);

                return result;
            }
}  // namespace

            // =============================================================================
            // Conic center computation
            // =============================================================================

namespace {
            /// <summary>
            /// Computes the center of a central conic (ellipse/hyperbola) in
            /// scaled coordinates. The center solves the gradient system:
            /// 2A·x + B·y + D = 0, B·x + 2C·y + E = 0.
            /// </summary>
            /// <param name="coefs">Conic coefficients</param>
            /// <param name="center">Output center in scaled coordinates</param>
            /// <returns>true if the center exists (det ≠ 0)</returns>
            bool ComputeConicCenter(const ConicCoeffs& coefs, Vec2& center) {
                const double det = 4.0 * coefs.A * coefs.C - coefs.B * coefs.B;

                if (std::abs(det) < kAbsoluteToleranceFloor) {
                    return false;
                }

                center[0] = (coefs.B * coefs.E - 2.0 * coefs.C * coefs.D) / det;
                center[1] = (coefs.B * coefs.D - 2.0 * coefs.A * coefs.E) / det;

                return true;
            }
}  // namespace

            // =============================================================================
            // Extraction of analytic curve parameters
            // =============================================================================

namespace {
            /// <summary>
            /// Extracts line parameters by PCA.
            /// The direction is the eigenvector with the largest eigenvalue;
            /// the solver returns eigenvalues in ascending order, so it is column 2.
            /// </summary>
            LineData ExtractLineData(const std::vector<Vec3>& points_3d) {
                LineData line;

                Vec3 centroid = { 0.0, 0.0, 0.0 };
                for (const auto& p : points_3d) {
                    centroid[0] += p[0];
                    centroid[1] += p[1];
                    centroid[2] += p[2];
                }
                const double n = static_cast<double>(points_3d.size());
                centroid[0] /= n;
                centroid[1] /= n;
                centroid[2] /= n;

                EMat3 cov = EMat3::Zero();
                for (const auto& p : points_3d) {
                    EVec3 d(p[0] - centroid[0], p[1] - centroid[1], p[2] - centroid[2]);
                    cov += d * d.transpose();
                }

                Eigen::SelfAdjointEigenSolver<EMat3> solver(cov);
                if (solver.info() != Eigen::Success) return line;

                EVec3 direction = solver.eigenvectors().col(2);

                line.origin = centroid;
                line.direction = { direction.x(), direction.y(), direction.z() };

                return line;
            }

            /// <summary>
            /// Extracts circle parameters from 3 points plus a check of all points.
            /// </summary>
            CircleData ExtractCircleData(
                const std::vector<Vec3>& points_3d,
                const PlaneData& plane) {

                CircleData circle;
                if (points_3d.size() < 3) return circle;

                const Vec3& P1 = points_3d[0];
                const Vec3& P2 = points_3d[points_3d.size() / 2];
                const Vec3& P3 = points_3d[points_3d.size() - 1];

                Vec3 v1, v2, v3;
                for (int i = 0; i < 3; ++i) {
                    v1[i] = P1[i] - P2[i];
                    v2[i] = P2[i] - P3[i];
                    v3[i] = P3[i] - P1[i];
                }

                Vec3 cross_v1v2;
                cross_v1v2[0] = v1[1] * v2[2] - v1[2] * v2[1];
                cross_v1v2[1] = v1[2] * v2[0] - v1[0] * v2[2];
                cross_v1v2[2] = v1[0] * v2[1] - v1[1] * v2[0];

                const double norm_v1 = std::sqrt(v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2]);
                const double norm_v2 = std::sqrt(v2[0] * v2[0] + v2[1] * v2[1] + v2[2] * v2[2]);
                const double norm_v3 = std::sqrt(v3[0] * v3[0] + v3[1] * v3[1] + v3[2] * v3[2]);
                const double norm_cv1v2 = std::sqrt(
                    cross_v1v2[0] * cross_v1v2[0] +
                    cross_v1v2[1] * cross_v1v2[1] +
                    cross_v1v2[2] * cross_v1v2[2]);

                if (norm_cv1v2 < kAbsoluteToleranceFloor) return circle;

                const double radius = (norm_v1 * norm_v2 * norm_v3) / (2.0 * norm_cv1v2);

                // Guard against nearly collinear points (short arcs)
                const double max_chord = std::max({ norm_v1, norm_v2, norm_v3 });
                if (radius > max_chord * 100.0) {
                    return circle; // Not a circle but a line
                }

                // Barycentric coordinates of the center
                const double dot_v1v3 = v1[0] * v3[0] + v1[1] * v3[1] + v1[2] * v3[2];
                const double dot_v1v2 = v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2];
                const double dot_v3v2 = v3[0] * v2[0] + v3[1] * v2[1] + v3[2] * v2[2];

                const double alpha = -norm_v2 * norm_v2 * dot_v1v3 / (2.0 * norm_cv1v2 * norm_cv1v2);
                const double beta = -norm_v3 * norm_v3 * dot_v1v2 / (2.0 * norm_cv1v2 * norm_cv1v2);
                const double gamma = -norm_v1 * norm_v1 * dot_v3v2 / (2.0 * norm_cv1v2 * norm_cv1v2);

                Vec3 center;
                for (int i = 0; i < 3; ++i) {
                    center[i] = alpha * P1[i] + beta * P2[i] + gamma * P3[i];
                }

                circle.center = center;
                circle.normal = plane.normal;
                circle.radius = radius;
                circle.axis_x = plane.axis_x;

                return circle;
            }

            /// <summary>
            /// Extracts ellipse parameters from conic coefficients.
            /// The center is obtained by solving the gradient system
            /// 2Ax + By + D = 0, Bx + 2Cy + E = 0 in the scaled frame.
            /// </summary>
            EllipseData ExtractEllipseData(
                const ConicCoeffs& coefs,
                const PlaneData& plane,
                const Vec2& center_2d,
                double scale) {

                EllipseData ellipse;

                EMat2 A33;
                A33 << coefs.A, coefs.B / 2.0,
                    coefs.B / 2.0, coefs.C;

                Eigen::SelfAdjointEigenSolver<EMat2> solver(A33);
                if (solver.info() != Eigen::Success) return ellipse;

                EVec2 lambda = solver.eigenvalues();
                EMat2 V = solver.eigenvectors();

                // Columns of V are the principal axis directions of the conic
                // in the scaled 2D frame; lambda holds the matching eigenvalues.

                const double det_A33 = A33.determinant();
                const double a33_norm = A33.norm();
                if (std::abs(det_A33) <= 1e-12 * a33_norm * a33_norm) return ellipse;
                const double lmax = std::max(std::abs(lambda(0)), std::abs(lambda(1)));
                if (std::abs(lambda(0)) <= 1e-12 * lmax ||
                    std::abs(lambda(1)) <= 1e-12 * lmax) return ellipse;

                EMat3 Q;
                Q << coefs.A, coefs.B / 2.0, coefs.D / 2.0,
                    coefs.B / 2.0, coefs.C, coefs.E / 2.0,
                    coefs.D / 2.0, coefs.E / 2.0, coefs.F;

                const double K = -Q.determinant() / det_A33;

                if (lambda(0) * K <= 0.0 || lambda(1) * K <= 0.0) return ellipse;

                const double rx = std::sqrt(K / lambda(0));
                const double ry = std::sqrt(K / lambda(1));

                // Exact center from the gradient system; it does not depend
                // on the sampled points
                Vec2 conic_center_scaled;
                if (!ComputeConicCenter(coefs, conic_center_scaled)) {
                    return ellipse;
                }

                // Map the center from scaled coordinates to the original 2D
                const Vec2 center_orig = UnscalePoint2d(conic_center_scaled, center_2d, scale);

                ellipse.center = LiftTo3d(center_orig, plane);

                // Semi-axes in original coordinates (divide by the scale)
                ellipse.radius_x = std::abs(rx) / scale;
                ellipse.radius_y = std::abs(ry) / scale;

                for (int i = 0; i < 3; ++i) {
                    ellipse.axis_x[i] = V(0, 0) * plane.axis_x[i] + V(1, 0) * plane.axis_y[i];
                    ellipse.axis_y[i] = V(0, 1) * plane.axis_x[i] + V(1, 1) * plane.axis_y[i];
                }

                return ellipse;
            }

            /// <summary>
            /// Extracts parabola parameters from conic coefficients.
            /// The quadratic part has one zero eigenvalue: its eigenvector is
            /// the linear direction, the other one is the axis direction.
            /// Diagonalizing the linear part in this eigenbasis and completing
            /// the square gives the vertex; a is the coefficient of the squared
            /// term in the canonical parameterization.
            /// </summary>
            ParabolaData ExtractParabolaData(
                const ConicCoeffs& coefs,
                const PlaneData& plane,
                const Vec2& center_2d,
                double scale) {

                ParabolaData parabola;

                EMat2 A33;
                A33 << coefs.A, coefs.B / 2.0,
                    coefs.B / 2.0, coefs.C;

                Eigen::SelfAdjointEigenSolver<EMat2> solver(A33);
                if (solver.info() != Eigen::Success) return parabola;

                EVec2 lambda = solver.eigenvalues();
                EMat2 V = solver.eigenvectors();

                EVec2 g = V.transpose() * EVec2(coefs.D, coefs.E);

                // g holds the linear coefficients in the eigenbasis:
                // one entry drives the quadratic term, the other the linear one

                double a_val = 0.0;
                int zero_idx = -1;
                int nonzero_idx = -1;
                double g_l = 0.0;
                double g_q = 0.0;
                double lambda_q = 0.0;

                const double lmax = std::max(std::abs(lambda.x()), std::abs(lambda.y()));
                if (!(lmax > 0.0)) return parabola;
                if (std::abs(lambda.y()) <= 1e-12 * lmax) {
                    zero_idx = 1;
                    nonzero_idx = 0;
                    g_l = g.y();
                    g_q = g.x();
                    lambda_q = lambda.x();
                }
                else if (std::abs(lambda.x()) <= 1e-12 * lmax) {
                    zero_idx = 0;
                    nonzero_idx = 1;
                    g_l = g.x();
                    g_q = g.y();
                    lambda_q = lambda.y();
                }
                else {
                    return parabola;
                }

                if (std::abs(g_l) <= 1e-12 * std::max(1.0, g.norm())) return parabola;

                a_val = -lambda_q / g_l;
                const double b_val = -g_q / g_l;
                const double c_val = -coefs.F / g_l;
                if (std::abs(a_val) < kAbsoluteToleranceFloor) return parabola;

                const double x_l0 = c_val - b_val * b_val / (4.0 * a_val);
                const double y_q0 = -b_val / (2.0 * a_val);

                const EVec2 e_l = V.col(zero_idx);
                const EVec2 e_q = V.col(nonzero_idx);
                const Vec2 origin_2d_scaled = {
                    x_l0 * e_l.x() + y_q0 * e_q.x(),
                    x_l0 * e_l.y() + y_q0 * e_q.y()
                };
                const Vec2 origin_2d = UnscalePoint2d(origin_2d_scaled, center_2d, scale);
                parabola.origin = LiftTo3d(origin_2d, plane);

                const double sign = (a_val < 0.0) ? -1.0 : 1.0;
                parabola.a = std::abs(a_val) * scale;

                for (int i = 0; i < 3; ++i) {
                    parabola.axis_x[i] = e_q.x() * plane.axis_x[i] + e_q.y() * plane.axis_y[i];
                    parabola.axis_y[i] = sign * (e_l.x() * plane.axis_x[i] +
                        e_l.y() * plane.axis_y[i]);
                }

                return parabola;
            }

            /// <summary>
            /// Extracts hyperbola parameters from conic coefficients.
            /// The representation is canonicalized: axis_x is oriented along the
            /// data so that all points have a non-negative projection onto the
            /// real axis, branch is always +1, and axis_y is oriented
            /// deterministically by the extreme point (lexicographic tie-break).
            /// The sign of the eigenvector returned by the solver does not
            /// affect the result.
            /// </summary>
            HyperbolaData ExtractHyperbolaData(
                const ConicCoeffs& coefs,
                const PlaneData& plane,
                const Vec2& center_2d,
                double scale,
                const std::vector<Vec2>& points_2d_scaled) {

                HyperbolaData hyperbola;

                EMat2 A33;
                A33 << coefs.A, coefs.B / 2.0,
                    coefs.B / 2.0, coefs.C;

                Eigen::SelfAdjointEigenSolver<EMat2> solver(A33);
                if (solver.info() != Eigen::Success) return hyperbola;

                EVec2 lambda = solver.eigenvalues();
                EMat2 V = solver.eigenvectors();

                const double det_A33 = A33.determinant();
                const double a33_norm = A33.norm();
                if (std::abs(det_A33) <= 1e-12 * a33_norm * a33_norm) return hyperbola;
                const double lmax = std::max(std::abs(lambda(0)), std::abs(lambda(1)));
                if (std::abs(lambda(0)) <= 1e-12 * lmax ||
                    std::abs(lambda(1)) <= 1e-12 * lmax) return hyperbola;

                EMat3 Q;
                Q << coefs.A, coefs.B / 2.0, coefs.D / 2.0,
                    coefs.B / 2.0, coefs.C, coefs.E / 2.0,
                    coefs.D / 2.0, coefs.E / 2.0, coefs.F;

                const double K = -Q.determinant() / det_A33;

                if (std::abs(lambda(0)) < kAbsoluteToleranceFloor ||
                    std::abs(lambda(1)) < kAbsoluteToleranceFloor) return hyperbola;

                if (lambda(0) * lambda(1) >= 0.0) return hyperbola;

                const int real_idx = (K / lambda(0) > 0.0) ? 0 : 1;
                const int imag_idx = 1 - real_idx;

                // Exact center from the gradient system (scaled frame)
                Vec2 conic_center_scaled;
                if (!ComputeConicCenter(coefs, conic_center_scaled)) {
                    return hyperbola;
                }

                EVec2 real_axis = V.col(real_idx);
                double sum_projection = 0.0;
                double abs_projection = 0.0;
                for (const auto& p : points_2d_scaled) {
                    const double dx = p[0] - conic_center_scaled[0];
                    const double dy = p[1] - conic_center_scaled[1];
                    const double d = dx * real_axis.x() + dy * real_axis.y();
                    sum_projection += d;
                    abs_projection += std::abs(d);
                }

                // The piece must lie entirely on one branch: if the projections
                // of the points onto the real axis mix signs, the conic is
                // general and the piece is inhomogeneous, so no recognition
                // is performed.
                if (abs_projection <= 0.0 ||
                    std::abs(sum_projection) <= 0.5 * abs_projection) {
                    return hyperbola;
                }
                if (sum_projection < 0.0) real_axis = -real_axis;

                EVec2 imag_axis = V.col(imag_idx);
                double best_abs = -1.0;
                bool flip_imag = false;
                Vec2 best_pt{};
                for (const auto& p : points_2d_scaled) {
                    const double dx = p[0] - conic_center_scaled[0];
                    const double dy = p[1] - conic_center_scaled[1];
                    const double d = dx * imag_axis.x() + dy * imag_axis.y();
                    const double ad = std::abs(d);
                    bool take = ad > best_abs;
                    if (!take && ad == best_abs) {
                        take = (p[0] < best_pt[0]) ||
                            (p[0] == best_pt[0] && p[1] < best_pt[1]);
                    }
                    if (take) {
                        best_abs = ad;
                        best_pt = p;
                        flip_imag = d < 0.0;
                    }
                }
                if (flip_imag) imag_axis = -imag_axis;

                Vec2 center_orig = UnscalePoint2d(conic_center_scaled, center_2d, scale);
                hyperbola.center = LiftTo3d(center_orig, plane);

                hyperbola.a = std::sqrt(std::abs(K / lambda(real_idx))) / scale;
                hyperbola.b = std::sqrt(std::abs(K / lambda(imag_idx))) / scale;
                hyperbola.branch = 1.0;

                for (int i = 0; i < 3; ++i) {
                    hyperbola.axis_x[i] = real_axis.x() * plane.axis_x[i] +
                        real_axis.y() * plane.axis_y[i];
                    hyperbola.axis_y[i] = imag_axis.x() * plane.axis_x[i] +
                        imag_axis.y() * plane.axis_y[i];
                }

                return hyperbola;
            }
}  // namespace

            // =============================================================================
            // Approximation error computation
            // =============================================================================

namespace {
            /// <summary>
            /// Evaluates the conic F(x,y) = Ax² + Bxy + Cy² + Dx + Ey + F at a point.
            /// </summary>
            double EvalConic(const ConicCoeffs& c, double x, double y) {
                return c.A * x * x + c.B * x * y + c.C * y * y + c.D * x + c.E * y + c.F;
            }

            /// <summary>
            /// Computes the line fit error: distance from the points to the line.
            /// </summary>
            double ComputeErrorLine(
                const std::vector<Vec3>& points_3d,
                const LineData& line) {

                double max_error = 0.0;
                for (const auto& p : points_3d) {
                    Vec3 d;
                    for (int i = 0; i < 3; ++i) d[i] = p[i] - line.origin[i];

                    Vec3 cross;
                    cross[0] = d[1] * line.direction[2] - d[2] * line.direction[1];
                    cross[1] = d[2] * line.direction[0] - d[0] * line.direction[2];
                    cross[2] = d[0] * line.direction[1] - d[1] * line.direction[0];

                    const double error = std::sqrt(
                        cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]);
                    max_error = std::max(max_error, error);
                }
                return max_error;
            }

            /// <summary>
            /// Computes the circle fit error: |dist(center, p) - radius|.
            /// </summary>
            double ComputeErrorCircle(
                const std::vector<Vec3>& points_3d,
                const CircleData& circle) {

                double max_error = 0.0;
                for (const auto& p : points_3d) {
                    Vec3 d;
                    for (int i = 0; i < 3; ++i) d[i] = p[i] - circle.center[i];

                    const double dist = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
                    const double error = std::abs(dist - circle.radius);
                    max_error = std::max(max_error, error);
                }
                return max_error;
            }

            /// <summary>
            /// Computes the conic fit error through the value F(x,y).
            /// Normalization by the gradient converts the algebraic residual
            /// into a spatial error.
            /// </summary>
            double ComputeErrorConic(
                const std::vector<Vec3>& points_3d,
                const PlaneData& plane,
                const ConicCoeffs& coefs,
                const Vec2& center_2d,
                double scale) {

                double max_error = 0.0;

                for (const auto& p : points_3d) {
                    Vec3 d;
                    for (int i = 0; i < 3; ++i) d[i] = p[i] - plane.point[i];

                    const double u = d[0] * plane.axis_x[0] + d[1] * plane.axis_x[1] + d[2] * plane.axis_x[2];
                    const double v = d[0] * plane.axis_y[0] + d[1] * plane.axis_y[1] + d[2] * plane.axis_y[2];

                    const double u_s = (u - center_2d[0]) * scale;
                    const double v_s = (v - center_2d[1]) * scale;

                    const double f_val = EvalConic(coefs, u_s, v_s);

                    const double df_dx = 2.0 * coefs.A * u_s + coefs.B * v_s + coefs.D;
                    const double df_dy = coefs.B * u_s + 2.0 * coefs.C * v_s + coefs.E;
                    const double grad_mag = std::sqrt(df_dx * df_dx + df_dy * df_dy);

                    // Spatial error ≈ |F| / |grad F|: first-order distance to
                    // the conic; division by scale returns to original units
                    const double error = (grad_mag > kAbsoluteToleranceFloor)
                        ? (std::abs(f_val) / grad_mag / scale)
                        : std::abs(f_val);

                    max_error = std::max(max_error, error);
                }

                return max_error;
            }
}  // namespace

            // =============================================================================
            // Characteristic size of the point set
            // =============================================================================

namespace {
            /// <summary>
            /// Computes the characteristic size of the point set
            /// (maximum distance from the centroid).
            /// </summary>
            double ComputePointsCharSize(const std::vector<Vec3>& points_3d) {
                if (points_3d.empty()) return 1.0;

                Vec3 centroid = { 0.0, 0.0, 0.0 };
                for (const auto& p : points_3d) {
                    centroid[0] += p[0];
                    centroid[1] += p[1];
                    centroid[2] += p[2];
                }
                const double n = static_cast<double>(points_3d.size());
                centroid[0] /= n;
                centroid[1] /= n;
                centroid[2] /= n;

                double max_dist = 0.0;
                for (const auto& p : points_3d) {
                    const double dx = p[0] - centroid[0];
                    const double dy = p[1] - centroid[1];
                    const double dz = p[2] - centroid[2];
                    const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
                    max_dist = std::max(max_dist, dist);
                }

                return std::max(max_dist, 1e-300);
            }
}  // namespace

            // =============================================================================
            // Public functions of the module
            // =============================================================================

            /// <summary>
            /// Recognizes an analytic curve from a set of 3D points.
            /// Tries all types and selects the one with the minimal error.
            /// The absolute tolerance is derived from the characteristic size
            /// of the point set, which makes it invariant to scaling.
            /// </summary>
            RecognitionResult RecognizeCurve(
                const std::vector<Vec3>& points_3d,
                const SolverConfig& config) {

                RecognitionResult best_result;
                best_result.recognized = false;
                best_result.error = std::numeric_limits<double>::infinity();

                if (points_3d.size() < 5) return best_result;

                // The characteristic size turns the relative tolerance into an absolute one
                const double char_size = ComputePointsCharSize(points_3d);
                const double abs_tol = (config.absolute_tolerance > 0.0)
                    ? config.absolute_tolerance
                    : config.relative_tolerance * char_size;

                auto plane = FitPlane(points_3d, abs_tol);
                if (!plane.valid) return best_result;

                // Coplanarity check: a spatial curve must not be recognized
                // as a planar conic.
                double max_plane_dist = 0.0;
                for (const auto& p : points_3d) {
                    const Vec3 d{ p[0] - plane.point[0], p[1] - plane.point[1],
                                  p[2] - plane.point[2] };
                    const double dist = std::abs(d[0] * plane.normal[0] +
                        d[1] * plane.normal[1] + d[2] * plane.normal[2]);
                    max_plane_dist = std::max(max_plane_dist, dist);
                }
                if (max_plane_dist > std::max(abs_tol * 10.0, char_size * 1e-9)) {
                    return best_result;
                }

                auto points_2d = ProjectToPlane(points_3d, plane);

                Vec2 center_2d;
                double scale_2d;
                auto scaled_2d = ScalePoints2d(points_2d, center_2d, scale_2d);

                double conic_rank_ratio = 0.0;
                auto coefs_opt = SolveConicSystem(scaled_2d, abs_tol, conic_rank_ratio);

                // Try all types and collect candidates
                std::vector<RecognitionCandidate> candidates;
                candidates.reserve(6);

                // 1. Line
                {
                    auto line = ExtractLineData(points_3d);
                    const double dir_norm = std::sqrt(line.direction[0] * line.direction[0] +
                        line.direction[1] * line.direction[1] + line.direction[2] * line.direction[2]);
                    double error = ComputeErrorLine(points_3d, line);
                    if (dir_norm > kAbsoluteToleranceFloor &&
                        error < std::numeric_limits<double>::infinity()) {
                        RecognitionCandidate c;
                        c.type = RecognizedType::Line;
                        c.error = error;
                        c.line = line;
                        candidates.push_back(c);
                    }
                }

                // 2. Circle
                {
                    auto circle = ExtractCircleData(points_3d, plane);
                    const double normal_norm = std::sqrt(circle.normal[0] * circle.normal[0] +
                        circle.normal[1] * circle.normal[1] + circle.normal[2] * circle.normal[2]);
                    double error = ComputeErrorCircle(points_3d, circle);
                    if (circle.radius > kAbsoluteToleranceFloor &&
                        normal_norm > kAbsoluteToleranceFloor &&
                        error < std::numeric_limits<double>::infinity()) {
                        RecognitionCandidate c;
                        c.type = RecognizedType::Circle;
                        c.error = error;
                        c.circle = circle;
                        candidates.push_back(c);
                    }
                }

                // 3-5. Conics (only if the system is solved and the points are not collinear)
                if (coefs_opt && conic_rank_ratio > 1e-6) {
                    const auto coefs = coefs_opt.value();

                    // 3. Ellipse
                    {
                        auto ellipse = ExtractEllipseData(coefs, plane, center_2d, scale_2d);
                        if (ellipse.radius_x > kAbsoluteToleranceFloor &&
                            ellipse.radius_y > kAbsoluteToleranceFloor) {
                            double error = ComputeErrorConic(
                                points_3d, plane, coefs, center_2d, scale_2d);
                            if (error < std::numeric_limits<double>::infinity()) {
                                RecognitionCandidate c;
                                c.type = RecognizedType::Ellipse;
                                c.error = error;
                                c.ellipse = ellipse;
                                candidates.push_back(c);
                            }
                        }
                    }

                    // 4. Parabola
                    {
                        auto parabola = ExtractParabolaData(coefs, plane, center_2d, scale_2d);
                        if (std::abs(parabola.a) > kAbsoluteToleranceFloor) {
                            double error = ComputeErrorConic(
                                points_3d, plane, coefs, center_2d, scale_2d);
                            if (error < std::numeric_limits<double>::infinity()) {
                                RecognitionCandidate c;
                                c.type = RecognizedType::Parabola;
                                c.error = error;
                                c.parabola = parabola;
                                candidates.push_back(c);
                            }
                        }
                    }

                    // 5. Hyperbola
                    {
                        auto hyperbola = ExtractHyperbolaData(coefs, plane, center_2d, scale_2d, scaled_2d);
                        if (hyperbola.a > kAbsoluteToleranceFloor &&
                            hyperbola.b > kAbsoluteToleranceFloor) {
                            double error = ComputeErrorConic(
                                points_3d, plane, coefs, center_2d, scale_2d);
                            if (error < std::numeric_limits<double>::infinity()) {
                                RecognitionCandidate c;
                                c.type = RecognizedType::Hyperbola;
                                c.error = error;
                                c.hyperbola = hyperbola;
                                candidates.push_back(c);
                            }
                        }
                    }
                }

                // Select the candidate with the minimal error
                if (candidates.empty()) return best_result;

                auto best = std::min_element(candidates.begin(), candidates.end(),
                    [](const RecognitionCandidate& a, const RecognitionCandidate& b) {
                        return a.error < b.error;
                    });

                if (best->error > abs_tol) {
                    return best_result; // Not recognized
                }

                best_result.type = best->type;
                best_result.error = best->error;
                best_result.recognized = true;

                switch (best_result.type) {
                case RecognizedType::Line:
                    best_result.line = best->line;
                    break;
                case RecognizedType::Circle:
                    best_result.circle = best->circle;
                    break;
                case RecognizedType::Ellipse: {
                    const EllipseData& e = best->ellipse;
                    const double rmax = std::max(e.radius_x, e.radius_y);
                    if (std::abs(e.radius_x - e.radius_y) <= std::max(1e-9 * rmax, 1e-12)) {
                        CircleData circle;
                        circle.center = e.center;
                        circle.radius = 0.5 * (e.radius_x + e.radius_y);
                        circle.axis_x = e.axis_x;
                        circle.normal = {
                            e.axis_x[1] * e.axis_y[2] - e.axis_x[2] * e.axis_y[1],
                            e.axis_x[2] * e.axis_y[0] - e.axis_x[0] * e.axis_y[2],
                            e.axis_x[0] * e.axis_y[1] - e.axis_x[1] * e.axis_y[0]
                        };
                        const double n = std::sqrt(circle.normal[0] * circle.normal[0] +
                            circle.normal[1] * circle.normal[1] + circle.normal[2] * circle.normal[2]);
                        if (n > 0.0) {
                            for (int i = 0; i < 3; ++i) circle.normal[i] /= n;
                        }
                        best_result.type = RecognizedType::Circle;
                        best_result.circle = circle;
                    }
                    else {
                        best_result.ellipse = e;
                    }
                    break;
                }
                case RecognizedType::Parabola:
                    best_result.parabola = best->parabola;
                    break;
                case RecognizedType::Hyperbola:
                    best_result.hyperbola = best->hyperbola;
                    break;
                default:
                    best_result.recognized = false;
                    break;
                }

                return best_result;
            }

            /// <summary>
            /// Recognizes an analytic curve from raw Levin curve data.
            /// Samples the curve first, then runs recognition.
            /// </summary>
            RecognitionResult RecognizeCurveFromLevin(
                const RawLevinCurve& curve,
                const SolverConfig& config) {

                auto sampled = SampleLevinCurve(curve, config);

                if (sampled.points.size() < 5) {
                    RecognitionResult result;
                    result.recognized = false;
                    return result;
                }

                return RecognizeCurve(sampled.points, config);
            }

            /// <summary>
            /// Recognizes an analytic curve from a pre-sampled point set.
            /// </summary>
            /// <param name="points">Sample points of the curve</param>
            /// <param name="config">Solver configuration with tolerances</param>
            /// <returns>Recognition result for the best-fitting curve type</returns>
            RecognitionResult RecognizeCurveFromPoints(
                const std::vector<Vec3>& points, const SolverConfig& config) {
                return RecognizeCurve(points, config);
            }

            /// <summary>
            /// Converts the recognition result to CurveGeometry.
            /// </summary>
            CurveGeometry RecognitionResult::ToCurveGeometry() const {
                switch (type) {
                case RecognizedType::Line:
                    return line;
                case RecognizedType::Circle:
                    return circle;
                case RecognizedType::Ellipse:
                    return ellipse;
                case RecognizedType::Parabola:
                    return parabola;
                case RecognizedType::Hyperbola:
                    return hyperbola;
                default:
                    return SampledCurveData{};
                }
            }

        } // namespace recognize
    } // namespace internal
} // namespace levins_lib