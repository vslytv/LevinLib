// =============================================================================
// levins_lib — standalone library for quadric surface intersection
// Module: exact conversion of analytic curves to NURBS (implementation)
// =============================================================================
#include "levin_nurbs.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

namespace levins_lib {

namespace {

constexpr double kTwoPi = 6.283185307179586476925286766559;
constexpr double kHalfPi = 1.57079632679489661923132169163975;
constexpr double kClosedSpanTol = 1e-6;
// Upper bound on the middle weight of a rational quadratic hyperbola
// segment: the weight equals cosh(half of the parameter span) and grows
// exponentially with the span. Capping the weight limits the eccentricity
// of the segment basis and keeps the rational evaluation well conditioned.
constexpr double kMaxHyperbolaWeight = 4.0;
constexpr double kWComponentFloor = 1e-300;

/// <summary>Component-wise sum of two vectors.</summary>
Vec3 Vadd(const Vec3& a, const Vec3& b) {
    return Vec3{a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

/// <summary>Scalar multiplication of a vector.</summary>
Vec3 Vscale(double s, const Vec3& a) {
    return Vec3{s * a[0], s * a[1], s * a[2]};
}

/// <summary>Cross product of two vectors.</summary>
Vec3 Vcross(const Vec3& a, const Vec3& b) {
    return Vec3{a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0]};
}

/// <summary>Evaluates the line point at parameter t.</summary>
Vec3 PointAt(const LineData& c, double t) {
    return Vec3{c.origin[0] + t * c.direction[0],
                c.origin[1] + t * c.direction[1],
                c.origin[2] + t * c.direction[2]};
}

/// <summary>Evaluates the circle point at angle t (radians).</summary>
Vec3 PointAt(const CircleData& c, double t) {
    const double cs = std::cos(t);
    const double sn = std::sin(t);
    const Vec3 ay = Vcross(c.normal, c.axis_x);
    Vec3 p = Vadd(c.center, Vscale(c.radius * cs, c.axis_x));
    return Vadd(p, Vscale(c.radius * sn, ay));
}

/// <summary>Evaluates the ellipse point at angle t (radians).</summary>
Vec3 PointAt(const EllipseData& c, double t) {
    const double cs = std::cos(t);
    const double sn = std::sin(t);
    Vec3 p = Vadd(c.center, Vscale(c.radius_x * cs, c.axis_x));
    return Vadd(p, Vscale(c.radius_y * sn, c.axis_y));
}

/// <summary>Evaluates the parabola point at parameter t.</summary>
Vec3 PointAt(const ParabolaData& c, double t) {
    Vec3 p = Vadd(c.origin, Vscale(t, c.axis_x));
    return Vadd(p, Vscale(c.a * t * t, c.axis_y));
}

/// <summary>Evaluates the hyperbola branch point at parameter t.</summary>
Vec3 PointAt(const HyperbolaData& c, double t) {
    const double x = c.branch * c.a * std::cosh(t);
    Vec3 p = Vadd(c.center, Vscale(x, c.axis_x));
    return Vadd(p, Vscale(c.b * std::sinh(t), c.axis_y));
}

// -----------------------------------------------------------------------------
// Rational quadratic segments of conics
// -----------------------------------------------------------------------------

struct ConicSegment {
    Vec3 start{};
    Vec3 middle{};
    Vec3 end{};
    double weight = 1.0;
};

/// <summary>
/// Appends the exact rational quadratic segment of a circular arc.
/// The middle control point sits at the end-tangent intersection, at
/// distance radius / cos(h) from the center, and the weight is cos(h).
/// </summary>
void PushArc(std::vector<ConicSegment>& segs, const CircleData& c,
              double t0, double t1) {
    const double h = 0.5 * (t1 - t0);
    const double tm = 0.5 * (t0 + t1);
    const double cw = std::cos(h);
    const double rm = c.radius / cw;
    const Vec3 ay = Vcross(c.normal, c.axis_x);
    ConicSegment s;
    s.start = PointAt(c, t0);
    s.end = PointAt(c, t1);
    Vec3 m = Vadd(c.center, Vscale(rm * std::cos(tm), c.axis_x));
    s.middle = Vadd(m, Vscale(rm * std::sin(tm), ay));
    s.weight = cw;
    segs.push_back(s);
}

/// <summary>
/// Appends the exact rational quadratic segment of an elliptical arc.
/// The middle control point is scaled by 1 / cos(h) along both axes and
/// the weight is cos(h).
/// </summary>
void PushArc(std::vector<ConicSegment>& segs, const EllipseData& c,
              double t0, double t1) {
    const double h = 0.5 * (t1 - t0);
    const double tm = 0.5 * (t0 + t1);
    const double cw = std::cos(h);
    ConicSegment s;
    s.start = PointAt(c, t0);
    s.end = PointAt(c, t1);
    Vec3 m = Vadd(c.center,
                  Vscale(c.radius_x * std::cos(tm) / cw, c.axis_x));
    s.middle = Vadd(m, Vscale(c.radius_y * std::sin(tm) / cw, c.axis_y));
    s.weight = cw;
    segs.push_back(s);
}

/// <summary>
/// Appends the exact rational quadratic segment of a hyperbola arc.
/// The middle control point is scaled by 1 / cosh(h) along both axes and
/// the weight is cosh(h); see kMaxHyperbolaWeight for the span bound.
/// </summary>
void PushArc(std::vector<ConicSegment>& segs, const HyperbolaData& c,
              double t0, double t1) {
    const double h = 0.5 * (t1 - t0);
    const double tm = 0.5 * (t0 + t1);
    const double ch = std::cosh(h);
    ConicSegment s;
    s.start = PointAt(c, t0);
    s.end = PointAt(c, t1);
    Vec3 m = Vadd(c.center,
                  Vscale(c.branch * c.a * std::cosh(tm) / ch, c.axis_x));
    s.middle = Vadd(m,
                    Vscale(c.b * std::sinh(tm) / ch, c.axis_y));
    s.weight = ch;
    segs.push_back(s);
}

/// <summary>
/// Assembles consecutive conic segments into one clamped quadratic NURBS.
/// Interior knots are doubled, which makes adjacent segments meet with
/// C1 continuity while preserving exactness of each piece.
/// </summary>
void AssembleConic(const std::vector<ConicSegment>& segs, NurbsCurveData& out) {
    const std::size_t n = segs.size();
    out.degree = 2;
    out.control_points.clear();
    out.weights.clear();
    out.knots.clear();
    out.control_points.reserve(2 * n + 1);
    out.weights.reserve(2 * n + 1);
    for (std::size_t i = 0; i < n; ++i) {
        out.control_points.push_back(segs[i].start);
        out.control_points.push_back(segs[i].middle);
        out.weights.push_back(1.0);
        out.weights.push_back(segs[i].weight);
    }
    out.control_points.push_back(segs[n - 1].end);
    out.weights.push_back(1.0);
    out.knots.reserve(out.control_points.size() + 3);
    out.knots.push_back(0.0);
    out.knots.push_back(0.0);
    out.knots.push_back(0.0);
    for (std::size_t i = 1; i < n; ++i) {
        const double k = static_cast<double>(i) / static_cast<double>(n);
        out.knots.push_back(k);
        out.knots.push_back(k);
    }
    out.knots.push_back(1.0);
    out.knots.push_back(1.0);
    out.knots.push_back(1.0);
}

// -----------------------------------------------------------------------------
// Per-type builders
// -----------------------------------------------------------------------------

/// <summary>Builds a degree-1 NURBS for the line segment over dom.</summary>
NurbsCurveData BuildLine(const LineData& c, const Vec2& dom) {
    NurbsCurveData out;
    out.degree = 1;
    out.control_points = {PointAt(c, dom[0]), PointAt(c, dom[1])};
    out.weights = {1.0, 1.0};
    out.knots = {0.0, 0.0, 1.0, 1.0};
    return out;
}

/// <summary>Builds an exact quadratic NURBS for the parabola segment over dom.</summary>
NurbsCurveData BuildParabola(const ParabolaData& c, const Vec2& dom) {
    const double tm = 0.5 * (dom[0] + dom[1]);
    NurbsCurveData out;
    out.degree = 2;
    // A parabola f(t) = o + t*ax + a*t^2*ay is its own exact quadratic
    // Bezier form: the middle control point of the segment on [t0, t1] is
    // P1 = f(t0) + f'(t0) * (t1 - t0) / 2, which expands to
    // o + tm*ax + a*dom[0]*dom[1]*ay. The ay coefficient is the product of
    // the endpoint parameters, not a*(tm)^2 (weights stay 1).
    Vec3 m = Vadd(c.origin, Vscale(tm, c.axis_x));
    out.control_points = {PointAt(c, dom[0]),
                          Vadd(m, Vscale(c.a * dom[0] * dom[1], c.axis_y)),
                          PointAt(c, dom[1])};
    out.weights = {1.0, 1.0, 1.0};
    out.knots = {0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    return out;
}

/// <summary>
/// Builds an exact NURBS for a conic segment by splitting the parameter
/// domain into pieces whose rational quadratic form stays well conditioned.
/// </summary>
template <typename T>
NurbsCurveData BuildConicArcs(const T& c, const Vec2& dom) {
    const double span = dom[1] - dom[0];
    std::size_t n;
    double step;
    if constexpr (std::is_same_v<T, HyperbolaData>) {
        // Largest span per segment: the segment weight is cosh(span / 2),
        // and cosh(step_max / 2) = kMaxHyperbolaWeight, so every produced
        // segment stays within the weight bound; longer domains are split
        // into equal repeats.
        const double step_max = 2.0 * std::acosh(kMaxHyperbolaWeight);
        n = std::max<std::size_t>(
            1, static_cast<std::size_t>(std::ceil(span / step_max)));
        step = span / static_cast<double>(n);
    } else {
        const bool closed = span >= kTwoPi - kClosedSpanTol;
        n = closed
                ? 4u
                : std::max<std::size_t>(
                      1, static_cast<std::size_t>(std::ceil(span / kHalfPi)));
        step = closed ? kHalfPi : span / static_cast<double>(n);
    }
    std::vector<ConicSegment> segs;
    segs.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        PushArc(segs, c, dom[0] + static_cast<double>(i) * step,
                 dom[0] + static_cast<double>(i + 1) * step);
    }
    NurbsCurveData out;
    AssembleConic(segs, out);
    return out;
}

} // namespace

// =============================================================================
// Public API
// =============================================================================

bool NurbsCurveData::IsValid() const {
    if (degree < 1) return false;
    if (control_points.size() < 2) return false;
    if (weights.size() != control_points.size()) return false;
    if (knots.size() != control_points.size() + static_cast<std::size_t>(degree) + 1)
        return false;
    for (const double w : weights) {
        if (!std::isfinite(w) || !(w > 0.0)) return false;
    }
    for (const double k : knots) {
        if (!std::isfinite(k)) return false;
    }
    for (std::size_t i = 1; i < knots.size(); ++i) {
        if (knots[i] < knots[i - 1]) return false;
    }
    const std::size_t d = static_cast<std::size_t>(degree);
    if (!(knots[0] == knots[d])) return false;
    if (!(knots[knots.size() - 1] == knots[knots.size() - 1 - d])) return false;
    for (const Vec3& p : control_points) {
        for (const double x : p) {
            if (!std::isfinite(x)) return false;
        }
    }
    return true;
}

Vec2 NurbsCurveData::ParameterDomain() const {
    if (knots.size() < 2 * static_cast<std::size_t>(degree) + 2) {
        return Vec2{0.0, 0.0};
    }
    const std::size_t d = static_cast<std::size_t>(degree);
    return Vec2{knots[d], knots[knots.size() - 1 - d]};
}

std::optional<NurbsCurveData> CurveToNurbs(const TrimmedCurve& curve) {
    const Vec2 dom = curve.ParameterDomain;
    for (const double t : dom) {
        if (!std::isfinite(t)) return std::nullopt;
    }
    if (!(dom[1] > dom[0])) return std::nullopt;
    std::optional<NurbsCurveData> out;
    std::visit([&](const auto& g) {
        using D = std::decay_t<decltype(g)>;
        if constexpr (std::is_same_v<D, LineData>) {
            out = BuildLine(g, dom);
        } else if constexpr (std::is_same_v<D, CircleData>) {
            out = BuildConicArcs(g, dom);
        } else if constexpr (std::is_same_v<D, EllipseData>) {
            out = BuildConicArcs(g, dom);
        } else if constexpr (std::is_same_v<D, ParabolaData>) {
            out = BuildParabola(g, dom);
        } else if constexpr (std::is_same_v<D, HyperbolaData>) {
            out = BuildConicArcs(g, dom);
        } else {
            out = std::nullopt;
        }
    }, curve.geometry);
    if (out && curve.orientation == CurveOrientation::Reversed) {
        std::reverse(out->control_points.begin(), out->control_points.end());
        std::reverse(out->weights.begin(), out->weights.end());
    }
    return out;
}

std::optional<Vec3> EvaluateNurbsPoint(const NurbsCurveData& nurbs, double u) {
    if (!nurbs.IsValid()) return std::nullopt;
    const std::size_t d = static_cast<std::size_t>(nurbs.degree);
    const std::size_t n = nurbs.control_points.size();
    const std::size_t m = nurbs.knots.size();
    u = std::clamp(u, nurbs.knots[d], nurbs.knots[m - 1 - d]);
    // Stage 1: locate the knot span - the largest index k with
    // knots[k] <= u; the d+1 active control points are k-d..k.
    std::size_t k = d;
    if (u >= nurbs.knots[m - 1 - d]) {
        k = n - 1;
    } else {
        std::size_t lo = d;
        std::size_t hi = n - 1;
        while (lo < hi) {
            const std::size_t mid = (lo + hi + 1) / 2;
            if (nurbs.knots[mid] <= u) lo = mid; else hi = mid - 1;
        }
        k = lo;
    }
    // Stage 2: embed the active control points into homogeneous coordinates
    // (position * weight, weight) so the rational curve turns polynomial 4D.
    std::vector<Vec4> tmp(d + 1);
    for (std::size_t j = 0; j <= d; ++j) {
        const std::size_t idx = k - d + j;
        const double w = nurbs.weights[idx];
        const Vec3& p = nurbs.control_points[idx];
        tmp[j] = Vec4{p[0] * w, p[1] * w, p[2] * w, w};
    }
    // Stage 3: de Boor recursion. Round r replaces tmp[j] with the convex
    // combination (1-alpha)*tmp[j-1] + alpha*tmp[j], alpha taken from the
    // knot differences; after d rounds tmp[d] is the homogeneous point Y(u).
    for (std::size_t r = 1; r <= d; ++r) {
        for (std::size_t j = d; j >= r; --j) {
            const std::size_t i_left = k + j - d;
            const std::size_t i_right = k + j + 1 - r;
            const double den = nurbs.knots[i_right] - nurbs.knots[i_left];
            const double alpha = (den > 0.0)
                ? (u - nurbs.knots[i_left]) / den : 0.0;
            for (std::size_t c = 0; c < 4; ++c) {
                tmp[j][c] = (1.0 - alpha) * tmp[j - 1][c] + alpha * tmp[j][c];
            }
        }
    }
    // Stage 4: projective division by the w component; a vanishing w marks
    // a point at infinity and is rejected.
    const double w = tmp[d][3];
    if (!(std::abs(w) > kWComponentFloor)) return std::nullopt;
    return Vec3{tmp[d][0] / w, tmp[d][1] / w, tmp[d][2] / w};
}

} // namespace levins_lib
