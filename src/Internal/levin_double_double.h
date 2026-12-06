#pragma once
// =============================================================================
// levins_lib — double-double arithmetic (INTERNAL)
//
// A DD value is the pair (hi, lo) representing the number hi + lo, where lo
// holds the rounding error of hi. The kernels below are error-free
// transformations:
//   quick-two-sum (Knuth; precondition |a| >= |b|),
//   two-sum (Knuth; no precondition),
//   two-product via FMA (one std::fma per product).
// Renormalized results satisfy |lo| <= ulp(hi)/2 as long as no overflow occurs.
// =============================================================================

#include <cmath>
#include <limits>

namespace levins_lib {
namespace internal {

/// <summary>Double-double number: hi is the leading part, lo the trailing error.</summary>
struct DD {
  double hi = 0.0;  ///< leading part; the represented value is hi + lo
  double lo = 0.0;  ///< trailing error term, |lo| <= ulp(hi)/2 when normalized
};

/// <summary>
/// Widens a double to a double-double exactly.
/// </summary>
/// <param name="x">Exact input value</param>
/// <returns>DD with hi = x and a zero error term</returns>
inline DD DdFromDouble(double x) { return DD{x, 0.0}; }

/// <summary>
/// Knuth quick-two-sum: splits a + b into the rounded sum and the exact error.
/// Precondition: |a| >= |b|; use DdTwoSum when the ordering is unknown.
/// </summary>
/// <param name="a">Leading addend</param>
/// <param name="b">Trailing addend</param>
/// <returns>s = fl(a + b) and the error e, so that s + e = a + b exactly</returns>
inline DD DdQuickTwoSum(double a, double b) {
  const double s = a + b;
  const double e = b - (s - a);
  return DD{s, e};
}

/// <summary>
/// Knuth two-sum: splits a + b into the rounded sum and the exact error with
/// no ordering precondition.
/// </summary>
/// <param name="a">First addend</param>
/// <param name="b">Second addend</param>
/// <returns>s = fl(a + b) and the error e, so that s + e = a + b exactly</returns>
inline DD DdTwoSum(double a, double b) {
  const double s = a + b;
  const double bb = s - a;
  const double e = (a - (s - bb)) + (b - bb);
  return DD{s, e};
}

/// <summary>
/// Two-product via FMA: splits a * b into the rounded product and the exact
/// error with a single fused multiply-add.
/// </summary>
/// <param name="a">First factor</param>
/// <param name="b">Second factor</param>
/// <returns>p = fl(a * b) and the error e = fma(a, b, -p), so that
/// p + e = a * b exactly</returns>
inline DD DdTwoProd(double a, double b) {
  const double p = a * b;
  const double e = std::fma(a, b, -p);
  return DD{p, e};
}

/// <summary>
/// Adds two double-double values: high parts via DdTwoSum, low parts
/// accumulated, then renormalized by DdQuickTwoSum.
/// </summary>
/// <param name="a">First operand</param>
/// <param name="b">Second operand</param>
/// <returns>Renormalized sum</returns>
inline DD DdAdd(DD a, DD b) {
  DD s = DdTwoSum(a.hi, b.hi);
  s.lo += a.lo + b.lo;
  return DdQuickTwoSum(s.hi, s.lo);
}

/// <summary>Exact negation of both components.</summary>
/// <param name="a">Operand</param>
/// <returns>-a</returns>
inline DD DdNeg(DD a) { return DD{-a.hi, -a.lo}; }
/// <summary>Subtraction performed as DdAdd(a, DdNeg(b)).</summary>
/// <param name="a">Minuend</param>
/// <param name="b">Subtrahend</param>
/// <returns>Renormalized difference a - b</returns>
inline DD DdSub(DD a, DD b) { return DdAdd(a, DdNeg(b)); }

/// <summary>
/// Multiplies two double-double values: two-product on the high parts plus the
/// cross terms a.hi*b.lo and a.lo*b.hi, renormalized afterwards.
/// </summary>
/// <param name="a">First operand</param>
/// <param name="b">Second operand</param>
/// <returns>Renormalized product</returns>
inline DD DdMul(DD a, DD b) {
  DD p = DdTwoProd(a.hi, b.hi);
  p.lo += a.hi * b.lo + a.lo * b.hi;
  return DdQuickTwoSum(p.hi, p.lo);
}

/// <summary>
/// Divides a by b via three successive quotient corrections q1, q2, q3, each
/// backed by DdMul/DdSub residuals.
/// </summary>
/// <param name="a">Numerator</param>
/// <param name="b">Denominator</param>
/// <returns>Renormalized quotient; 0/0 gives 0, x/0 gives a signed infinity</returns>
inline DD DdDiv(DD a, DD b) {
  if (b.hi == 0.0) {
    if (a.hi == 0.0) return DD{0.0, 0.0};
    const double inf = std::numeric_limits<double>::infinity();
    return a.hi > 0.0 ? DD{inf, inf} : DD{-inf, -inf};
  }
  const double q1 = a.hi / b.hi;
  DD r = DdSub(a, DdMul(DdFromDouble(q1), b));
  const double q2 = r.hi / b.hi;
  r = DdSub(r, DdMul(DdFromDouble(q2), b));
  const double q3 = r.hi / b.hi;
  return DdAdd(DdAdd(DdFromDouble(q1), DdFromDouble(q2)), DdFromDouble(q3));
}

/// <summary>
/// Square root: std::sqrt of the high part followed by one Newton correction
/// step computed in double-double arithmetic.
/// </summary>
/// <param name="a">Operand, expected nonnegative</param>
/// <returns>sqrt(a); 0 when a.hi <= 0</returns>
inline DD DdSqrt(DD a) {
  if (a.hi <= 0.0) return DD{0.0, 0.0};
  const double x = std::sqrt(a.hi);
  DD r = DdSub(a, DdMul(DdFromDouble(x), DdFromDouble(x)));
  const DD corr = DdDiv(r, DdFromDouble(2.0 * x));
  return DdAdd(DdFromDouble(x), corr);
}

/// <summary>Rounds a double-double to the nearest double.</summary>
/// <param name="a">Operand</param>
/// <returns>hi + lo</returns>
inline double DdToDouble(DD a) { return a.hi + a.lo; }
/// <summary>Absolute value as a double.</summary>
/// <param name="a">Operand</param>
/// <returns>|hi + lo|</returns>
inline double DdAbs(DD a) { return std::abs(a.hi + a.lo); }
/// <summary>Absolute value as a double-double.</summary>
/// <param name="a">Operand</param>
/// <returns>a negated when hi < 0, otherwise a unchanged</returns>
inline DD DdAbsValue(DD a) { return a.hi < 0.0 ? DdNeg(a) : a; }

}  // namespace internal
}  // namespace levins_lib
