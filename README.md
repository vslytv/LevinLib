# LevinLib

Standalone C++17 library for the intersection of two quadric surfaces
(plane, sphere, cylinder, cone). The solver is built around the Levin
method: the intersection is extracted from the pencil of the two
quadratic forms, parameterized on ruled members of the pencil, sampled
adaptively, and recognized into analytic types (line, circle, ellipse,
parabola, hyperbola) where possible.

- Exact-by-construction topology: pencil members, singular points, and
  branches are derived algebraically, not guessed from samples.
- Honest diagnostics: every result reports the requested tolerance, an
  achieved-error estimate, the arithmetic actually used, and scale
  disparity of the scene.
- Deterministic: identical input yields identical output; the result
  does not depend on the order of the two surfaces.
- Self-contained: public headers depend only on the standard library;
  Eigen is used internally and fetched by CMake.
- Serialization: scenes, solver settings, and results can be saved and
  loaded as plain text for bug reproduction.

## Screenshots

Main window with the sphere-plane scene and the result panel:

![Demo overview](docs/demo-overview.png)

Tilted cylinder-cone scene with two trimmed intersection curves:

![Two intersection curves](docs/demo-two-curves.png)

## Contents

1. [Build and install](#build-and-install)
2. [Quick start](#quick-start)
3. [Input model](#input-model)
4. [SolverConfig reference](#solverconfig-reference)
5. [Choosing tolerances](#choosing-tolerances)
6. [Precision modes](#precision-modes)
7. [Solver pipeline](#solver-pipeline)
8. [Reading the result](#reading-the-result)
9. [Sampling and NURBS](#sampling-and-nurbs)
10. [Serialization](#serialization)
11. [Known limitations](#known-limitations)
12. [Testing](#testing)

## Build and install

Requirements: CMake 3.14+, a C++17 compiler (g++ or clang++), and
network access during configure (Eigen, GoogleTest, and the demo
dependencies are fetched automatically). Building the demo also needs
GLFW prerequisites: on Linux install the X11 and OpenGL development
packages (`libx11-dev libxrandr-dev libxinerama-dev libxcursor-dev
libxi-dev libgl1-mesa-dev`); on Windows a Visual Studio 2019 or newer
installation with the C++ workload provides everything.

```sh
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build          # 372 tests
cmake --install build --prefix /opt/levin
```

One-shot scripts configure, build, and optionally run the test suite:

```sh
bash scripts/build.sh --test    # Linux
scripts\build.bat --test        # Windows (Visual Studio generator)
```

A minimal consumer:

```sh
g++ -std=c++17 app.cpp -I/opt/levin/include -L/opt/levin/lib -llevin
```

Configure options: `LEVIN_BUILD_DEMO=ON/OFF` (ImGui demo, on by
default), `LEVIN_WITH_SANITIZERS=ON/OFF` (ASan+UBSan build for local
verification).

## Quick start

Plane `z = 0` against the unit sphere. The intersection is the unit
circle in the plane `z = 0`.

```cpp
#include <cstdio>
#include <variant>

#include "levin_curves.h"
#include "levin_intersector.h"
#include "levin_surfaces.h"

using namespace levins_lib;

int main() {
  IntersectionInput in;
  in.surface1.type = SurfaceType::Plane;
  in.surface1.matrix = Mat4::zero();
  in.surface1.matrix(2, 3) = 0.5;        // linear form: x^T M x = z = 0
  in.surface1.matrix(3, 2) = 0.5;        // a plane uses m(2,3)=m(3,2)=c/2, not m(2,2)
  in.surface1.frame = LocalFrame::identity();

  in.surface2.type = SurfaceType::Sphere;
  in.surface2.matrix = Mat4::identity();
  in.surface2.matrix(3, 3) = -1.0;       // x^2 + y^2 + z^2 - r^2 = 0
  in.surface2.radius = 1.0;
  in.surface2.frame = LocalFrame::identity();

  in.uv1.u_range = { -2.0, 2.0 };
  in.uv1.v_range = { -2.0, 2.0 };
  in.uv2.u_range = { 0.0, 6.283185307179586 };
  in.uv2.v_range = { -1.5707963267948966, 1.5707963267948966 };
  in.uv2.u_periodic = true;

  SolverConfig cfg;                      // defaults are a good start
  const IntersectionOutput out = IntersectQuadrics(in, cfg);

  if (out.status != ErrorCode::Success) {
    std::printf("failed: %d\n", static_cast<int>(out.status));
    return 1;
  }
  for (const TrimmedCurve& c : out.curves) {
    if (const auto* circle = std::get_if<CircleData>(&c.geometry)) {
      std::printf("circle r=%.6f at (%.3f, %.3f, %.3f)\n",
                  circle->radius, circle->center[0],
                  circle->center[1], circle->center[2]);
    }
  }
  std::printf("achieved %.3e (requested %.3e)\n",
              out.achieved_error, out.requested_tolerance);
  return 0;
}
```

Output:

```text
circle r=1.000000 at (-0.000, 0.000, 0.000)
achieved 2.248e-16 (requested 3.464e-08)
```

The solver defaults are tuned for scenes of order unit size. Everything
below explains what the knobs mean, what to do when the status is not
`Success`, and how to interpret the report.

## Input model

A quadric is the zero set of a quadratic form: points `x` with
`x^T * M * x = 0`, where `M` is a 4x4 symmetric matrix in homogeneous
coordinates (row-major, `m(i, j)`).

- Plane: one row/column pair encodes the linear equation. A plane
  `c1*x + c2*y + c3*z + d = 0` uses `m(0, 3) = c1/2`, `m(1, 3) = c2/2`,
  `m(2, 3) = c3/2`, `m(3, 3) = d`. Do not put `c3^2` into `m(2, 2)`:
  a squared linear term makes the form a degenerate rank-1 double
  plane, which the solver rejects with `UnsupportedInput`.
- Sphere of radius `r` at the origin: identity matrix with
  `m(3, 3) = -r^2`.
- Cylinder and cone are axis-aligned by their matrices and are then
  carried into world space by the `LocalFrame` (origin plus orthonormal
  axes `axis_x`, `axis_y`, `axis_z`).
- `radius` stores `r` for spheres and cylinders; for cones it stores the
  radius at height 1 and `cone_half_angle` the opening angle.

`UVDomain` clips the computation to a window of the surface parameter
space. `u_periodic`/`v_periodic` mark angle-like parameters; periodic
windows may wrap through the seam. The default `UVDomain::full()` is a
large finite box, not infinity.

The input is canonicalized internally: swapping the two surfaces gives
the same result.

## SolverConfig reference

| Field | Default | Meaning |
|---|---|---|
| `absolute_tolerance` | `0.0` | Bound on the distance from returned points to the true curve, world units. `0` derives `relative_tolerance * characteristic_length`. |
| `relative_tolerance` | `1e-8` | Relative scale for the derived tolerance (used when `absolute_tolerance` is 0). |
| `angular_tolerance` | `1e-6` | Radian accuracy of frame and direction checks. |
| `interval_tolerance` | `1e-9` | Tolerance for parameter-interval decisions (splits, gluing). |
| `reference_origin` | `{0,0,0}` | Normalization center when `use_reference_origin` is on. |
| `use_reference_origin` | `false` | Normalize around the given point instead of the automatic center. |
| `sample_min_count` | `64` | Points per curve returned by `SampleLevinCurve`; at least 2. |
| `sample_max_count` | `8192` | Hard cap on the point count of any returned curve. |
| `sample_angle_tolerance` | `0.08` | Maximum turn (radians) between consecutive adaptive samples. |
| `sample_with_tangents` | `true` | Compute unit tangents (needed by gluing and NURBS). |
| `auto_normalize` | `true` | Solve in a normalized frame, denormalize the result. Turning it off on a badly balanced scene returns `UnsupportedInput` instead of a misleading result. |
| `return_raw_levin` | `false` | Fill the raw `alternative` representation (reserved; not filled today). |
| `trim_by_uv` | `true` | Restrict curves to the UV windows and split at borders. |
| `recognize_analytic` | `true` | Fit analytic types instead of returning raw polylines. |
| `precision_mode` | `Auto` | Internal arithmetic; see below. |
| `tolerance_mode` | `Strict` | `Strict` fails with `ToleranceNotMet`; `Relaxed` returns the best effort. |

Config consistency is checked by `SolverConfig::IsValid()`; an invalid
config yields `InvalidInput` without running the pipeline.

## Choosing tolerances

The one number that matters is `absolute_tolerance`: the solver treats
it as a geometric contract and reports how well it was met in
`achieved_error`.

| Scenario | Settings |
|---|---|
| Typical CAD scene, unit scale | Defaults (`0` derives `1e-8 * l_ref`, about 1e-8 world units). |
| Tight assembly checks | `absolute_tolerance = 1e-9 * scene_scale`, `precision_mode = DoubleDouble`. |
| Scene far from the origin (offset 1e6+) | `use_reference_origin = true`, `reference_origin` near the region of interest; keep `auto_normalize = true`. |
| Mixed scales (`scale_ratio` above 1e3) | Keep `auto_normalize = true`; inspect `scale_ratio` in the report. |
| Tiny features (needle cylinders below 1e-3) | Relative tolerances; resolved down to r ~ 3e-6 with tangents on. |
| Draft visualization | `tolerance_mode = Relaxed` plus `absolute_tolerance = 1e-4 * scene_scale`. |

Two angular tolerances exist on purpose: `angular_tolerance` bounds
direction checks in the algebra, `sample_angle_tolerance` controls how
densely curves are sampled. Sampling density does not change the
geometry contract.

## Precision modes

| Request | Arithmetic actually used |
|---|---|
| `Double` | Companion-matrix roots with double polishing. Fastest; expect visible degradation on near-degenerate pencils. |
| `Auto` | double-double on critical operations (pencil determinant, root polishing). Current default behavior of `Auto`. |
| `LongDouble` | Currently the same double-double path as `Auto` and `DoubleDouble`. |
| `DoubleDouble` | double-double on critical operations. |

The field `precision_used` in the result reports what actually ran:
`Auto`, `LongDouble`, and `DoubleDouble` all report `DoubleDouble`
today. This is deliberate: the enum names stay stable while the
internal policy may change.

## Solver pipeline

Stages in execution order; names match the source comments.

1. Validation and canonicalization: config check, surface ordering.
2. Scale context: surface extents, characteristic length, scale ratio,
   effective tolerance, normalization (scale plus translation).
3. Coincidence: proportional matrices end with `SurfacesCoincident`.
4. Degenerate input check: (near-)zero matrices end with
   `UnsupportedInput`.
5. Singular points: rank-deficient pencil members produce isolated
   points (tangency contacts, apexes).
6. Pencil members: inertia classification splits the pencil into
   degenerate members (planes, pairs of planes, low-order quadrics).
7. Levin curves: on ruled members the intersection reduces to a
   discriminant polynomial in the ruling parameter; curves are traced
   by an adaptive sampler with tangent-continuous steps.
8. UV processing: split by windows, cleanup of duplicate and overshoot
   points, closure of gaps, outlier filtering, corner splitting,
   merging of tangent-continuous pieces, dedup.
9. Recognition: conic fits with validation on both quadrics; invalid
   fits fall back to sampled data.
10. Domains: parameter ranges from angular coverage; denormalization
    back to world space.

Errors are not sampled into existence: sample points are validated
against both quadric residuals before they enter the output, and the
worst residual becomes `achieved_error`.

## Reading the result

### Status codes and caller actions

| Status | Meaning | What to do |
|---|---|---|
| `Success` | Curves and/or singular points found | Consume the result; check `achieved_error` against the contract. |
| `NoIntersection` | Nothing inside both UV windows | Verify the UV boxes and geometry; an exact tangency may legitimately report this (see `singular_points` and `CheckIntersection`). |
| `SurfacesCoincident` | The forms are proportional | `is_overlapped` is true; no curves are produced. |
| `ToleranceNotMet` | Strict mode; `achieved_error > requested_tolerance` | Retry with `Relaxed`, a larger tolerance, or `DoubleDouble`. |
| `InvalidInput` | Config or frame invalid | Fix the input; nothing was solved. |
| `UnsupportedInput` | A matrix is (near) zero | Fix the surface definition. |
| `IllConditioned`, `UvTrimmingFailed`, `SamplingFailed`, `NotImplemented`, `InternalError` | Reserved | Not produced by the current pipeline. |

`CheckIntersection` answers "do they touch at all" with a bool; it runs
the full pipeline internally and maps any result with curves or
singular points to true.

### Diagnostics

| Field | Meaning |
|---|---|
| `characteristic_length` | Smaller of the two surface extents; the scale all tolerances refer to. |
| `requested_tolerance` | The tolerance actually enforced (configured or derived). |
| `achieved_error` | Max first-order distance estimate `|f|/|grad f|` over all sample points and both quadrics, world units. |
| `precision_used` | Arithmetic that actually ran (`Double` or `DoubleDouble`). |
| `scale_ratio` | `Lmax/Lmin` of the two extents; 1.0 when equal, large values flag mixed-scale scenes. |
| `condition` | Currently `scale_ratio` squared: conditioning of the quadratic-form pair. |
| `singular_points` | Isolated contacts: tangencies, cone apexes on the other surface, degenerate-member vertices, world coordinates. |
| `local_reduction_used` | Reserved; always false today. |
| `is_overlapped` | true only together with `SurfacesCoincident`. |

### Curve records

Each `TrimmedCurve` holds one geometry variant plus the trimmed
parameter domain:

- `LineData`, `CircleData`, `EllipseData`, `ParabolaData`,
  `HyperbolaData`: analytic, validated on both quadrics.
- `SampledCurveData`: ascending `parameters`, matching `points`, and
  unit `tangents` when requested.
- `RawLevinCurve`: reserved; the pipeline does not fill it and the
  `alternative` field stays empty today.

Domain conventions: circles and ellipses are periodic and normally span
`[0, 2*pi]` (or a shorter window when `trim_by_uv` cut them); `is_periodic`
marks a closed curve for sampled data; `TrimmedCurve::IsClosed()`
combines both. Hyperbola branches: the recognizer always stores
`branch = +1` and encodes the actual side in the sign of `axis_x`; the
point formula uses the product `branch * axis_x`, so consumers should
not rely on `branch` alone.

## Sampling and NURBS

- `SampleLevinCurve(const RawLevinCurve&, const SolverConfig&)`
  resamples a raw curve uniformly and returns exactly
  `sample_min_count` points.
- `CurveToNurbs(const TrimmedCurve&)` builds a rational NURBS
  representation for analytic curves (exact for lines, circles,
  ellipses, parabolas; segments for hyperbolas with a bounded weight).
- `EvaluateNurbsPoint(const NurbsCurveData&, double u)` evaluates the
  curve by the de Boor algorithm.

Tangents are required for gluing and for NURBS assembly, so keep
`sample_with_tangents = true` unless the extra work matters.

## Serialization

Plain-text key-value format, human-readable and diff-friendly.

| Function pair | Document |
|---|---|
| `SerializeInput` / `DeserializeInput` | Scene plus solver settings. |
| `SerializeOutput` / `DeserializeOutput` | Solver result: diagnostics, singular points, all curve variants. |
| `SerializeSession` / `DeserializeSession` | One document with `[input]`, `[config]`, `[output]` sections; any output pointer of the reader is optional, so scene-only files stay readable. |

`Serialize*ToFile` / `Deserialize*FromFile` wrap the stream APIs. The
version key is informational: a mismatch never rejects a file, unknown
keys are ignored, which keeps older files readable.

## Known limitations

Honest list; each item is reproducible from the test suite.

- A degenerate double-plane form (for example `m(2, 2) = 1`, the
  zero set `z^2 = 0`) is rejected up front with `UnsupportedInput`;
  build planes from linear terms only.
- `auto_normalize = false` is rejected up front with `UnsupportedInput`
  when an input form is badly balanced: its structural eigenvalue
  ratio (smallest to largest nonzero) falls below
  `10 * max(relative_tolerance, 1e-6)`. A plane encoded through its
  linear term at height h has ratio about `1/(4h^2)`, so unnormalized
  scenes at scale 1e3 and above hit the guard. The remedy is lossless:
  keep normalization on.
- Needle cylinders are resolved down to a radius of about 3e-6 when
  `sample_with_tangents` is on (the default). With tangents off,
  parallel branches closer than a quarter of a local sampling step
  merge into one line.
- Exact sphere-sphere tangency may return `NoIntersection` while still
  reporting the contact in `singular_points`; treat "no curves but
  singular points present" as a touching result.
- `CheckIntersection` has no fast path: it runs the full solver.
- Piece gluing accepts seams of up to a few local sampling steps, so
  merged closed curves may show small gaps at the closure point.
- `local_reduction_used` and `TrimmedCurve::alternative` are reserved
  and never filled today.

## Testing

The repository ships 372 GoogleTest cases covering pair families,
degenerate contacts, UV-window conditions, precision modes, sampling
contracts, NURBS structure, serialization round trips, and metamorphic
invariants (scale, rigid motion, reference-origin). Run with
`ctest --test-dir build`. Sanitizer builds:
`cmake -B build-san -DLEVIN_WITH_SANITIZERS=ON -DLEVIN_BUILD_DEMO=OFF`.
