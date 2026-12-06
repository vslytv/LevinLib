// Mesh and polyline builders plus the orbit camera and MVP transform.
#pragma once

#include "App.h"

#include <vector>

namespace demo {

struct Vec3f {
  float x = 0.0f;
  float y = 0.0f;
  float z = 0.0f;
};

struct Mesh {
  std::vector<float> vertices;
  std::vector<unsigned int> indices;
};

struct Camera {
  float yaw_deg = 35.0f;
  float pitch_deg = 25.0f;
  float distance = 12.0f;
  float target[3] = {0.0f, 0.0f, 0.5f};
};

struct Transform {
  float mvp[16];
  float view[16];
  float proj[16];
  float eye[3];
  float right[3];
  float up[3];
  float fwd[3];
  float fov_tan_half = 0.0f;
  float aspect = 1.0f;
};

Mesh BuildSurfaceMesh(const levins_lib::QuadricSurface& s, const levins_lib::UVDomain& uv);
std::vector<Vec3f> BuildCurvePolyline(const levins_lib::TrimmedCurve& tc);
void CurveColor(int index, float out[3]);
Transform BuildTransform(const Camera& cam, int width, int height);

}  // namespace demo
