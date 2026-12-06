// OpenGL 3.3 core rendering: shaded quadric meshes, the ground grid, and
// ImGui-drawn overlays for intersection curves, singular points, triad.
#include "Renderer.h"

#include "imgui.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace demo {
namespace {

constexpr float kDepthAlpha = 0.45f;
constexpr float kGridExtent = 20.0f;
constexpr float kGridStep = 1.0f;
constexpr float kCurveThickness = 4.5f;
constexpr float kSelectedCurveThickness = 6.0f;
constexpr float kDimmedCurveThickness = 3.5f;
constexpr float kStaleCurveThickness = 3.5f;
constexpr float kCurveHalo = 4.0f;
constexpr ImU32 kCurveHaloColor = IM_COL32(5, 5, 8, 150);

constexpr const char* kMeshVs = R"(
#version 330
layout(location=0) in vec3 a_pos;
layout(location=1) in vec3 a_normal;
uniform mat4 u_mvp;
uniform mat4 u_view;
out vec3 v_normal;
void main() {
  v_normal = mat3(u_view) * a_normal;
  gl_Position = u_mvp * vec4(a_pos, 1.0);
}
)";

constexpr const char* kMeshFs = R"(
#version 330
in vec3 v_normal;
uniform vec4 u_color;
out vec4 o_color;
void main() {
  vec3 n = normalize(v_normal);
  vec3 l = normalize(vec3(0.3, 0.35, 0.9));
  float diff = max(dot(n, l), 0.0);
  float k = 0.35 + 0.65 * diff;
  o_color = vec4(u_color.rgb * k, u_color.a);
}
)";

constexpr const char* kFlatVs = R"(
#version 330
layout(location=0) in vec3 a_pos;
uniform mat4 u_mvp;
void main() {
  gl_Position = u_mvp * vec4(a_pos, 1.0);
}
)";

constexpr const char* kFlatFs = R"(
#version 330
uniform vec4 u_color;
out vec4 o_color;
void main() {
  o_color = u_color;
}
)";

GLuint CompileShader(GLenum type, const char* src) {
  const GLuint shader = gl_create_shader(type);
  const GLchar* srcs[1] = {src};
  gl_shader_source(shader, 1, srcs, nullptr);
  gl_compile_shader(shader);
  GLint ok = 0;
  gl_get_shader_iv(shader, GL_COMPILE_STATUS, &ok);
  if (!ok) {
    char log[1024];
    gl_get_shader_info_log(shader, sizeof(log), nullptr, log);
    std::fprintf(stderr, "shader error: %s\n", log);
  }
  return shader;
}

GLuint LinkProgram(const char* vs, const char* fs) {
  const GLuint v = CompileShader(GL_VERTEX_SHADER, vs);
  const GLuint f = CompileShader(GL_FRAGMENT_SHADER, fs);
  const GLuint p = gl_create_program();
  gl_attach_shader(p, v);
  gl_attach_shader(p, f);
  gl_link_program(p);
  gl_delete_shader(v);
  gl_delete_shader(f);
  GLint ok = 0;
  gl_get_program_iv(p, GL_LINK_STATUS, &ok);
  if (!ok) {
    char log[1024];
    gl_get_program_info_log(p, sizeof(log), nullptr, log);
    std::fprintf(stderr, "program error: %s\n", log);
  }
  return p;
}

Mesh BuildGrid() {
  Mesh mesh;
  auto line = [&](float x0, float y0, float z0, float x1, float y1, float z1) {
    mesh.vertices.push_back(x0);
    mesh.vertices.push_back(y0);
    mesh.vertices.push_back(z0);
    mesh.vertices.push_back(x1);
    mesh.vertices.push_back(y1);
    mesh.vertices.push_back(z1);
  };
  const int steps = static_cast<int>(kGridExtent / kGridStep);
  for (int i = -steps; i <= steps; ++i) {
    const float t = static_cast<float>(i) * kGridStep;
    line(t, -kGridExtent, 0.0f, t, kGridExtent, 0.0f);
    line(-kGridExtent, t, 0.0f, kGridExtent, t, 0.0f);
  }
  return mesh;
}

void UploadLines(const Mesh& mesh, LineSet& out, GLenum mode) {
  std::vector<Vec3f> pts;
  pts.reserve(mesh.vertices.size() / 3);
  for (size_t i = 0; i + 2 < mesh.vertices.size(); i += 3) {
    pts.push_back({mesh.vertices[i], mesh.vertices[i + 1], mesh.vertices[i + 2]});
  }
  out.Upload(pts, mode);
}

bool ProjectToScreen(const Transform& t, float x, float y, float z, ImVec2& out) {
  const float cw = t.mvp[3] * x + t.mvp[7] * y + t.mvp[11] * z + t.mvp[15];
  if (cw <= 1e-4f) return false;
  const float cx = t.mvp[0] * x + t.mvp[4] * y + t.mvp[8] * z + t.mvp[12];
  const float cy = t.mvp[1] * x + t.mvp[5] * y + t.mvp[9] * z + t.mvp[13];
  const ImVec2 disp = ImGui::GetIO().DisplaySize;
  out.x = (cx / cw + 1.0f) * 0.5f * disp.x;
  out.y = (1.0f - cy / cw) * 0.5f * disp.y;
  return true;
}

void DrawCurveOverlay(const Transform& t, const std::vector<Vec3f>& poly, bool closed,
                      const float color[3], float thickness) {
  if (poly.size() < 2) return;
  // Closed polylines carry a duplicated endpoint; drop it or ImDrawFlags_Closed
  // would draw a zero-length seam.
  std::vector<Vec3f> pts = poly;
  bool loop = closed;
  if (loop && pts.size() > 2) {
    const Vec3f& a = pts.front();
    const Vec3f& b = pts.back();
    const float dx = std::abs(a.x - b.x);
    const float dy = std::abs(a.y - b.y);
    const float dz = std::abs(a.z - b.z);
    if (std::max({dx, dy, dz}) < 1e-4f)
      pts.pop_back();
    else
      loop = false;
  }
  ImDrawList* dl = ImGui::GetBackgroundDrawList();
  const ImU32 core =
      ImGui::ColorConvertFloat4ToU32(ImVec4(color[0], color[1], color[2], 1.0f));
  const ImDrawFlags loop_flag = loop ? ImDrawFlags_Closed : ImDrawFlags_None;
  std::vector<ImVec2> run;
  run.reserve(pts.size());
  auto flush = [&] {
    if (run.size() >= 2) {
      const ImDrawFlags flag =
          (loop && run.size() == pts.size()) ? loop_flag : ImDrawFlags_None;
      // Dark halo polyline under the core stroke keeps the curve
      // readable over both light and dark fills.
      dl->AddPolyline(run.data(), static_cast<int>(run.size()), kCurveHaloColor, flag,
                      thickness + kCurveHalo);
      dl->AddPolyline(run.data(), static_cast<int>(run.size()), core, flag, thickness);
    }
    run.clear();
  };
  for (const Vec3f& p : pts) {
    ImVec2 s;
    // A failed projection (point behind the camera) flushes the current
    // run instead of connecting across the screen.
    if (ProjectToScreen(t, p.x, p.y, p.z, s))
      run.push_back(s);
    else
      flush();
  }
  flush();
}

void DrawSingularPointsOverlay(
    const Transform& t, const std::vector<levins_lib::Vec3>& points) {
  ImDrawList* dl = ImGui::GetBackgroundDrawList();
  for (const auto& p : points) {
    ImVec2 s;
    if (!ProjectToScreen(t, static_cast<float>(p[0]), static_cast<float>(p[1]),
                         static_cast<float>(p[2]), s))
      continue;
    dl->AddCircleFilled(s, 6.5f, kCurveHaloColor);
    dl->AddCircleFilled(s, 4.5f, IM_COL32(255, 255, 255, 255));
  }
}

}  // namespace

void GlMesh::Upload(const Mesh& mesh) {
  if (vao == 0) {
    gl_gen_vertex_arrays(1, &vao);
    gl_gen_buffers(1, &vbo);
    gl_gen_buffers(1, &ibo);
  }
  gl_bind_vertex_array(vao);
  gl_bind_buffer(GL_ARRAY_BUFFER, vbo);
  gl_buffer_data(GL_ARRAY_BUFFER,
                 static_cast<GLsizeiptr>(mesh.vertices.size() * sizeof(float)),
                 mesh.vertices.data(), GL_DYNAMIC_DRAW);
  gl_bind_buffer(GL_ELEMENT_ARRAY_BUFFER, ibo);
  gl_buffer_data(GL_ELEMENT_ARRAY_BUFFER,
                 static_cast<GLsizeiptr>(mesh.indices.size() * sizeof(unsigned int)),
                 mesh.indices.data(), GL_DYNAMIC_DRAW);
  gl_enable_vertex_attrib_array(0);
  gl_enable_vertex_attrib_array(1);
  gl_vertex_attrib_pointer(0, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(float), nullptr);
  gl_vertex_attrib_pointer(1, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(float),
                           reinterpret_cast<const void*>(3 * sizeof(float)));
  index_count = static_cast<GLsizei>(mesh.indices.size());
  gl_bind_vertex_array(0);
}

void GlMesh::Draw() const {
  if (index_count == 0) return;
  gl_bind_vertex_array(vao);
  gl_bind_buffer(GL_ELEMENT_ARRAY_BUFFER, ibo);
  gl_draw_elements(GL_TRIANGLES, index_count, GL_UNSIGNED_INT, nullptr);
  gl_bind_vertex_array(0);
}

void GlMesh::Destroy() {
  if (vao != 0) {
    gl_delete_vertex_arrays(1, &vao);
    const GLuint bufs[2] = {vbo, ibo};
    gl_delete_buffers(2, bufs);
    *this = GlMesh{};
  }
}

void LineSet::Upload(const std::vector<Vec3f>& pts, GLenum draw_mode) {
  if (vao == 0) {
    gl_gen_vertex_arrays(1, &vao);
    gl_gen_buffers(1, &vbo);
  }
  gl_bind_vertex_array(vao);
  gl_bind_buffer(GL_ARRAY_BUFFER, vbo);
  gl_buffer_data(GL_ARRAY_BUFFER,
                 static_cast<GLsizeiptr>(pts.size() * sizeof(Vec3f)), pts.data(),
                 GL_DYNAMIC_DRAW);
  gl_enable_vertex_attrib_array(0);
  gl_vertex_attrib_pointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(Vec3f), nullptr);
  count = static_cast<GLsizei>(pts.size());
  mode = draw_mode;
  gl_bind_vertex_array(0);
}

void LineSet::Draw() const {
  if (count == 0) return;
  gl_bind_vertex_array(vao);
  gl_draw_arrays(mode, 0, count);
  gl_bind_vertex_array(0);
}

void LineSet::Destroy() {
  if (vao != 0) {
    gl_delete_vertex_arrays(1, &vao);
    gl_delete_buffers(1, &vbo);
    *this = LineSet{};
  }
}

bool Renderer::Init() {
  if (!InitGl()) return false;
  mesh_program_.program = LinkProgram(kMeshVs, kMeshFs);
  mesh_program_.mvp = gl_get_uniform_location(mesh_program_.program, "u_mvp");
  mesh_program_.view = gl_get_uniform_location(mesh_program_.program, "u_view");
  mesh_program_.color = gl_get_uniform_location(mesh_program_.program, "u_color");
  flat_program_.program = LinkProgram(kFlatVs, kFlatFs);
  flat_program_.mvp = gl_get_uniform_location(flat_program_.program, "u_mvp");
  flat_program_.color = gl_get_uniform_location(flat_program_.program, "u_color");
  Mesh grid = BuildGrid();
  UploadLines(grid, grid_, GL_LINES);
  return true;
}

void Renderer::Shutdown() {
  mesh1_.Destroy();
  mesh2_.Destroy();
  grid_.Destroy();
  scratch_.Destroy();
  scratch_y_.Destroy();
  scratch_z_.Destroy();
  if (mesh_program_.program != 0) gl_delete_program(mesh_program_.program);
  if (flat_program_.program != 0) gl_delete_program(flat_program_.program);
}

void Renderer::DrawMesh(const GlMesh& mesh, const Transform& t, const float color[3]) {
  if (mesh.index_count == 0) return;
  gl_use_program(mesh_program_.program);
  gl_uniform_matrix4fv(mesh_program_.mvp, 1, GL_FALSE, t.mvp);
  gl_uniform_matrix4fv(mesh_program_.view, 1, GL_FALSE, t.view);
  gl_uniform4f(mesh_program_.color, color[0], color[1], color[2], kDepthAlpha);
  mesh.Draw();
}

void Renderer::DrawLines(const LineSet& lines, const Transform& t, const float color[3],
                         float alpha) {
  if (lines.count == 0) return;
  gl_use_program(flat_program_.program);
  gl_uniform_matrix4fv(flat_program_.mvp, 1, GL_FALSE, t.mvp);
  gl_uniform4f(flat_program_.color, color[0], color[1], color[2], alpha);
  lines.Draw();
}

void Renderer::Draw(const AppState& app, int width, int height, const Camera& cam) {
  gl_viewport(0, 0, width, height);
  gl_clear_color(0.10f, 0.11f, 0.13f, 1.0f);
  gl_clear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
  gl_enable(GL_DEPTH_TEST);
  gl_depth_func(GL_LESS);
  gl_enable(GL_BLEND);
  gl_blend_func(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);

  const Transform t = BuildTransform(cam, width, height);
  if (app.show_grid) {
    gl_line_width(1.0f);
    const float gray[3] = {0.28f, 0.30f, 0.33f};
    DrawLines(grid_, t, gray);
  }
  if (app.cleared) {
    gl_disable(GL_BLEND);
    gl_use_program(0);
    return;
  }

  const bool sel1 = (app.selected == 1);
  const bool sel2 = (app.selected == 2);
  float c1[3] = {app.s1.color[0], app.s1.color[1], app.s1.color[2]};
  float c2[3] = {app.s2.color[0], app.s2.color[1], app.s2.color[2]};
  if (sel1) {
    for (int k = 0; k < 3; ++k) c1[k] = std::min(1.0f, c1[k] * 1.4f + 0.15f);
  }
  if (sel2) {
    for (int k = 0; k < 3; ++k) c2[k] = std::min(1.0f, c2[k] * 1.4f + 0.15f);
  }
  mesh1_.Upload(BuildSurfaceMesh(MakeSurface(app.s1), MakeDomain(app.s1)));
  mesh2_.Upload(BuildSurfaceMesh(MakeSurface(app.s2), MakeDomain(app.s2)));
  if (app.show_surfaces) {
    // Alpha-blended surfaces with depth writes off: depth still tests
    // against the grid, but curves drawn later stay visible through the
    // surface.
    gl_depth_mask(GL_FALSE);
    DrawMesh(mesh1_, t, c1);
    DrawMesh(mesh2_, t, c2);
    gl_depth_mask(GL_TRUE);
  }

  if (app.stale) {
    const float gray[3] = {0.45f, 0.45f, 0.48f};
    for (const auto& tc : app.result.curves) {
      const auto poly = BuildCurvePolyline(tc);
      DrawCurveOverlay(t, poly, tc.IsClosed(), gray, kStaleCurveThickness);
    }
    gl_disable(GL_BLEND);
    gl_use_program(0);
    return;
  }

  int curve_index = 0;
  for (const auto& tc : app.result.curves) {
    const auto poly = BuildCurvePolyline(tc);
    float color[3];
    CurveColor(curve_index, color);
    float thickness = kCurveThickness;
    if (app.selected_curve == curve_index) {
      for (int k = 0; k < 3; ++k) color[k] = std::min(1.0f, color[k] * 0.5f + 0.5f);
      thickness = kSelectedCurveThickness;
    }
    else if (app.selected_curve >= 0) {
      for (int k = 0; k < 3; ++k) color[k] *= 0.35f;
      thickness = kDimmedCurveThickness;
    }
    DrawCurveOverlay(t, poly, tc.IsClosed(), color, thickness);
    ++curve_index;
  }

  DrawSingularPointsOverlay(t, app.result.singular_points);

  if (app.selected != 0) {
    const SurfaceConfig& s = (app.selected == 2) ? app.s2 : app.s1;
    const float o[3] = {static_cast<float>(s.origin[0]), static_cast<float>(s.origin[1]),
                        static_cast<float>(s.origin[2])};
    const float len = 0.9f;
    const float ax[3] = {static_cast<float>(s.axis_x[0]), static_cast<float>(s.axis_x[1]),
                         static_cast<float>(s.axis_x[2])};
    const float ay[3] = {static_cast<float>(s.axis_y[0]), static_cast<float>(s.axis_y[1]),
                         static_cast<float>(s.axis_y[2])};
    const float az[3] = {static_cast<float>(s.axis_z[0]), static_cast<float>(s.axis_z[1]),
                         static_cast<float>(s.axis_z[2])};
    std::vector<Vec3f> lx{Vec3f{o[0], o[1], o[2]},
                          Vec3f{o[0] + ax[0] * len, o[1] + ax[1] * len,
                                o[2] + ax[2] * len}};
    std::vector<Vec3f> ly{Vec3f{o[0], o[1], o[2]},
                          Vec3f{o[0] + ay[0] * len, o[1] + ay[1] * len,
                                o[2] + ay[2] * len}};
    std::vector<Vec3f> lz{Vec3f{o[0], o[1], o[2]},
                          Vec3f{o[0] + az[0] * len, o[1] + az[1] * len,
                                o[2] + az[2] * len}};
    const float red[3] = {1.0f, 0.25f, 0.25f};
    const float green[3] = {0.35f, 1.0f, 0.35f};
    const float blue[3] = {0.40f, 0.55f, 1.0f};
    gl_line_width(2.0f);
    constexpr float kTriadAlpha = 0.35f;
    scratch_.Upload(lx, GL_LINES);
    DrawLines(scratch_, t, red, kTriadAlpha);
    scratch_y_.Upload(ly, GL_LINES);
    DrawLines(scratch_y_, t, green, kTriadAlpha);
    scratch_z_.Upload(lz, GL_LINES);
    DrawLines(scratch_z_, t, blue, kTriadAlpha);
  }
  gl_disable(GL_BLEND);
  gl_use_program(0);
}

}  // namespace demo
