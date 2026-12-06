// ImGui panels: object windows with gizmo editing, the bottom strip
// (presets, scene I/O, status, curve list, solver settings) and labels.
#include "Panels.h"

#include "imgui.h"
#include "ImGuizmo.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>

namespace demo {
namespace {

constexpr double kTwoPi = 6.283185307179586476925286766559;
constexpr double kHalfPi = 1.57079632679489661923132169163975;
constexpr float kPanelWidth = 340.0f;
constexpr float kStripHeight = 190.0f;
float g_strip_width = 0.0f;
float g_strip_height_max = 0.0f;

void StripSizeCallback(ImGuiSizeCallbackData* data) {
  data->DesiredSize.x = g_strip_width;
  data->DesiredSize.y = std::clamp(data->DesiredSize.y, 120.0f, g_strip_height_max);
}

SurfaceConfig& SelectedSurface(AppState& app) {
  return (app.selected == 2) ? app.s2 : app.s1;
}

void MarkEdit(AppState& app, int object_index) {
  app.stale = true;
  app.cleared = false;
  if (object_index > 0) app.selected = object_index;
}

bool ToleranceExpSlider(const char* label, double* value, float exp_min,
                        float exp_max) {
  // Tolerances are edited as powers of ten: the slider drives the
  // decade exponent only.
  float exp = (*value > 0.0) ? static_cast<float>(std::log10(*value)) : exp_min;
  exp = std::clamp(exp, exp_min, exp_max);
  const bool changed =
      ImGui::SliderFloat(label, &exp, exp_min, exp_max, "10^%.0f");
  ImGui::SameLine();
  ImGui::Text("= %.1e", std::pow(10.0, static_cast<double>(exp)));
  if (changed) *value = std::pow(10.0, static_cast<double>(exp));
  return changed;
}

void GizmoManipulate(AppState& app, const Transform& t) {
  if (app.cleared || app.selected == 0) return;
  SurfaceConfig& s = SelectedSurface(app);
  // Row-major 4x4: the local frame axes are the upper-left 3x3 columns.
  // Translate and rotate ops both write into this one matrix.
  float matrix[16];
  std::memset(matrix, 0, sizeof(matrix));
  matrix[0] = static_cast<float>(s.axis_x[0]);
  matrix[1] = static_cast<float>(s.axis_x[1]);
  matrix[2] = static_cast<float>(s.axis_x[2]);
  matrix[4] = static_cast<float>(s.axis_y[0]);
  matrix[5] = static_cast<float>(s.axis_y[1]);
  matrix[6] = static_cast<float>(s.axis_y[2]);
  matrix[8] = static_cast<float>(s.axis_z[0]);
  matrix[9] = static_cast<float>(s.axis_z[1]);
  matrix[10] = static_cast<float>(s.axis_z[2]);
  matrix[12] = static_cast<float>(s.origin[0]);
  matrix[13] = static_cast<float>(s.origin[1]);
  matrix[14] = static_cast<float>(s.origin[2]);
  matrix[15] = 1.0f;
  ImGuiIO& io = ImGui::GetIO();
  ImGuizmo::SetRect(0.0f, 0.0f, io.DisplaySize.x, io.DisplaySize.y);
  ImGuizmo::Manipulate(t.view, t.proj, ImGuizmo::TRANSLATE, ImGuizmo::LOCAL, matrix);
  ImGuizmo::Manipulate(t.view, t.proj, ImGuizmo::ROTATE, ImGuizmo::LOCAL, matrix);
  if (!ImGuizmo::IsUsing()) return;
  s.origin[0] = static_cast<double>(matrix[12]);
  s.origin[1] = static_cast<double>(matrix[13]);
  s.origin[2] = static_cast<double>(matrix[14]);
  s.axis_x[0] = static_cast<double>(matrix[0]);
  s.axis_x[1] = static_cast<double>(matrix[1]);
  s.axis_x[2] = static_cast<double>(matrix[2]);
  s.axis_y[0] = static_cast<double>(matrix[4]);
  s.axis_y[1] = static_cast<double>(matrix[5]);
  s.axis_y[2] = static_cast<double>(matrix[6]);
  s.axis_z[0] = static_cast<double>(matrix[8]);
  s.axis_z[1] = static_cast<double>(matrix[9]);
  s.axis_z[2] = static_cast<double>(matrix[10]);
  UpdateAnglesFromFrame(s);
  MarkEdit(app, 0);
}

void UvRanges(const levins_lib::SurfaceType type, double ranges[4]) {
  const bool periodic = (type != levins_lib::SurfaceType::Plane);
  ranges[0] = periodic ? 0.0 : -25.0;
  ranges[1] = periodic ? kTwoPi : 25.0;
  ranges[2] = (type == levins_lib::SurfaceType::Sphere) ? -kHalfPi : -25.0;
  ranges[3] = (type == levins_lib::SurfaceType::Sphere) ? kHalfPi : 25.0;
}

void ObjectPanelBody(AppState& app, int index) {
  SurfaceConfig& s = (index == 1) ? app.s1 : app.s2;
  ImGui::PushID(index);
  if (app.selected == index) {
    ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.20f, 0.55f, 0.25f, 1.0f));
    ImGui::Button("Selected (gizmo here)", ImVec2(-1, 0));
    ImGui::PopStyleColor();
  }
  else if (ImGui::Button("Select this object", ImVec2(-1, 0))) {
    MarkEdit(app, index);
  }

  int type = static_cast<int>(s.type);
  float keep_color[3] = {s.color[0], s.color[1], s.color[2]};
  if (ImGui::Combo("Type", &type, "Plane\0Sphere\0Cylinder\0Cone\0")) {
    s = DefaultSurface(static_cast<levins_lib::SurfaceType>(type));
    s.color[0] = keep_color[0];
    s.color[1] = keep_color[1];
    s.color[2] = keep_color[2];
    MarkEdit(app, index);
  }
  ImGui::Separator();
  ImGui::TextUnformatted("Position");
  float fx = static_cast<float>(s.origin[0]);
  float fy = static_cast<float>(s.origin[1]);
  float fz = static_cast<float>(s.origin[2]);
  bool changed = false;
  changed |= ImGui::SliderFloat("X##pos", &fx, -25.0f, 25.0f, "%.2f");
  changed |= ImGui::SliderFloat("Y##pos", &fy, -25.0f, 25.0f, "%.2f");
  changed |= ImGui::SliderFloat("Z##pos", &fz, -25.0f, 25.0f, "%.2f");
  if (changed) {
    s.origin[0] = fx;
    s.origin[1] = fy;
    s.origin[2] = fz;
    MarkEdit(app, index);
  }
  ImGui::Separator();
  ImGui::TextUnformatted("Orientation");
  float yaw = static_cast<float>(s.yaw_deg);
  float pitch = static_cast<float>(s.pitch_deg);
  bool angles_changed = ImGui::SliderFloat("Yaw", &yaw, -180.0f, 180.0f, "%.1f deg");
  angles_changed |= ImGui::SliderFloat("Pitch", &pitch, -89.9f, 89.9f, "%.1f deg");
  if (angles_changed) {
    SetFrameFromAngles(s, static_cast<double>(yaw), static_cast<double>(pitch));
    MarkEdit(app, index);
  }
  if (s.type == levins_lib::SurfaceType::Sphere ||
      s.type == levins_lib::SurfaceType::Cylinder) {
    float radius = static_cast<float>(s.radius);
    if (ImGui::SliderFloat("Radius", &radius, 0.1f, 10.0f, "%.2f")) {
      s.radius = static_cast<double>(radius);
      MarkEdit(app, index);
    }
  }
  if (s.type == levins_lib::SurfaceType::Cone) {
    float half = static_cast<float>(s.cone_half_angle_deg);
    if (ImGui::SliderFloat("Half angle", &half, 1.0f, 89.0f, "%.1f deg")) {
      s.cone_half_angle_deg = static_cast<double>(half);
      MarkEdit(app, index);
    }
  }
  ImGui::Separator();
  if (ImGui::ColorEdit3("Color", s.color)) MarkEdit(app, index);
  ImGui::Separator();
  ImGui::TextUnformatted("UV domain");
  double ranges[4];
  UvRanges(s.type, ranges);
  if (ImGui::Button("Full domain", ImVec2(-1, 0))) {
    s.uv[0] = ranges[0];
    s.uv[1] = ranges[1];
    s.uv[2] = ranges[2];
    s.uv[3] = ranges[3];
    s.u_periodic = (s.type != levins_lib::SurfaceType::Plane);
    MarkEdit(app, index);
  }
  const float u_min = static_cast<float>(ranges[0]);
  const float u_max = static_cast<float>(ranges[1]);
  const float v_min = static_cast<float>(ranges[2]);
  const float v_max = static_cast<float>(ranges[3]);
  float u0 = static_cast<float>(s.uv[0]);
  float u1 = static_cast<float>(s.uv[1]);
  float v0 = static_cast<float>(s.uv[2]);
  float v1 = static_cast<float>(s.uv[3]);
  const char* ufmt = (s.type == levins_lib::SurfaceType::Plane) ? "%.2f" : "%.3f rad";
  const char* vfmt = (s.type == levins_lib::SurfaceType::Sphere) ? "%.3f rad" : "%.2f";
  bool uv_changed = ImGui::SliderFloat("u min", &u0, u_min, u_max, ufmt);
  uv_changed |= ImGui::SliderFloat("u max", &u1, u_min, u_max, ufmt);
  uv_changed |= ImGui::SliderFloat("v min", &v0, v_min, v_max, vfmt);
  uv_changed |= ImGui::SliderFloat("v max", &v1, v_min, v_max, vfmt);
  uv_changed |= ImGui::Checkbox("U periodic", &s.u_periodic);
  if (uv_changed) {
    s.uv[0] = std::min(static_cast<double>(u0), static_cast<double>(u1));
    s.uv[1] = std::max(static_cast<double>(u0), static_cast<double>(u1));
    s.uv[2] = std::min(static_cast<double>(v0), static_cast<double>(v1));
    s.uv[3] = std::max(static_cast<double>(v0), static_cast<double>(v1));
    constexpr double kMinSpan = 1e-3;
    const double u_lo = ranges[0];
    const double u_hi = ranges[1];
    if (s.uv[1] - s.uv[0] < kMinSpan) {
      if (s.uv[0] - u_lo >= kMinSpan)
        s.uv[0] = s.uv[1] - kMinSpan;
      else
        s.uv[1] = std::min(u_hi, s.uv[0] + kMinSpan);
      if (s.uv[1] - s.uv[0] < kMinSpan) {
        s.uv[0] = u_lo;
        s.uv[1] = u_hi;
      }
    }
    const double v_lo = ranges[2];
    const double v_hi = ranges[3];
    if (s.uv[3] - s.uv[2] < kMinSpan) {
      if (s.uv[2] - v_lo >= kMinSpan)
        s.uv[2] = s.uv[3] - kMinSpan;
      else
        s.uv[3] = std::min(v_hi, s.uv[2] + kMinSpan);
      if (s.uv[3] - s.uv[2] < kMinSpan) {
        s.uv[2] = v_lo;
        s.uv[3] = v_hi;
      }
    }
    MarkEdit(app, index);
  }
  ImGui::PopID();
}

void PresetRow(AppState& app) {
  const char* names[] = {"Plane+Sphere", "Cone tangent", "Osculating", "Two planes",
                         "2 cylinders"};
  for (int i = 0; i < 5; ++i) {
    if (ImGui::Button(names[i], ImVec2(0, 0))) {
      ApplyPreset(app, i);
      app.scene_message.clear();
    }
    ImGui::SameLine();
  }
  ImGui::NewLine();
}

std::filesystem::path FallbackDir() {
  if (const char* home = std::getenv("HOME")) return std::filesystem::path(home);
  if (const char* up = std::getenv("USERPROFILE")) return std::filesystem::path(up);
  return std::filesystem::temp_directory_path();
}

bool SaveSceneFile(const levins_lib::IntersectionInput& input,
                   const levins_lib::SolverConfig& cfg,
                   const levins_lib::IntersectionOutput& result,
                   bool with_result,
                   const std::string& path) {
  return with_result
      ? SerializeSessionToFile(input, cfg, result, path)
      : SerializeInputToFile(input, cfg, path);
}

void SceneRow(AppState& app) {
  ImGui::SetNextItemWidth(200.0f);
  ImGui::InputText("##path", app.scene_path, sizeof(app.scene_path));
  ImGui::SameLine();
  if (ImGui::Button("Save")) {
    std::error_code ec;
    const bool with_result = !app.stale;
    auto target = std::filesystem::absolute(app.scene_path, ec);
    const auto input = MakeInput(app);
    bool ok = false;
    if (!ec) {
      std::filesystem::create_directories(target.parent_path(), ec);
      ok = SaveSceneFile(input, app.solver, app.result, with_result,
                         target.string());
    }
    if (!ok) {
      auto fb = FallbackDir() / target.filename();
      ok = SaveSceneFile(input, app.solver, app.result, with_result,
                         fb.string());
      if (ok) {
        target = fb;
        std::snprintf(app.scene_path, sizeof(app.scene_path), "%s",
                      fb.string().c_str());
      }
    }
    if (ok) app.scene_message = "Saved to " + target.string() +
                                (with_result ? " (scene + solution)"
                                             : " (scene)");
    else app.scene_message = "Save failed: " + target.string();
  }
  ImGui::SameLine();
  if (ImGui::Button("Load")) {
    levins_lib::IntersectionInput input;
    levins_lib::SolverConfig cfg;
    if (DeserializeInputFromFile(app.scene_path, input, cfg)) {
      const float c1[3] = {app.s1.color[0], app.s1.color[1], app.s1.color[2]};
      const float c2[3] = {app.s2.color[0], app.s2.color[1], app.s2.color[2]};
      app.s1 = ConfigFromSurface(input.surface1, input.uv1, c1);
      app.s2 = ConfigFromSurface(input.surface2, input.uv2, c2);
      app.solver = cfg;
      app.stale = true;
      app.cleared = false;
      app.scene_message = "Loaded from " +
          std::filesystem::absolute(app.scene_path).string();
    }
    else {
      app.scene_message = "Load failed";
    }
  }
  ImGui::SameLine();
  if (ImGui::Button("Reset")) {
    ApplyPreset(app, 0);
    app.scene_message.clear();
  }
  ImGui::SameLine();
  if (ImGui::Button("Clear scene")) ClearScene(app);
  ImGui::SameLine();
  if (!app.scene_message.empty()) ImGui::TextUnformatted(app.scene_message.c_str());
}

void StatusRow(AppState& app) {
  if (app.stale) {
    ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.20f, 0.55f, 0.25f, 1.0f));
    ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.25f, 0.65f, 0.30f, 1.0f));
    ImGui::PushStyleColor(ImGuiCol_ButtonActive, ImVec4(0.15f, 0.45f, 0.20f, 1.0f));
  }
  if (ImGui::Button("INTERSECT", ImVec2(150.0f, 0.0f))) Recompute(app);
  if (app.stale) ImGui::PopStyleColor(3);
  ImGui::SameLine();
  if (app.stale) {
    ImGui::TextColored(ImVec4(1.0f, 0.85f, 0.3f, 1.0f),
                       "Parameters changed - press INTERSECT (Enter)");
    return;
  }
  const char* status = app.cleared ? "Scene cleared" : app.status_text.c_str();
  if (!app.cleared && app.status_text == "Surfaces coincide") {
    ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.3f, 1.0f),
                       "Status: %s - move one object", status);
  }
  else {
    ImGui::Text("Status: %s | Curves: %d | Singular points: %d", status,
                app.cleared ? 0 : static_cast<int>(app.result.curves.size()),
                app.cleared ? 0 : static_cast<int>(app.result.singular_points.size()));
    ImGui::Text("Compute time: %.2f ms | Achieved error: %.3g | Char length: %.3g",
                app.compute_ms, app.result.achieved_error,
                app.result.characteristic_length);
  }
}

void CurveList(AppState& app) {
  if (app.cleared || app.stale || app.result.curves.empty()) {
    app.selected_curve = -1;
    return;
  }
  if (app.selected_curve >= static_cast<int>(app.result.curves.size()))
    app.selected_curve = -1;
  const float frame_pad = ImGui::GetStyle().FramePadding.x;
  int index = 0;
  for (const auto& tc : app.result.curves) {
    const char* kind = "sampled";
    if (std::holds_alternative<levins_lib::LineData>(tc.geometry)) kind = "line";
    else if (std::holds_alternative<levins_lib::CircleData>(tc.geometry)) kind = "circle";
    else if (std::holds_alternative<levins_lib::EllipseData>(tc.geometry)) kind = "ellipse";
    else if (std::holds_alternative<levins_lib::ParabolaData>(tc.geometry)) kind = "parabola";
    else if (std::holds_alternative<levins_lib::HyperbolaData>(tc.geometry)) kind = "hyperbola";
    char label[64];
    std::snprintf(label, sizeof(label), "[%d] %s%s", index, kind,
                  tc.IsClosed() ? ", closed" : "");
    float color[3];
    CurveColor(index, color);
    ImGui::PushStyleColor(ImGuiCol_Text,
                          ImVec4(color[0], color[1], color[2], 1.0f));
    bool sel = (app.selected_curve == index);
    const float width = ImGui::CalcTextSize(label).x + frame_pad * 2.0f;
    if (ImGui::Selectable(label, &sel, ImGuiSelectableFlags_None, ImVec2(width, 0.0f)))
      app.selected_curve = sel ? index : -1;
    ImGui::PopStyleColor();
    ImGui::SameLine();
    ++index;
  }
  ImGui::NewLine();
  if (app.selected_curve >= 0 &&
      app.selected_curve < static_cast<int>(app.result.curves.size())) {
    const auto& tc = app.result.curves[static_cast<size_t>(app.selected_curve)];
    const auto poly = BuildCurvePolyline(tc);
    double len = 0.0;
    for (size_t k = 1; k < poly.size(); ++k) {
      const float dx = poly[k].x - poly[k - 1].x;
      const float dy = poly[k].y - poly[k - 1].y;
      const float dz = poly[k].z - poly[k - 1].z;
      len += std::sqrt(dx * dx + dy * dy + dz * dz);
    }
    ImGui::Text("Selected curve %d: length %.3f", app.selected_curve, len);
  }
}

void SolverSection(AppState& app) {
  if (!ImGui::CollapsingHeader("Solver settings")) return;
  bool changed = false;
  changed |= ToleranceExpSlider("Absolute tol", &app.solver.absolute_tolerance,
                                -12.0f, -4.0f);
  changed |= ToleranceExpSlider("Relative tol", &app.solver.relative_tolerance,
                                -10.0f, -6.0f);
  changed |= ImGui::SliderInt("Min samples", &app.solver.sample_min_count, 8, 1024);
  if (app.solver.sample_max_count < app.solver.sample_min_count + 1)
    app.solver.sample_max_count = app.solver.sample_min_count + 1;
  changed |= ImGui::SliderInt("Max samples", &app.solver.sample_max_count, 64, 16384);
  if (app.solver.sample_min_count > app.solver.sample_max_count - 1)
    app.solver.sample_min_count = app.solver.sample_max_count - 1;
  changed |= ImGui::Checkbox("Trim by UV", &app.solver.trim_by_uv);
  changed |= ImGui::Checkbox("Recognize analytic", &app.solver.recognize_analytic);
  int precision = static_cast<int>(app.solver.precision_mode);
  if (ImGui::Combo("Precision", &precision,
                   "Auto\0Double\0LongDouble\0DoubleDouble\0")) {
    app.solver.precision_mode = static_cast<levins_lib::PrecisionMode>(precision);
    changed = true;
  }
  int mode = static_cast<int>(app.solver.tolerance_mode);
  if (ImGui::Combo("Tolerance mode", &mode, "Strict\0Relaxed\0")) {
    app.solver.tolerance_mode = static_cast<levins_lib::ToleranceMode>(mode);
    changed = true;
  }
  if (changed) MarkEdit(app, 0);
}

void ObjectWindow(AppState& app, int index, float x, float display_h) {
  SurfaceConfig& s = (index == 1) ? app.s1 : app.s2;
  float* size = (index == 1) ? app.panel1_size : app.panel2_size;
  if (size[1] <= 1.0f) size[1] = display_h - kStripHeight;
  const ImVec4 title_color(s.color[0] * 0.55f, s.color[1] * 0.55f, s.color[2] * 0.55f,
                           1.0f);
  ImGui::PushStyleColor(ImGuiCol_TitleBg, title_color);
  ImGui::PushStyleColor(ImGuiCol_TitleBgActive, title_color);
  char title[32];
  std::snprintf(title, sizeof(title), "Object %d%s", index,
                app.selected == index ? "  [gizmo]" : "");
  ImGui::SetNextWindowPos(ImVec2(x, 0.0f), ImGuiCond_Always);
  ImGui::SetNextWindowSize(ImVec2(size[0], size[1]), ImGuiCond_Appearing);
  ImGui::SetNextWindowSizeConstraints(ImVec2(240.0f, 200.0f),
                                      ImVec2(600.0f, display_h));
  ImGui::Begin(title, nullptr,
               ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoCollapse |
                   ImGuiWindowFlags_NoSavedSettings);
  const ImVec2 actual = ImGui::GetWindowSize();
  size[0] = actual.x;
  size[1] = actual.y;
  ObjectPanelBody(app, index);
  ImGui::End();
  ImGui::PopStyleColor(2);
}

void DrawObjectLabels(const AppState& app, const Transform& t, float width, float height) {
  if (app.cleared) return;
  // Manual MVP projection onto the foreground draw list; the w guard
  // culls labels behind the camera.
  ImDrawList* fg = ImGui::GetForegroundDrawList();
  const SurfaceConfig* configs[2] = {&app.s1, &app.s2};
  for (int k = 0; k < 2; ++k) {
    const SurfaceConfig& s = *configs[k];
    const double p[3] = {s.origin[0], s.origin[1], s.origin[2]};
    const float cw = t.mvp[3] * static_cast<float>(p[0]) +
                     t.mvp[7] * static_cast<float>(p[1]) +
                     t.mvp[11] * static_cast<float>(p[2]) + t.mvp[15];
    if (cw <= 1e-6f) continue;
    const float cx = t.mvp[0] * static_cast<float>(p[0]) +
                     t.mvp[4] * static_cast<float>(p[1]) +
                     t.mvp[8] * static_cast<float>(p[2]) + t.mvp[12];
    const float cy = t.mvp[1] * static_cast<float>(p[0]) +
                     t.mvp[5] * static_cast<float>(p[1]) +
                     t.mvp[9] * static_cast<float>(p[2]) + t.mvp[13];
    const float ndc_x = cx / cw;
    const float ndc_y = cy / cw;
    const ImVec2 pos((ndc_x + 1.0f) * 0.5f * width + 12.0f,
                     (1.0f - ndc_y) * 0.5f * height - 10.0f);
    const ImVec4 col(s.color[0], s.color[1], s.color[2], 1.0f);
    char label[16];
    std::snprintf(label, sizeof(label), "Object %d", k + 1);
    fg->AddText(pos, ImGui::ColorConvertFloat4ToU32(col), label);
  }
}

}  // namespace

void SetupGizmoStyle() {
  ImGuizmo::Style& style = ImGuizmo::GetStyle();
  for (int i = 0; i < ImGuizmo::COLOR::COUNT; ++i) {
    style.Colors[i].w *= 0.55f;
  }
  style.TranslationLineThickness = 2.0f;
  style.RotationLineThickness = 1.6f;
  style.RotationOuterLineThickness = 2.4f;
}

void DrawUI(AppState& app, const Transform& t) {
  ImGuiIO& io = ImGui::GetIO();
  const float w = io.DisplaySize.x;
  const float h = io.DisplaySize.y;
  GizmoManipulate(app, t);

  ObjectWindow(app, 1, 0.0f, h);
  ObjectWindow(app, 2, w - app.panel2_size[0], h);

  if (app.strip_size[0] <= 1.0f) app.strip_size[0] = w;
  g_strip_width = w;
  g_strip_height_max = h - 150.0f;
  ImGui::SetNextWindowPos(ImVec2(0.0f, h - app.strip_size[1]), ImGuiCond_Always);
  ImGui::SetNextWindowSize(ImVec2(app.strip_size[0], app.strip_size[1]),
                           ImGuiCond_Appearing);
  ImGui::SetNextWindowSizeConstraints(ImVec2(w, 120.0f),
                                      ImVec2(w, h - 150.0f), StripSizeCallback);
  ImGui::Begin("Intersections", nullptr,
               ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoCollapse |
                   ImGuiWindowFlags_NoSavedSettings);
  const ImVec2 strip_actual = ImGui::GetWindowSize();
  app.strip_size[0] = strip_actual.x;
  app.strip_size[1] = strip_actual.y;
  PresetRow(app);
  SceneRow(app);
  StatusRow(app);
  CurveList(app);
  SolverSection(app);
  ImGui::End();

  DrawObjectLabels(app, t, w, h);
}

}  // namespace demo
