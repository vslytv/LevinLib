// Demo entry point: GLFW window, ImGui/ImGuizmo setup, main loop,
// orbit-camera mouse input and click-to-pick ray casting.
#include "App.h"
#include "Panels.h"
#include "Renderer.h"

#include "imgui.h"
#include "ImGuizmo.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

namespace {

constexpr double kPi = 3.14159265358979323846;
double g_scroll_delta = 0.0;

void GlfwError(int code, const char* message) {
  std::fprintf(stderr, "glfw error %d: %s\n", code, message);
}

void FramebufferSize(GLFWwindow*, int, int) {}

void ScrollCallback(GLFWwindow*, double, double dy) {
  g_scroll_delta += dy;
}

void BuildMouseRay(const demo::Transform& t, const ImVec2& mouse, int width, int height,
                   double ray_origin[3], double ray_dir[3]) {
  // Unprojection without an inverse matrix: convert the cursor to NDC,
  // scale by tan(fov/2) into the view plane, then add camera basis vectors.
  const double ndc_x = 2.0 * mouse.x / width - 1.0;
  const double ndc_y = 1.0 - 2.0 * mouse.y / height;
  const double dx = ndc_x * t.fov_tan_half * t.aspect;
  const double dy = ndc_y * t.fov_tan_half;
  double d[3] = {t.right[0] * dx + t.up[0] * dy + t.fwd[0],
                 t.right[1] * dx + t.up[1] * dy + t.fwd[1],
                 t.right[2] * dx + t.up[2] * dy + t.fwd[2]};
  const double n = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
  for (int k = 0; k < 3; ++k) {
    ray_origin[k] = t.eye[k];
    ray_dir[k] = d[k] / n;
  }
}

void HandleSceneInput(const demo::Transform& t, demo::AppState& app, demo::Camera& cam) {
  static bool lmb_tracked = false;
  static bool lmb_moved = false;
  static ImVec2 press_pos(0.0f, 0.0f);
  ImGuiIO& io = ImGui::GetIO();
  const double scroll = g_scroll_delta;
  g_scroll_delta = 0.0;
  if (io.WantCaptureMouse) {
    lmb_tracked = false;
    lmb_moved = false;
    return;
  }
  if (ImGuizmo::IsOver()) {
    lmb_tracked = false;
    lmb_moved = false;
    return;
  }

  if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
    lmb_tracked = true;
    lmb_moved = false;
    press_pos = io.MousePos;
  }
  if (lmb_tracked && ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
    const float dx = io.MousePos.x - press_pos.x;
    const float dy = io.MousePos.y - press_pos.y;
    if (dx * dx + dy * dy > 25.0f) lmb_moved = true;  // 5 px squared drag threshold
    if (lmb_moved) {
      cam.yaw_deg += io.MouseDelta.x * 0.35f;
      cam.pitch_deg =
          std::clamp(cam.pitch_deg + io.MouseDelta.y * 0.35f, -89.0f, 89.0f);
    }
  }
  if (ImGui::IsMouseReleased(ImGuiMouseButton_Left) && lmb_tracked) {
    if (!lmb_moved && !app.cleared) {
      double ro[3];
      double rd[3];
      BuildMouseRay(t, io.MousePos, static_cast<int>(io.DisplaySize.x),
                    static_cast<int>(io.DisplaySize.y), ro, rd);
      const int hit = demo::RayPickSurface(app, ro, rd);
      if (hit != 0) app.selected = hit;
    }
    lmb_tracked = false;
    lmb_moved = false;
  }

  if (ImGui::IsMouseDragging(ImGuiMouseButton_Right)) {
    const double yaw = cam.yaw_deg * kPi / 180.0;
    const double pitch = cam.pitch_deg * kPi / 180.0;
    const double cp = std::cos(pitch);
    double fwd[3] = {-cp * std::cos(yaw), -cp * std::sin(yaw), -std::sin(pitch)};
    double right[3] = {-std::sin(yaw), std::cos(yaw), 0.0};
    double up[3] = {right[1] * fwd[2] - right[2] * fwd[1],
                    right[2] * fwd[0] - right[0] * fwd[2],
                    right[0] * fwd[1] - right[1] * fwd[0]};
    const double k = cam.distance * 0.002;
    for (int i = 0; i < 3; ++i) {
      cam.target[i] += static_cast<double>(-io.MouseDelta.x) * right[i] * k +
                       static_cast<double>(io.MouseDelta.y) * up[i] * k;
    }
  }
  if (scroll != 0.0) {
    const float factor = std::pow(0.85f, static_cast<float>(scroll));
    cam.distance = std::clamp(cam.distance * factor, 0.05f, 500.0f);
  }
  if (ImGui::IsKeyPressed(ImGuiKey_Enter) && !io.WantTextInput) {
    demo::Recompute(app);
  }
}

}  // namespace

int main() {
  glfwSetErrorCallback(GlfwError);
  if (!glfwInit()) return 1;
  glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
  glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
  glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
  glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
  glfwWindowHint(GLFW_SAMPLES, 4);
  GLFWwindow* window =
      glfwCreateWindow(1440, 900, "LevinLib Demo - Quadric Intersection", nullptr, nullptr);
  if (window == nullptr) {
    glfwTerminate();
    return 1;
  }
  glfwMakeContextCurrent(window);
  glfwSwapInterval(1);
  glfwSetFramebufferSizeCallback(window, FramebufferSize);
  glfwSetScrollCallback(window, ScrollCallback);

  IMGUI_CHECKVERSION();
  ImGui::CreateContext();
  ImGui::StyleColorsDark();
  ImGui::GetStyle().ScaleAllSizes(1.3f);
  ImGui::GetIO().FontGlobalScale = 1.35f;
  ImGuizmo::SetImGuiContext(ImGui::GetCurrentContext());
  ImGui_ImplGlfw_InitForOpenGL(window, true);
  ImGui_ImplOpenGL3_Init("#version 330");
  demo::SetupGizmoStyle();

  demo::Renderer renderer;
  if (!renderer.Init()) {
    std::fprintf(stderr, "renderer init failed\n");
    return 1;
  }

  demo::AppState app;
  demo::ApplyPreset(app, 0);
  const std::string default_path = demo::DefaultScenePath();
  std::snprintf(app.scene_path, sizeof(app.scene_path), "%s", default_path.c_str());
  demo::Camera cam;

  while (!glfwWindowShouldClose(window)) {
    glfwPollEvents();

    int fbw = 0;
    int fbh = 0;
    glfwGetFramebufferSize(window, &fbw, &fbh);
    const demo::Transform t = demo::BuildTransform(cam, fbw, fbh);

    ImGui_ImplOpenGL3_NewFrame();
    ImGui_ImplGlfw_NewFrame();
    ImGui::NewFrame();
    ImGuizmo::BeginFrame();
    demo::DrawUI(app, t);
    HandleSceneInput(t, app, cam);

    renderer.Draw(app, fbw, fbh, cam);

    ImGui::Render();
    ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
    glfwSwapBuffers(window);
  }

  renderer.Shutdown();
  ImGui_ImplOpenGL3_Shutdown();
  ImGui_ImplGlfw_Shutdown();
  ImGui::DestroyContext();
  glfwDestroyWindow(window);
  glfwTerminate();
  return 0;
}
