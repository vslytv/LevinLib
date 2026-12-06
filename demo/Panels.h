// ImGui UI: object panels, bottom strip, gizmo integration.
#pragma once

#include "App.h"
#include "Curves.h"

namespace demo {

void DrawUI(AppState& app, const Transform& t);
void SetupGizmoStyle();

}  // namespace demo
