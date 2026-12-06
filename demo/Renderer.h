// OpenGL renderer: GL buffer wrappers, shader programs, per-frame draw.
#pragma once

#include "App.h"
#include "Curves.h"
#include "gl_loader.h"

#include <string>
#include <vector>

namespace demo {

struct GlMesh {
  GLuint vao = 0;
  GLuint vbo = 0;
  GLuint ibo = 0;
  GLsizei index_count = 0;

  void Upload(const Mesh& mesh);
  void Draw() const;
  void Destroy();
};

struct LineSet {
  GLuint vao = 0;
  GLuint vbo = 0;
  GLsizei count = 0;
  GLenum mode = GL_LINES;

  void Upload(const std::vector<Vec3f>& pts, GLenum draw_mode);
  void Draw() const;
  void Destroy();
};

class Renderer {
 public:
  bool Init();
  void Shutdown();
  void Draw(const AppState& app, int width, int height, const Camera& cam);

 private:
  struct MeshProgram {
    GLuint program = 0;
    GLint mvp = -1;
    GLint view = -1;
    GLint color = -1;
  };
  struct FlatProgram {
    GLuint program = 0;
    GLint mvp = -1;
    GLint color = -1;
  };

  void DrawMesh(const GlMesh& mesh, const Transform& t, const float color[3]);
  void DrawLines(const LineSet& lines, const Transform& t, const float color[3],
                 float alpha = 1.0f);

  MeshProgram mesh_program_;
  FlatProgram flat_program_;
  LineSet grid_;
  LineSet scratch_;
  LineSet scratch_y_;
  LineSet scratch_z_;
  GlMesh mesh1_;
  GlMesh mesh2_;
};

}  // namespace demo
