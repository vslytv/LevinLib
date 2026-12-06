// =============================================================================
// levins_lib demo - minimal OpenGL 3.3 core function loader
// Loaded via glfwGetProcAddress; constants are declared locally.
// =============================================================================
#pragma once

#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>

namespace demo {

using GLbitfield = unsigned int;
using GLboolean = unsigned char;
using GLchar = char;
using GLenum = unsigned int;
using GLfloat = float;
using GLint = int;
using GLsizei = int;
using GLuint = unsigned int;
using GLsizeiptr = long long;

constexpr GLuint GL_FALSE = 0;
constexpr GLuint GL_TRUE = 1;
constexpr GLenum GL_DEPTH_TEST = 0x0B71;
constexpr GLenum GL_BLEND = 0x0BE2;
constexpr GLenum GL_LESS = 0x0201;
constexpr GLenum GL_SRC_ALPHA = 0x0302;
constexpr GLenum GL_ONE_MINUS_SRC_ALPHA = 0x0303;
constexpr GLenum GL_FLOAT = 0x1406;
constexpr GLenum GL_UNSIGNED_INT = 0x1405;
constexpr GLenum GL_ARRAY_BUFFER = 0x8892;
constexpr GLenum GL_ELEMENT_ARRAY_BUFFER = 0x8893;
constexpr GLenum GL_STATIC_DRAW = 0x88E4;
constexpr GLenum GL_DYNAMIC_DRAW = 0x88E8;
constexpr GLenum GL_TRIANGLES = 0x0004;
constexpr GLenum GL_TRIANGLE_STRIP = 0x0005;
constexpr GLenum GL_LINES = 0x0001;
constexpr GLenum GL_LINE_STRIP = 0x0003;
constexpr GLenum GL_LINE_LOOP = 0x0002;
constexpr GLenum GL_POINTS = 0x0000;
constexpr GLenum GL_VERTEX_SHADER = 0x8B31;
constexpr GLenum GL_FRAGMENT_SHADER = 0x8B30;
constexpr GLenum GL_COMPILE_STATUS = 0x8B81;
constexpr GLenum GL_LINK_STATUS = 0x8B82;
constexpr GLenum GL_COLOR_BUFFER_BIT = 0x00004000;
constexpr GLenum GL_DEPTH_BUFFER_BIT = 0x00000100;

using PGen = void (*)(GLsizei, GLuint*);
using PBindVertexArray = void (*)(GLuint);
using PBindBuffer = void (*)(GLenum, GLuint);
using PData = void (*)(GLenum, GLsizeiptr, const void*, GLenum);
using PVertexAttrib = void (*)(GLuint, GLint, GLenum, GLboolean, GLsizei, const void*);
using PEnableAttrib = void (*)(GLuint);
using PCreateShader = GLuint (*)(GLenum);
using PSource = void (*)(GLuint, GLsizei, const GLchar* const*, const GLint*);
using PGetiv = void (*)(GLuint, GLenum, GLint*);
using PInfoLog = void (*)(GLuint, GLsizei, GLsizei*, GLchar*);
using PProgramOp = void (*)(GLuint);
using PCreateProgram = GLuint (*)(void);
using PAttach = void (*)(GLuint, GLuint);
using PUniform1f = void (*)(GLint, GLfloat);
using PUniform4f = void (*)(GLint, GLfloat, GLfloat, GLfloat, GLfloat);
using PUniformMatrix = void (*)(GLint, GLsizei, GLboolean, const GLfloat*);
using PDrawArrays = void (*)(GLenum, GLint, GLsizei);
using PDrawElements = void (*)(GLenum, GLsizei, GLenum, const void*);
using PLineWidth = void (*)(GLfloat);
using PClear = void (*)(GLbitfield);
using PClearColor = void (*)(GLfloat, GLfloat, GLfloat, GLfloat);
using PViewport = void (*)(GLint, GLint, GLsizei, GLsizei);
using PGetLoc = GLint (*)(GLuint, const GLchar*);
using PPointSize = void (*)(GLfloat);
using PDepthMask = void (*)(GLboolean);

inline PGen gl_gen_vertex_arrays = nullptr;
inline PBindVertexArray gl_bind_vertex_array = nullptr;
inline PGen gl_gen_buffers = nullptr;
inline PBindBuffer gl_bind_buffer = nullptr;
inline PData gl_buffer_data = nullptr;
inline PVertexAttrib gl_vertex_attrib_pointer = nullptr;
inline PEnableAttrib gl_enable_vertex_attrib_array = nullptr;
inline PCreateShader gl_create_shader = nullptr;
inline PSource gl_shader_source = nullptr;
inline PProgramOp gl_compile_shader = nullptr;
inline PGetiv gl_get_shader_iv = nullptr;
inline PInfoLog gl_get_shader_info_log = nullptr;
inline PAttach gl_attach_shader = nullptr;
inline PProgramOp gl_delete_shader = nullptr;
inline PCreateProgram gl_create_program = nullptr;
inline PProgramOp gl_link_program = nullptr;
inline PGetiv gl_get_program_iv = nullptr;
inline PInfoLog gl_get_program_info_log = nullptr;
inline PProgramOp gl_delete_program = nullptr;
inline PProgramOp gl_use_program = nullptr;
inline PUniform1f gl_uniform1f = nullptr;
inline PUniform4f gl_uniform4f = nullptr;
inline PUniformMatrix gl_uniform_matrix4fv = nullptr;
inline PDrawArrays gl_draw_arrays = nullptr;
inline PDrawElements gl_draw_elements = nullptr;
inline PLineWidth gl_line_width = nullptr;
inline PClear gl_clear = nullptr;
inline PClearColor gl_clear_color = nullptr;
inline PViewport gl_viewport = nullptr;
inline PGetLoc gl_get_uniform_location = nullptr;
inline PPointSize gl_point_size = nullptr;
inline PDepthMask gl_depth_mask = nullptr;

inline void (*gl_enable)(GLenum) = nullptr;
inline void (*gl_disable)(GLenum) = nullptr;
inline void (*gl_depth_func)(GLenum) = nullptr;
inline void (*gl_blend_func)(GLenum, GLenum) = nullptr;
inline void (*gl_delete_buffers)(GLsizei, const GLuint*) = nullptr;
inline void (*gl_delete_vertex_arrays)(GLsizei, const GLuint*) = nullptr;

inline bool InitGl() {
  auto proc = reinterpret_cast<void* (*)(const char*)>(glfwGetProcAddress);
  if (!proc) return false;
  const auto load = [proc](const char* name) {
    void* p = proc(name);
    return p;
  };
  gl_gen_vertex_arrays = reinterpret_cast<PGen>(load("glGenVertexArrays"));
  gl_bind_vertex_array = reinterpret_cast<PBindVertexArray>(load("glBindVertexArray"));
  gl_gen_buffers = reinterpret_cast<PGen>(load("glGenBuffers"));
  gl_bind_buffer = reinterpret_cast<PBindBuffer>(load("glBindBuffer"));
  gl_buffer_data = reinterpret_cast<PData>(load("glBufferData"));
  gl_vertex_attrib_pointer = reinterpret_cast<PVertexAttrib>(load("glVertexAttribPointer"));
  gl_enable_vertex_attrib_array = reinterpret_cast<PEnableAttrib>(load("glEnableVertexAttribArray"));
  gl_create_shader = reinterpret_cast<PCreateShader>(load("glCreateShader"));
  gl_shader_source = reinterpret_cast<PSource>(load("glShaderSource"));
  gl_compile_shader = reinterpret_cast<PProgramOp>(load("glCompileShader"));
  gl_get_shader_iv = reinterpret_cast<PGetiv>(load("glGetShaderiv"));
  gl_get_shader_info_log = reinterpret_cast<PInfoLog>(load("glGetShaderInfoLog"));
  gl_attach_shader = reinterpret_cast<PAttach>(load("glAttachShader"));
  gl_delete_shader = reinterpret_cast<PProgramOp>(load("glDeleteShader"));
  gl_create_program = reinterpret_cast<PCreateProgram>(load("glCreateProgram"));
  gl_link_program = reinterpret_cast<PProgramOp>(load("glLinkProgram"));
  gl_get_program_iv = reinterpret_cast<PGetiv>(load("glGetProgramiv"));
  gl_get_program_info_log = reinterpret_cast<PInfoLog>(load("glGetProgramInfoLog"));
  gl_delete_program = reinterpret_cast<PProgramOp>(load("glDeleteProgram"));
  gl_use_program = reinterpret_cast<PProgramOp>(load("glUseProgram"));
  gl_uniform1f = reinterpret_cast<PUniform1f>(load("glUniform1f"));
  gl_uniform4f = reinterpret_cast<PUniform4f>(load("glUniform4f"));
  gl_uniform_matrix4fv = reinterpret_cast<PUniformMatrix>(load("glUniformMatrix4fv"));
  gl_draw_arrays = reinterpret_cast<PDrawArrays>(load("glDrawArrays"));
  gl_draw_elements = reinterpret_cast<PDrawElements>(load("glDrawElements"));
  gl_line_width = reinterpret_cast<PLineWidth>(load("glLineWidth"));
  gl_clear = reinterpret_cast<PClear>(load("glClear"));
  gl_clear_color = reinterpret_cast<PClearColor>(load("glClearColor"));
  gl_viewport = reinterpret_cast<PViewport>(load("glViewport"));
  gl_get_uniform_location = reinterpret_cast<PGetLoc>(load("glGetUniformLocation"));
  gl_point_size = reinterpret_cast<PPointSize>(load("glPointSize"));
  gl_depth_mask = reinterpret_cast<PDepthMask>(load("glDepthMask"));
  gl_enable = reinterpret_cast<void (*)(GLenum)>(load("glEnable"));
  gl_disable = reinterpret_cast<void (*)(GLenum)>(load("glDisable"));
  gl_depth_func = reinterpret_cast<void (*)(GLenum)>(load("glDepthFunc"));
  gl_blend_func = reinterpret_cast<void (*)(GLenum, GLenum)>(load("glBlendFunc"));
  gl_delete_buffers = reinterpret_cast<void (*)(GLsizei, const GLuint*)>(load("glDeleteBuffers"));
  gl_delete_vertex_arrays =
      reinterpret_cast<void (*)(GLsizei, const GLuint*)>(load("glDeleteVertexArrays"));
  return gl_gen_vertex_arrays && gl_create_shader && gl_uniform_matrix4fv &&
         gl_get_uniform_location && gl_point_size && gl_depth_mask;
}

}  // namespace demo
