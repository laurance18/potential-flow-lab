#version 330 core
// 3D view: triangles with a colour and a normal per vertex (streamline tubes, arrows, bodies, walls).

layout(location = 0) in vec3 a_pos;
layout(location = 1) in vec3 a_normal;
layout(location = 2) in vec4 a_color;

uniform mat4 u_viewProjection;

out vec3 v_pos;
out vec3 v_normal;
out vec4 v_color;

void main() {
    gl_Position = u_viewProjection * vec4(a_pos, 1.0);
    v_pos = a_pos;
    v_normal = a_normal;
    v_color = a_color;
}
