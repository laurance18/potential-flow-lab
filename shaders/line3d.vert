#version 330 core
// 3D view: thin unlit lines (the box, the grid, wall edges).

layout(location = 0) in vec3 a_pos;
layout(location = 1) in vec4 a_color;

uniform mat4 u_viewProjection;

out vec4 v_color;

void main() {
    gl_Position = u_viewProjection * vec4(a_pos, 1.0);
    v_color = a_color;
}
