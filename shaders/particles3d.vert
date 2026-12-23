#version 330 core
// Tracer particles of the 3D view, as points that shrink with distance. Shares particles.frag.

layout(location = 0) in vec3 a_pos;
layout(location = 1) in float a_speed;

uniform mat4 u_viewProjection;
uniform float u_speedScale; // 1 / speed that maps to the top of the colormap
uniform float u_pointSize;  // pixels, at the distance u_pointDistance
uniform float u_pointDistance;

out float v_t;

void main() {
    gl_Position = u_viewProjection * vec4(a_pos, 1.0);
    // w is the distance from the eye, or 1 in an orthographic view.
    gl_PointSize = u_pointSize * clamp(u_pointDistance / gl_Position.w, 0.5, 3.0);
    v_t = clamp(a_speed * u_speedScale, 0.0, 1.0);
}
