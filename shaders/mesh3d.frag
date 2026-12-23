#version 330 core
// Soft light from above the viewer's shoulder. The colour carries data (speed or Cp), so the shading
// only darkens it a little; things farther away fade towards the background.

in vec3 v_pos;
in vec3 v_normal;
in vec4 v_color;

uniform vec4 u_eye;        // the eye's position (w = 1), or the direction to it (w = 0, orthographic)
uniform vec3 u_light;      // unit vector towards the light
uniform vec3 u_target;     // the point the camera looks at
uniform vec3 u_backward;   // unit vector from it to the eye
uniform float u_radius;    // how far the scene reaches from the target
uniform vec3 u_background;
uniform float u_fade;      // how much of the background the farthest point takes

out vec4 o_color;

void main() {
    if (dot(v_normal, v_normal) < 0.25) { // a slice: exactly the colours of its scale
        o_color = v_color;
        return;
    }
    vec3 toEye = normalize(u_eye.xyz - v_pos * u_eye.w);
    vec3 n = normalize(v_normal);
    if (dot(n, toEye) < 0.0) n = -n; // both sides of a surface are lit
    float diffuse = max(dot(n, u_light), 0.0);
    float shine = pow(max(dot(n, normalize(u_light + toEye)), 0.0), 40.0);
    vec3 color = v_color.rgb * (0.5 + 0.55 * diffuse) + vec3(0.12 * shine);
    float depth = clamp(0.5 - 0.5 * dot(v_pos - u_target, u_backward) / u_radius, 0.0, 1.0);
    o_color = vec4(mix(color, u_background, u_fade * depth), v_color.a);
}
