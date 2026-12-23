// scene3d_renderer.hpp: draws the 3D view into a texture that the UI shows.
//
// The scene is drawn with a depth buffer and 4x multisampling into an off-screen buffer, then resolved
// into an ordinary texture. Opaque triangles come first, then lines, tracer particles, and last the
// see-through triangles (walls), which hide nothing behind them.
#pragma once

#include "core3d/camera.hpp"
#include "core3d/mesh.hpp"
#include "core3d/particles.hpp"
#include "render/gl_objects.hpp"
#include "render/shader.hpp"

#include <cstddef>
#include <span>
#include <string>
#include <vector>

namespace pfl {

struct Scene3DFrame {
    flow3d::Camera camera;
    double sceneRadius = 1.0; // how far anything drawn is from the camera's target
    float background[3] = {0.07f, 0.075f, 0.1f};
    bool particles = true;
    float particleSpeedScale = 1.0f; // 1 / speed at the top of the colormap
    float particleSize = 3.0f;       // pixels
};

class Scene3DRenderer {
public:
    Scene3DRenderer() = default;
    ~Scene3DRenderer();
    Scene3DRenderer(const Scene3DRenderer&) = delete;
    Scene3DRenderer& operator=(const Scene3DRenderer&) = delete;

    bool init(std::string& error);
    // Keeps the previous programs if the new ones fail to build.
    bool reloadShaders(std::string& error);

    // (Re)allocates the buffers when the size changes. Call it before the UI records draw commands
    // that use texture() in the same frame. Returns false if the driver refuses the buffers.
    bool resize(int width, int height);

    void setOpaque(const flow3d::Mesh& mesh) { m_opaque.upload(mesh); }
    void setDye(const flow3d::Mesh& mesh) { m_dye.upload(mesh); } // opaque too, but new in every frame
    void setTranslucent(const flow3d::Mesh& mesh) { m_translucent.upload(mesh); }
    void setLines(std::span<const flow3d::LineVertex> lines);
    void setParticles(std::span<const flow3d::Particle> particles);

    void render(const Scene3DFrame& frame);

    GLuint texture() const { return m_texture; }

private:
    struct MeshBuffers {
        VertexArray vao;
        Buffer vertices;
        Buffer indices;
        GLsizei count = 0;

        void init();
        void upload(const flow3d::Mesh& mesh);
        void draw() const;
    };

    void releaseTargets();

    ShaderProgram m_meshProgram;
    ShaderProgram m_lineProgram;
    ShaderProgram m_particleProgram;
    MeshBuffers m_opaque;
    MeshBuffers m_dye;
    MeshBuffers m_translucent;
    VertexArray m_lineVao;
    Buffer m_lineBuffer;
    GLsizei m_lineCount = 0;
    VertexArray m_particleVao;
    Buffer m_particleBuffer;
    GLsizei m_particleCount = 0;
    std::vector<float> m_staging; // x, y, z, speed per particle

    // The multisampled buffer drawn into, and the texture it is resolved to.
    GLuint m_drawFbo = 0;
    GLuint m_colorBuffer = 0;
    GLuint m_depthBuffer = 0;
    GLuint m_resolveFbo = 0;
    GLuint m_texture = 0;
    int m_width = 0;
    int m_height = 0;
};

} // namespace pfl
