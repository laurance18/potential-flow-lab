#include "render/scene3d_renderer.hpp"

#include <algorithm>

namespace pfl {
namespace {

constexpr GLint k_samples = 4;
constexpr float k_depthFade = 0.45f;

const void* offset(std::size_t bytes) { return reinterpret_cast<const void*>(bytes); }

void setVec3(const ShaderProgram& program, const char* name, flow3d::Vec3 v) {
    program.setVec3(name, static_cast<float>(v.x), static_cast<float>(v.y), static_cast<float>(v.z));
}

} // namespace

Scene3DRenderer::~Scene3DRenderer() { releaseTargets(); }

void Scene3DRenderer::MeshBuffers::init() {
    vao = VertexArray::create();
    vertices = Buffer::create();
    indices = Buffer::create();
    glBindVertexArray(vao.id());
    glBindBuffer(GL_ARRAY_BUFFER, vertices.id());
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, indices.id()); // remembered by the vertex array
    constexpr GLsizei stride = sizeof(flow3d::MeshVertex);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, stride, offset(offsetof(flow3d::MeshVertex, position)));
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, stride, offset(offsetof(flow3d::MeshVertex, normal)));
    glEnableVertexAttribArray(2);
    glVertexAttribPointer(2, 4, GL_UNSIGNED_BYTE, GL_TRUE, stride, offset(offsetof(flow3d::MeshVertex, color)));
    glBindVertexArray(0);
}

void Scene3DRenderer::MeshBuffers::upload(const flow3d::Mesh& mesh) {
    count = static_cast<GLsizei>(mesh.indices.size());
    if (count == 0) return;
    glBindVertexArray(vao.id());
    glBindBuffer(GL_ARRAY_BUFFER, vertices.id());
    glBufferData(GL_ARRAY_BUFFER, static_cast<GLsizeiptr>(mesh.vertices.size() * sizeof(flow3d::MeshVertex)),
                 mesh.vertices.data(), GL_DYNAMIC_DRAW);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, static_cast<GLsizeiptr>(mesh.indices.size() * sizeof(std::uint32_t)),
                 mesh.indices.data(), GL_DYNAMIC_DRAW);
    glBindVertexArray(0);
}

void Scene3DRenderer::MeshBuffers::draw() const {
    if (count == 0) return;
    glBindVertexArray(vao.id());
    glDrawElements(GL_TRIANGLES, count, GL_UNSIGNED_INT, nullptr);
}

bool Scene3DRenderer::init(std::string& error) {
    if (!reloadShaders(error)) return false;
    m_opaque.init();
    m_dye.init();
    m_translucent.init();

    m_lineVao = VertexArray::create();
    m_lineBuffer = Buffer::create();
    glBindVertexArray(m_lineVao.id());
    glBindBuffer(GL_ARRAY_BUFFER, m_lineBuffer.id());
    constexpr GLsizei lineStride = sizeof(flow3d::LineVertex);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, lineStride, offset(offsetof(flow3d::LineVertex, position)));
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 4, GL_UNSIGNED_BYTE, GL_TRUE, lineStride, offset(offsetof(flow3d::LineVertex, color)));

    m_particleVao = VertexArray::create();
    m_particleBuffer = Buffer::create();
    glBindVertexArray(m_particleVao.id());
    glBindBuffer(GL_ARRAY_BUFFER, m_particleBuffer.id());
    constexpr GLsizei particleStride = 4 * sizeof(float);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, particleStride, nullptr);
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 1, GL_FLOAT, GL_FALSE, particleStride, offset(3 * sizeof(float)));
    glBindVertexArray(0);
    glBindBuffer(GL_ARRAY_BUFFER, 0);
    return true;
}

bool Scene3DRenderer::reloadShaders(std::string& error) {
    ShaderProgram mesh = ShaderProgram::load("mesh3d.vert", "mesh3d.frag", error);
    ShaderProgram line = ShaderProgram::load("line3d.vert", "line3d.frag", error);
    ShaderProgram particles = ShaderProgram::load("particles3d.vert", "particles.frag", error);
    if (!mesh.valid() || !line.valid() || !particles.valid()) return false;
    m_meshProgram = std::move(mesh);
    m_lineProgram = std::move(line);
    m_particleProgram = std::move(particles);
    return true;
}

void Scene3DRenderer::releaseTargets() {
    if (m_drawFbo != 0) glDeleteFramebuffers(1, &m_drawFbo);
    if (m_resolveFbo != 0) glDeleteFramebuffers(1, &m_resolveFbo);
    if (m_colorBuffer != 0) glDeleteRenderbuffers(1, &m_colorBuffer);
    if (m_depthBuffer != 0) glDeleteRenderbuffers(1, &m_depthBuffer);
    if (m_texture != 0) glDeleteTextures(1, &m_texture);
    m_drawFbo = m_resolveFbo = m_colorBuffer = m_depthBuffer = m_texture = 0;
    m_width = m_height = 0;
}

bool Scene3DRenderer::resize(int width, int height) {
    if (width == m_width && height == m_height && m_texture != 0) return true;
    releaseTargets();

    GLint maxSamples = 0;
    glGetIntegerv(GL_MAX_SAMPLES, &maxSamples);
    const GLsizei samples = std::min(k_samples, maxSamples);
    glGenRenderbuffers(1, &m_colorBuffer);
    glBindRenderbuffer(GL_RENDERBUFFER, m_colorBuffer);
    glRenderbufferStorageMultisample(GL_RENDERBUFFER, samples, GL_RGBA8, width, height);
    glGenRenderbuffers(1, &m_depthBuffer);
    glBindRenderbuffer(GL_RENDERBUFFER, m_depthBuffer);
    glRenderbufferStorageMultisample(GL_RENDERBUFFER, samples, GL_DEPTH_COMPONENT24, width, height);
    glBindRenderbuffer(GL_RENDERBUFFER, 0);
    glGenFramebuffers(1, &m_drawFbo);
    glBindFramebuffer(GL_FRAMEBUFFER, m_drawFbo);
    glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_RENDERBUFFER, m_colorBuffer);
    glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_RENDERBUFFER, m_depthBuffer);
    const bool drawable = glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;

    glGenTextures(1, &m_texture);
    glBindTexture(GL_TEXTURE_2D, m_texture);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, width, height, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    glBindTexture(GL_TEXTURE_2D, 0);
    glGenFramebuffers(1, &m_resolveFbo);
    glBindFramebuffer(GL_FRAMEBUFFER, m_resolveFbo);
    glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, m_texture, 0);
    const bool readable = glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
    glBindFramebuffer(GL_FRAMEBUFFER, 0);
    if (!drawable || !readable) {
        releaseTargets();
        return false;
    }
    m_width = width;
    m_height = height;
    return true;
}

void Scene3DRenderer::setLines(std::span<const flow3d::LineVertex> lines) {
    m_lineCount = static_cast<GLsizei>(lines.size());
    glBindBuffer(GL_ARRAY_BUFFER, m_lineBuffer.id());
    glBufferData(GL_ARRAY_BUFFER, static_cast<GLsizeiptr>(lines.size_bytes()), lines.data(), GL_DYNAMIC_DRAW);
    glBindBuffer(GL_ARRAY_BUFFER, 0);
}

void Scene3DRenderer::setParticles(std::span<const flow3d::Particle> particles) {
    m_staging.clear();
    m_staging.reserve(4 * particles.size());
    for (const flow3d::Particle& p : particles) {
        m_staging.insert(m_staging.end(), {static_cast<float>(p.position.x), static_cast<float>(p.position.y),
                                           static_cast<float>(p.position.z), static_cast<float>(p.speed)});
    }
    m_particleCount = static_cast<GLsizei>(particles.size());
    glBindBuffer(GL_ARRAY_BUFFER, m_particleBuffer.id());
    // New storage every frame, so the driver doesn't wait for the previous frame's draw.
    glBufferData(GL_ARRAY_BUFFER, static_cast<GLsizeiptr>(m_staging.size() * sizeof(float)), m_staging.data(), GL_STREAM_DRAW);
    glBindBuffer(GL_ARRAY_BUFFER, 0);
}

void Scene3DRenderer::render(const Scene3DFrame& frame) {
    if (m_drawFbo == 0) return;
    const flow3d::Camera& camera = frame.camera;
    const flow3d::Matrix4 matrix = flow3d::viewProjection(camera, static_cast<double>(m_width) / m_height, frame.sceneRadius);
    float viewProjection[16];
    std::ranges::transform(matrix, viewProjection, [](double v) { return static_cast<float>(v); });

    glBindFramebuffer(GL_FRAMEBUFFER, m_drawFbo);
    glViewport(0, 0, m_width, m_height);
    glClearColor(frame.background[0], frame.background[1], frame.background[2], 1.0f);
    glDepthMask(GL_TRUE);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
    glEnable(GL_DEPTH_TEST);
    glDepthFunc(GL_LEQUAL);
    glDisable(GL_CULL_FACE);
    glDisable(GL_BLEND);

    const auto useMeshProgram = [&] {
        m_meshProgram.use();
        m_meshProgram.setMat4("u_viewProjection", viewProjection);
        const flow3d::Vec3 eye = camera.orthographic ? camera.backward() : camera.eye();
        m_meshProgram.setVec4("u_eye", static_cast<float>(eye.x), static_cast<float>(eye.y), static_cast<float>(eye.z),
                              camera.orthographic ? 0.0f : 1.0f);
        setVec3(m_meshProgram, "u_light", normalized(camera.backward() + camera.up() * 0.7 - camera.right() * 0.4));
        setVec3(m_meshProgram, "u_target", camera.target);
        setVec3(m_meshProgram, "u_backward", camera.backward());
        m_meshProgram.setFloat("u_radius", static_cast<float>(frame.sceneRadius));
        m_meshProgram.setVec3("u_background", frame.background[0], frame.background[1], frame.background[2]);
        m_meshProgram.setFloat("u_fade", k_depthFade);
    };
    useMeshProgram();
    m_opaque.draw();
    m_dye.draw();

    glEnable(GL_BLEND);
    glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
    glDepthMask(GL_FALSE);
    if (m_lineCount > 0) {
        m_lineProgram.use();
        m_lineProgram.setMat4("u_viewProjection", viewProjection);
        glBindVertexArray(m_lineVao.id());
        glDrawArrays(GL_LINES, 0, m_lineCount);
    }
    if (frame.particles && m_particleCount > 0) {
        m_particleProgram.use();
        m_particleProgram.setMat4("u_viewProjection", viewProjection);
        m_particleProgram.setFloat("u_speedScale", frame.particleSpeedScale);
        m_particleProgram.setFloat("u_pointSize", frame.particleSize);
        m_particleProgram.setFloat("u_pointDistance", camera.orthographic ? 1.0f : static_cast<float>(camera.distance));
        glEnable(GL_PROGRAM_POINT_SIZE);
        glBindVertexArray(m_particleVao.id());
        glDrawArrays(GL_POINTS, 0, m_particleCount);
        glDisable(GL_PROGRAM_POINT_SIZE);
    }
    useMeshProgram();
    m_translucent.draw();

    glBindVertexArray(0);
    glDepthMask(GL_TRUE);
    glDisable(GL_BLEND);
    glDisable(GL_DEPTH_TEST);

    glBindFramebuffer(GL_READ_FRAMEBUFFER, m_drawFbo);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, m_resolveFbo);
    glBlitFramebuffer(0, 0, m_width, m_height, 0, 0, m_width, m_height, GL_COLOR_BUFFER_BIT, GL_NEAREST);
    glBindFramebuffer(GL_FRAMEBUFFER, 0);
}

} // namespace pfl
