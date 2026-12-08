#pragma once

#include <optional>
#include <vector>
#include <glm/glm.hpp>

struct Particle {
    glm::dvec2 pos;
    double m;
    glm::dvec2 v;
    glm::dvec2 a;
    glm::vec3 color{1.f};

    Particle(): pos(0), m(0), v(0), a(0) {};
    Particle(double m): pos(0), m(m), v(0), a(0) {};
    Particle(glm::dvec2 pos, double m, glm::dvec2 v=glm::dvec2(0, 0), glm::dvec2 a=glm::dvec2(0, 0)): 
        pos(pos), m(m), v(v), a(a) {};
};

struct Planet: Particle {
    double r;
    double av;

    Planet(): Particle(), r(0), av(0) {};
    Planet(double m): Particle(m), r(0), av(0) {};
    Planet(glm::dvec2 pos, double r, double m, glm::dvec2 v=glm::dvec2(0, 0), glm::dvec2 a=glm::dvec2(0, 0), double av=0.0):
        Particle(pos, m, v, a), r(r), av(av) {};
};

struct ParticleFrame {
    glm::dvec2 pos;
    glm::vec3 color;
};

struct PlanetFrame {
    glm::dvec2 pos;
    double r;
};

struct AngularVelocities {
    double orbital;
    double spin;
};

struct Frame {
    std::vector<PlanetFrame> planets;
    std::vector<ParticleFrame> particles;

    float particle_r;
    std::optional<AngularVelocities> angular_velocities;
};
