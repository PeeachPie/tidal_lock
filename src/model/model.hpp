#pragma once

#include <vector>
#include <string>
#include <map>
#include <optional>
#include <cmath>
#include <iostream>
#include <glm/glm.hpp>
#include <fstream>
#include <cassert>

#include "utils.hpp"
#include "constants.hpp"
#include "particle.hpp"
#include "elastic_solids.hpp"
#include "collisions.hpp"
#include "liquid.hpp"
#include "gravity.hpp"

struct ModelSettings {
    LiquidsSettings liquids_settings;
    ElasticSolidsSettings elastic_solids_settings;
    GravitySettings gravity_settings;
    bool handle_collisions;

    double time_step;

    double scale;
    double planet_scale;

    bool debug;
};

struct Forces {
    std::vector<glm::dvec2> pressure;
    std::vector<glm::dvec2> viscosity;
    std::vector<glm::dvec2> elastic;
    std::vector<glm::dvec2> damping;
    std::vector<glm::dvec2> gravity;
    std::map<std::string, glm::dvec2> planets;

    glm::dvec2 total(std::size_t i) const {
        return elastic[i] + damping[i] + pressure[i] + viscosity[i] + gravity[i];
    }
};

class Model {
private:
    LiquidsSolver liquids_solver;
    ElasticSolidsSolver elastic_solids_solver;
    GravitySolver gravity_solver;
    CollisionsSolver collisions_solver;
    bool handle_collisions_;

    double time_step_;

    double scale_;
    double planet_scale_;

    bool debug_;

    double current_time = 0;
    std::map<std::string, Planet> planets_;
    std::optional<std::string> satellite_primary_;
    std::vector<Particle> p_;

    double p_r_ = 0.05 * 60;

    std::vector<Particle> initial_p_;
    glm::dvec2 initial_bc_;

    std::ofstream debug_csv_;
    long long step_counter_ = 0;
public:
    Model(ModelSettings &settings);

    void add_planet(std::string name, Planet planet);

    void add_water_to_planet(std::string planet_name, double m, double h, double d);

    void add_particle_planet(Planet planet, double d);

    void add_particle_satellite(std::string planet_name, const Planet &satellite, double d, double velocity);

    Frame get_frame();

    void next_step();

private:
    void _add_particle(Particle particle);
    void _add_water_to_planet(const Planet& planet, double m, double h, double d);

    Forces _calc_forces(const std::vector<Particle> &particles, const std::map<std::string, Planet> &planets);

    glm::dvec2 _get_barycenter();
    std::optional<AngularVelocities> _get_angular_velocity(glm::dvec2 satellite_bc) const;
};
