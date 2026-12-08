#include "model.hpp"

#include <limits>
#include <utility>

Model::Model(ModelSettings &settings):
    liquids_solver{settings.liquids_settings},
    elastic_solids_solver{settings.elastic_solids_settings},
    gravity_solver{settings.gravity_settings},
    collisions_solver{},
    handle_collisions_(settings.handle_collisions),
    time_step_(settings.time_step), 
    scale_(settings.scale),
    planet_scale_(settings.planet_scale),
    debug_(settings.debug) 
{};

void Model::add_planet(std::string name, Planet planet) {
    assert(planet.m != 0.0);
    planets_[name] = planet;
}

glm::dvec2 Model::_get_barycenter() {
    glm::dvec2 s{0, 0};
    double tm = 0.0;

    for (int i = 0; i < p_.size(); i++) {
        tm += p_[i].m;
        s += p_[i].m * p_[i].pos;
    }

    return s / tm;
}

std::optional<AngularVelocities> Model::_get_angular_velocity(glm::dvec2 satellite_bc) const {
    if (!satellite_primary_ || p_.empty()) {
        return std::nullopt;
    }

    const auto primary = planets_.find(*satellite_primary_);
    if (primary == planets_.end()) {
        return std::nullopt;
    }

    const glm::dvec2 R = satellite_bc - primary->second.pos;
    const double orbital_radius = glm::length(R);
    if (orbital_radius == 0.0) {
        return std::nullopt;
    }

    glm::dvec2 v = { 0, 0 };
    for (const Particle& particle : p_) {
        v += particle.v;
    }

    v /= p_.size();

    double av = 0.0;

    for (const Particle& particle : p_) {
        glm::dvec2 r = particle.pos - satellite_bc;
        if (glm::dot(r, r) == 0.0) continue;
        glm::dvec2 n = glm::normalize(r);

        av += glm::dot({-n.y, n.x }, particle.v - v) / glm::length(r);
    }

    glm::dvec2 N = glm::normalize(R);

    return AngularVelocities{
        glm::dot({-N.y, N.x }, v) / orbital_radius,
        av / p_.size()
    };
}

// равномерное случайное распределение
// void Model::_add_water_to_planet(const Planet &planet, int p_count, double p_mass, double h) {
//     for (int i = 0; i < p_count; i++) {
//         double angle = gen_angle();
//         double radius = gen_radius(planet.r, h);

//         glm::dvec2 rotation_speed = {
//             -planet.av * radius * std::sin(angle),
//             planet.av * radius * std::cos(angle)
//         };

//         Particle p(
//             glm::dvec2{
//                 radius * std::cos(angle) + planet.pos.x, 
//                 radius * std::sin(angle) + planet.pos.y
//             },
//             p_mass,
//             planet.v + rotation_speed,
//             planet.a
//         );

//         _add_particle(p);
//     }
// }

static glm::vec3 particle_color(const glm::dvec2 &local_pos) {
    if (local_pos.y >= 0.0) {
        return local_pos.x >= 0.0 ? glm::vec3{1.f, 0.f, 0.f} : glm::vec3{1.f, 1.f, 0.f};
    }
    return local_pos.x >= 0.0 ? glm::vec3{0.f, 1.f, 0.f} : glm::vec3{0.f, 0.f, 1.f};
}

void Model::_add_water_to_planet(const Planet &planet, double m, double h, double d) {
    std::vector<glm::dvec2> points = gen_hex_ring_points(planet.r, planet.r + h, d);

    std::cout << points.size() << std::endl;

    if (points.empty()) {
        return;
    }

    double p_mass = m / points.size();

    for (const glm::dvec2 &local_pos : points) {
        double radius = std::sqrt(local_pos.x * local_pos.x + local_pos.y * local_pos.y);
        double angle = std::atan2(local_pos.y, local_pos.x);

        glm::dvec2 rotation_speed = {
            -planet.av * radius * std::sin(angle),
             planet.av * radius * std::cos(angle)
        };

        Particle p(
            glm::dvec2{local_pos.x + planet.pos.x, local_pos.y + planet.pos.y},
            p_mass,
            planet.v + rotation_speed,
            planet.a
        );
        p.color = particle_color(local_pos);
        _add_particle(p);
    }
}

void Model::add_water_to_planet(std::string planet_name, double p_mass, double h, double d) {
    const Planet planet = planets_.at(planet_name);
    _add_water_to_planet(planet, p_mass, h, d);
}

void Model::add_particle_planet(Planet planet, double d) {
    double r = planet.r;
    planet.r = 0;

    _add_water_to_planet(planet, planet.m, r, d);
}

void Model::add_particle_satellite(std::string planet_name, const Planet &satellite, double d, double velocity) {
    const Planet& planet = planets_.at(planet_name);
    satellite_primary_ = planet_name;

    double R = glm::distance(planet.pos, satellite.pos);

    std::vector<glm::dvec2> points = gen_hex_ring_points(0.0, satellite.r, d);

    std::cout << points.size() << std::endl;

    assert(!points.empty());

    double p_mass = satellite.m / points.size();

    for (const glm::dvec2 &local_pos : points) {
        double radius = glm::length(local_pos);
        double angle = std::atan2(local_pos.y, local_pos.x);

        glm::dvec2 rotation_speed = {
            -satellite.av * radius * std::sin(angle),
             satellite.av * radius * std::cos(angle)
        };

        glm::dvec2 pos {
            local_pos.x + satellite.pos.x,
            local_pos.y + satellite.pos.y
        };

        glm::dvec2 r = pos - planet.pos;
        glm::dvec2 n = glm::normalize(r);

        double dist = glm::length(r);

        Particle p(
            pos,
            p_mass,
            velocity * (dist / R) * glm::dvec2{ -n.y, n.x } + rotation_speed,
            -G * planet.m * n / (dist * dist)
        );

        p.color = particle_color(local_pos);
        _add_particle(p);
    }
}

void Model::_add_particle(Particle particle) {
    assert(particle.m != 0.0);
    p_.push_back(particle);
}

Forces Model::_calc_forces(const std::vector<Particle> &particles, const std::map<std::string, Planet> &planets) {
    auto [pressure, viscosity] = liquids_solver.calc_forces(particles);
    auto [elastic, damping] = elastic_solids_solver.calc_forces(particles);
    auto [gravity, planet_forces] = gravity_solver.calc_forces(particles, planets);

    return {std::move(pressure), std::move(viscosity), std::move(elastic), std::move(damping), std::move(gravity), std::move(planet_forces)};
}

void predict_motion(Particle &next, const glm::dvec2 &force, double dt) {
    next.a = force / next.m;
    const glm::dvec2 v_half = next.v + (0.5 * dt) * next.a;
    next.pos += dt * v_half;
    next.v = v_half + (0.5 * dt) * next.a;
}

void finish_motion(Particle &next, const Particle &current, const glm::dvec2 &force, double dt) {
    const glm::dvec2 v_half = current.v + (0.5 * dt) * next.a;
    next.a = force / next.m;
    next.v = v_half + (0.5 * dt) * next.a;
}

void Model::next_step() {
    if (initial_p_.size() == 0) {
        initial_p_ = p_;
        initial_bc_ = _get_barycenter();
    }

    const Forces current_forces = _calc_forces(p_, planets_);

    // логирование
    if (debug_) {
        double p_a = 0.0;
        double v_a = 0.0;
        double e_a = 0.0;
        double ed_a = 0.0;
        double g_a = 0.0;

        for (std::size_t i = 0; i < p_.size(); i++) {
            p_a += glm::length(current_forces.pressure[i]);
            v_a += glm::length(current_forces.viscosity[i]);
            e_a += glm::length(current_forces.elastic[i]);
            ed_a += glm::length(current_forces.damping[i]);
            g_a += glm::length(current_forces.gravity[i]);
        }
        p_a /= p_.size();
        v_a /= p_.size();
        e_a /= p_.size();
        ed_a /= p_.size();
        g_a /= p_.size();

        glm::dvec2 bc = _get_barycenter();
        const double unavailable = std::numeric_limits<double>::quiet_NaN();
        const AngularVelocities speeds = _get_angular_velocity(bc).value_or(AngularVelocities{unavailable, unavailable});

        std::cout 
            << "p=" << p_a << ' ' 
            << "v=" << v_a << ' ' 
            << "e=" << e_a << ' ' 
            << "ed=" << ed_a << ' ' 
            << "g=" << g_a << std::endl;

        std::cout << "own_angular_velocity=" << speeds.spin << ' ' << "angular_velocity=" << speeds.orbital << std::endl;

        if (!debug_csv_.is_open()) {
            debug_csv_.open("debug_log.csv");
            debug_csv_ << "step,p,v,e,ed,g,own_angular_velocity,angular_velocity\n";
        }
        debug_csv_ << step_counter_ << ','
                << p_a << ','
                << v_a << ','
                << e_a << ','
                << ed_a << ','
                << g_a << ','
                << speeds.spin << ','
                << speeds.orbital << '\n';
        debug_csv_.flush();
        step_counter_++;
    }

    std::map<std::string, Planet> next_planets;
    for (const auto& [name, planet] : planets_) {
        if (planet.m == 0.0) continue;
        Planet next = planet;
        predict_motion(next, current_forces.planets.at(name), time_step_);
        next_planets.emplace(name, next);
    }

    std::vector<Particle> next_particles(p_.size());
    #pragma omp parallel for
    for (std::size_t i = 0; i < p_.size(); i++) {
        next_particles[i] = p_[i];
        predict_motion(next_particles[i], current_forces.total(i), time_step_);
    }

    const Forces next_forces = _calc_forces(next_particles, next_planets);

    for (auto& [name, planet] : next_planets) {
        finish_motion(planet, planets_.at(name), next_forces.planets.at(name), time_step_);
    }

    #pragma omp parallel for
    for (std::size_t i = 0; i < p_.size(); i++) {
        finish_motion(next_particles[i], p_[i], next_forces.total(i), time_step_);
    }

    if (handle_collisions_ && !planets_.empty()) {
        std::tie(planets_, p_) = collisions_solver.handle_collisions(
            planets_, next_planets, p_, next_particles);
    }
    else {
        planets_ = std::move(next_planets);
        p_ = std::move(next_particles);
    }
}

Frame Model::get_frame() {
    Frame frame;

    frame.particle_r = p_r_;

    for (const std::pair<const std::string, Planet>& p : planets_) {
        frame.planets.push_back(
            { 
                p.second.pos / scale_, 
                p.second.r / scale_ 
            }
        );
    }

    glm::dvec2 bc = _get_barycenter();
    frame.angular_velocities = _get_angular_velocity(bc);

    for (int i = 0; i < p_.size(); i++) {
        glm::dvec2 r = p_[i].pos - bc;
        glm::dvec2 r0 = initial_p_[i].pos - initial_bc_;

        // TODO: визуальное усиление деформаций (нужно посчитать угол поворота относительно init)
        frame.particles.push_back(
            { ((r0 + 1.0 * (r - r0)) * planet_scale_ + bc) / scale_, p_[i].color }
        );
    }

    return frame;
}
