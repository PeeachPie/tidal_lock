#include <collisions.hpp>

std::pair<std::map<std::string, Planet>, std::vector<Particle>>
CollisionsSolver::handle_collisions(
    const std::map<std::string, Planet> &prev_pl,
    const std::map<std::string, Planet> &cur_pl,
    const std::vector<Particle> &prev_p,
    const std::vector<Particle> &cur_p
) {
    std::vector<Particle> p(prev_p.size());
    // TODO: учитывать воздействие частиц на планету
    // TODO: смешанный удар (свойства упругого и неупругого в завис. от коэф.)
    // TODO: сейчас для каждой частицы учитывается только последняя обработанная планета -> учитывать ближайшую (можно учитывать несколько столкновений: брать ближайшее столкновение, пока D >= 0)
    for (auto pl: prev_pl) {
        glm::dvec2 delta_pl = cur_pl.at(pl.first).pos - prev_pl.at(pl.first).pos;

        for (int i = 0; i < prev_p.size(); i++) {
            glm::dvec2 delta_p = cur_p[i].pos - prev_p[i].pos;

            double delta_x = delta_p.x - delta_pl.x;
            double delta_y = delta_p.y - delta_pl.y;
            double x = prev_p[i].pos.x - prev_pl.at(pl.first).pos.x;
            double y = prev_p[i].pos.y - prev_pl.at(pl.first).pos.y;

            double a = delta_x * delta_x + delta_y * delta_y;
            double b = 2.0 * (x * delta_x + y * delta_y);
            double c = x * x + y * y - prev_pl.at(pl.first).r * prev_pl.at(pl.first).r;

            double D = b * b - 4.0 * a * c;

            double t = INF;

            if (D >= 0 && a != 0.0) {
                double sqrtD = std::sqrt(D);
                double t1 = (-b + sqrtD) / (2.0 * a);
                double t2 = (-b - sqrtD) / (2.0 * a);

                if (t1 >= 0.0 && t1 <= 1.0) {
                    t = t1;
                }
                if (t2 >= 0.0 && t2 <= 1.0) {
                    t = std::fmin(t, t2);
                }
            }

            if (t != INF) {
                glm::dvec2 c_pl_pos = prev_pl.at(pl.first).pos + t * delta_pl;
                glm::dvec2 c_p_pos  = prev_p[i].pos + t * delta_p;
                glm::dvec2 n = glm::normalize(c_pl_pos - c_p_pos);

                glm::dvec2 rel_delta = {delta_x, delta_y};
                glm::dvec2 rel_remaining = rel_delta * (1.0 - t);
                glm::dvec2 rel_remaining_reflected = rel_remaining - 2.0 * glm::dot(rel_remaining, n) * n;
                glm::dvec2 new_pos = c_p_pos + delta_pl * (1.0 - t) + rel_remaining_reflected;

                glm::dvec2 rel_v = cur_p[i].v - cur_pl.at(pl.first).v;
                glm::dvec2 rel_v_reflected = rel_v - 2.0 * glm::dot(rel_v, n) * n;
                glm::dvec2 new_v = rel_v_reflected + cur_pl.at(pl.first).v;

                p[i] = { new_pos, prev_p[i].m, new_v, glm::dvec2(0) };
                p[i].color = cur_p[i].color;
            }
            else {
                p[i] = cur_p[i];
            }
        }
    }

    return {
        cur_pl,
        p
    };
}
