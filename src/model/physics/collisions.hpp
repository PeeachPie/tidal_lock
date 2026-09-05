#include <string>
#include <utility>
#include <map>
#include <vector>
#include <glm/glm.hpp>

#include "particle.hpp"
#include "constants.hpp"

class CollisionsSolver {
public:
    std::pair<std::map<std::string, Planet>, std::vector<Particle>> 
    handle_collisions(
        const std::map<std::string, Planet> &prev_pl,
        const std::map<std::string, Planet> &cur_pl,
        const std::vector<Particle> &prev_p,
        const std::vector<Particle> &cur_p
    );
};