#pragma once

#include <vector>


struct Streamline{
    int id;
    int section;
    std::vector<double> points;
};

enum class ParticleState {
    inside, // in the domain
    terminate, // outside the whole grid
    outside_left, //outside the domain, but on what side is the next domain
    outside_right,
    outside_down,
    outside_up,
    };
