#pragma once

#include <vector>
#include <array>

struct StreamSeed{
    int subdomain;
    int id;
    int section;
    int age;
    std::array<double,2> position;
};

struct StreamSection{
    int id;
    int section;
    int age;
    std::vector<std::array<double,2>> points;

    bool direction() const{
        return section >= 0;
    };
};

StreamSeed new_streamseed_from_section(StreamSection streamsection, int subdomain){
    return StreamSeed{
        subdomain,
        streamsection.id,
        streamsection.section + (streamsection.direction() ? 1 : -1),
        streamsection.age,
        streamsection.points.back()
    };
}

enum class ParticleState {
    inside, // in the domain
    terminate, // outside the whole grid
    outside_left, //outside the domain, but on what side is the next domain
    outside_right,
    outside_down,
    outside_up,
};
