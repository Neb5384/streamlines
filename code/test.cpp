#include <iostream>

#include "interpolate.cpp"



void interpolation_test() {
    float u[4][3] = {
    {1, 1, 1},
    {1, 1, 1},
    {1, 1, 1},
    {1, 1, 1}
    };

    float v[3][4] = {
    {0, 0, 0, 0},
    {1, 1, 1, 1},
    {2, 2, 2, 2}
    };

    std::array<std::array<float, 4>, 4> psis = psis_from_velocity(u,v,5.0);

    std::array<float, 2> velocity = interpolate_streamfunc(0.5, 0.5, psis,5.0);

    std::cout << "u: " << velocity[0] << "  v: " << velocity[1] << "\n";
}

int main(int argc, char *argv []) {
    interpolation_test();
}

