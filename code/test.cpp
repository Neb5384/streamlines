#include <iostream>

//#include "interpolate.cpp"
#include "integrate.cpp"



void interpolation_test() {
    //testing interpolation function
    std::array<std::array<float, 3>, 4> u = {{
    {1, 1, 1},
    {1, 1, 1},
    {1, 1, 1},
    {1, 1, 1}
    }};

    std::array<std::array<float, 4>, 3> v = {{
    {0, 0, 0, 0},
    {1, 1, 1, 1},
    {2, 2, 2, 2}
    }};

    std::array<std::array<float, 4>, 4> psis = psis_from_velocity(u,v,5.0);

    std::array<float, 2> velocity = interpolate_streamfunc(0.5, 0.5, psis,5.0);

    std::cout << "u: " << velocity[0] << "  v: " << velocity[1] << "\n";

    //testing RK-4
    double x = 1.5;
    double y = 1.5;

    std::vector<std::vector<float>> u_field = {{
    {1, 1, 1, 1},
    {1, 1, 1, 1},
    {1, 1, 1, 1},
    {1, 1, 1, 1},
    {1, 1, 1, 1}
    }};

    std::vector<std::vector<float>> v_field = {{
    {0, 0, 0, 0, 0},
    {1, 1, 1, 1, 1},
    {2, 2, 2, 2, 2},
    {3, 3, 3, 3, 3},
    }};
    std::array<double, 2> pos = Rugne_Kutta_4(x, y, u_field, v_field, 0.3);

    std::cout << "x: " << pos[0] << "  y: " << pos[1] << "\n";

}

int main(int argc, char *argv []) {
    interpolation_test();
}

