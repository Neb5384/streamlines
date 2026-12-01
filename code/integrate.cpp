#include <vector>
#include <array>

#include "interpolate.cpp"
#include "locate.cpp"

std::array<int,2> Rugne_Kutta_4(long long x, long long y, const std::vector<std::vector<float>>& u, const std::vector<std::vector<float>>& v, float dist = 1.0f, float delta_t){

    std::array<int,2> cell_pos = find_cell(x, y, dist);
    float alpha = x - cell_pos[0] * dist;
    float beta = y - cell_pos[1] * dist;
    std::array<std::array<float, 4>, 4> psis = surrounding_psis(cell_pos[0], cell_pos[1], u, v);
    std::array<float, 2> p = interpolate_streamfunc(alpha, beta, psis, dist);
    long long x_p = x + delta_t * p[0];
    long long y_p = y + delta_t * p[1];

}