#include <vector>
#include <array>

#include "interpolate.cpp"
#include "locate.cpp"

std::array<long long,2> Rugne_Kutta_4(long long x, long long y, const std::vector<std::vector<float>>& u, const std::vector<std::vector<float>>& v, float dist = 1.0f, float delta_t){

    float x_slopes[4];
    float y_slopes[4];


    std::array<int,2> last_cell_pos;
    std::array<std::array<float, 4>, 4> psis;

    for (int i = 0; i < 4; i ++){

        switch(i){
            //at which point we get the slopes for each RK substep
            case 0:
                break;
            case 1:
            case 2:
                x += x_slopes[i-1] * delta_t / 2;
                y += y_slopes[i-1] * delta_t / 2;
                break;
            case 3:
                x += x_slopes[i-1] * delta_t;
                y += y_slopes[i-1] * delta_t;
                break;
        };

        std::array<int,2> cell_pos = find_cell(x, y, dist);
        if (cell_pos != last_cell_pos){
            std::array<std::array<float, 4>, 4> psis = surrounding_psis(cell_pos[0], cell_pos[1], u, v);
            last_cell_pos = cell_pos;
        };

        float alpha = x - cell_pos[0] * dist;
        float beta = y - cell_pos[1] * dist;

        std::array<float, 2> p = interpolate_streamfunc(alpha, beta, psis, dist);

        x_slopes[i] = p[0];
        y_slopes[i] = p[1];
    };

    x += (x_slopes[0] + 2 * x_slopes[1] + 2 * x_slopes[2] + x_slopes[3]) / 6 * delta_t;
    y += (y_slopes[0] + 2 * y_slopes[1] + 2 * y_slopes[2] + y_slopes[3]) / 6 * delta_t;

    return std::array<long long,2> {x,y};
}

