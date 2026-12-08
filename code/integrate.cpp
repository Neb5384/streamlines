#include <vector>
#include <array>
#include <stdexcept>

#include "interpolate.cpp"
#include "locate_check.cpp"

std::array<double,2> Rugne_Kutta_4(double x, double y, bool direction, float domain_start_x, float domain_start_y, const std::vector<std::vector<float>>& u, const std::vector<std::vector<float>>& v,float delta_t, float dist = 1.0f, int exclusion_ring = 1){
    //advects with rugne-kutta 4. at each point, builds a psi field if necessary (moved cell), interpolates and gets velocity.
    //bool direction: True if Forward, False if Backward.

    float x_slopes[4];
    float y_slopes[4];

    int direction_mult = direction ? 1 : -1;    //invert the slope if going backwards

    std::array<int,2> last_cell_pos{-1, -1};
    std::array<std::array<float, 4>, 4> psis;

    double x_n = x;
    double y_n = y;

    for (int i = 0; i < 4; i ++){

        switch(i){
            //at which point we get the slopes for each RK substep
            case 0:
                break;
            case 1:
            case 2:
                x_n = x + x_slopes[i-1] * delta_t / 2;
                y_n = y + y_slopes[i-1] * delta_t / 2;
                break;
            case 3:
                x_n = x + x_slopes[i-1] * delta_t;
                y_n = y + y_slopes[i-1] * delta_t;
                break;
        };

        std::array<int,2> cell_pos = find_cell(x_n, y_n, domain_start_x, domain_start_y, dist);
        if (cell_pos != last_cell_pos){
            try{
                psis = surrounding_psis(cell_pos[0], cell_pos[1], u, v, dist);
            }catch (...){
                throw std::out_of_range(
                    "x_n: " + std::to_string(x_n)
                    + " y_n: " + std::to_string(y_n)
                    + " cell: " + std::to_string(cell_pos[0]) + "," + std::to_string(cell_pos[1])
                    + " u_size: " + std::to_string(u.size()) +","+ std::to_string(u[0].size())
                    + " v_size: " + std::to_string(v.size()) +","+ std::to_string(v[0].size())
                );
            };
            last_cell_pos = cell_pos;
        };

        std::array<int,2> global_cell_pos = find_cell(x_n, y_n, -exclusion_ring, -exclusion_ring, dist);    //to get global cell pos according to original grid.
        float alpha = (x_n - (global_cell_pos[0]) * dist) / dist;
        float beta = (y_n - (global_cell_pos[1]) * dist) / dist;

        std::array<float, 2> p = interpolate_streamfunc(alpha, beta, psis, dist);

        x_slopes[i] = p[0] * direction_mult;
        y_slopes[i] = p[1] * direction_mult;
    };

    x += (x_slopes[0] + 2 * x_slopes[1] + 2 * x_slopes[2] + x_slopes[3]) / 6 * delta_t;
    y += (y_slopes[0] + 2 * y_slopes[1] + 2 * y_slopes[2] + y_slopes[3]) / 6 * delta_t;

    return std::array<double,2> {x,y};
}

