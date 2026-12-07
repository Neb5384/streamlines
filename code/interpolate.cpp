#include <array>
#include <stdexcept>
#include <mpi.h>

std::array<float, 4> catmull_rom_weights(const std::array<float, 4>& p){
    //catmull rom weigths for given points
    //separated so we can use the same weights for the derivative and non derivative versions
    float a = -0.5f * p[0] +1.5f * p[1] -1.5f * p[2] +0.5f * p[3];
    float b = +1.0f * p[0] -2.5f * p[1] +2.0f * p[2] -0.5f * p[3];
    float c = -0.5f * p[0]              +0.5f * p[2]             ;
    float d =              +1.0f * p[1]                          ;

    return std::array<float, 4> {a, b, c, d};
}

float catmull_rom(float t, const std::array<float, 4>& w){
    //cubic-hermite that forces the tangent to be the slope between previous and next point
    // guarantees C1 continuity on the edges
    return t * (t * (t * w[0] + w[1]) + w[2]) + w[3];
}

float catmull_rom_deriv(float t, const std::array<float, 4>& w, float dist = 1.0){
    // derivative of the interpolation
    //only guarantees C0 continuity on the edges (tradeoff for 0 divergence)
    return (t * (t * 3 * w[0] + 2 * w[1]) + w[2]) / dist;
}

std::array<float, 2> interpolate_streamfunc(float alpha, float beta, const std::array<std::array<float, 4>, 4>& psis, float dist = 1.0f){
    //bicubic interpolation, C0 continuity on the edges and no divergence, takes streamFunction grid values (4x4),  and returns velocity .
    std::array<float, 4> hor_p;
    std::array<float, 4> ver_p;
    for (int i = 0; i < 4; i++){
        std::array<float, 4> weights = catmull_rom_weights(psis[i]);

        hor_p[i] = catmull_rom_deriv(beta, weights, dist);
        ver_p[i] = catmull_rom(beta, weights); 
    };

    float u = catmull_rom(alpha, catmull_rom_weights(hor_p));
    float v = - catmull_rom_deriv(alpha, catmull_rom_weights(ver_p), dist);

    return std::array<float, 2> {u,v};
}


std::array<std::array<float, 4>, 4> psis_from_velocity(const std::array<std::array<float, 3>, 4>& u, const std::array<std::array<float, 4>, 3>& v, float dist = 1.0f){
    //gives a psi field by discretising on u and v. (u = dpsi / dy, v =  - dpsi / dx)
    //the discretisation error is order O(delta^2) which matches the catmull rom derivative error.
    //this assumes a divergence free MAC grid with equal spacing on both axes. dist is the cell length.
    
    std::array<std::array<float, 4>, 4> psis = {{}};
    
    for (int x = 0; x < 3; x++){
        psis[x+1][0] = psis[x][0] - v[x][0] * dist;
    }
    for (int x = 0; x < 4; x++){
        for (int y = 0; y < 3; y++){
            psis[x][y+1] = psis [x][y] + u[x][y] * dist;
        }
    }

    return psis;
}

std::array<std::array<float, 4>, 4> surrounding_psis(int cell_pos_x, int cell_pos_y, const std::vector<std::vector<float>>& u, const std::vector<std::vector<float>>& v, float dist = 1.0f){
    //gives the 4 x4 psi field surrounding a cell.
    //this assumes a padding of 1 cell.
    if ( cell_pos_x < 1 || cell_pos_y < 1 || cell_pos_x > v.size() -3 || cell_pos_y > u[0].size() -3 ) { //-3: -1 size to index, -2 to reach +2th border
        throw std::out_of_range( "cell position does not respect padding" );
    }
    
    std::array<std::array<float, 3>, 4> sub_u;
    std::array<std::array<float, 4>, 3> sub_v;

    for (int i = 0; i < 4; i++){
        for (int j = 0; j < 3; j++){
            sub_u[i][j] = u[i -1 +cell_pos_x][j -1 +cell_pos_y];
            sub_v[j][i] = v[j -1 +cell_pos_x][i -1 +cell_pos_y];    // i and j are swapped as the matrix doesnt have the same size (indexing trick to have a single loop)
        }
    }

    return psis_from_velocity(sub_u, sub_v, dist);
}


float find_delta_t(const std::vector<std::vector<std::vector<float>>>& data_u, const std::vector<std::vector<std::vector<float>>>& data_v, float alpha = 0.8, float dist = 1.0){
    //gets the max value over all u and v,
    //delta t is computed so that a single step cannot exceed alpha cell lengths.
    //this function should be called on each rank with each rank's own data.

    float max_value = 0;

    for(int i = 0; i < data_u.size(); i ++){
        for(int x = 0; x < data_u[0].size(); x++){
            for(int y = 0; y < data_u[0][0].size(); y++){
                max_value = std::max(std::abs(data_u[i][x][y]), max_value);
            }
        }
    }

    for(int i = 0; i < data_v.size(); i ++){
        for(int x = 0; x < data_v[0].size(); x++){
            for(int y = 0; y < data_v[0][0].size(); y++){
                max_value = std::max(std::abs(data_v[i][x][y]), max_value);
            }
        }
    }

    float global_max_value;
    MPI_Reduce(&max_value, &global_max_value, 1, MPI_FLOAT, MPI_MAX, 0, MPI_COMM_WORLD);   //reduce to 1 max value on rank 0
    MPI_Bcast(&global_max_value, 1, MPI_FLOAT, 0, MPI_COMM_WORLD);                         // broadcast to all other ranks
    
    return alpha * dist / global_max_value;
}