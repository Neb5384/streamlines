#include <array>
#include <stdexcept>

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
    //only guarantees C0 continuity (tradeoff for 0 divergence)
    return (t * (t * 3 * w[0] + 2 * w[1]) + w[2]) / dist;
}

std::array<float, 2> interpolate_streamfunc(float alpha, float beta, const std::array<std::array<float, 4>, 4>& psis, float dist = 1.0f){
    //bicubic interpolation, C0 continuity and no divergence, takes streamFunction grid values (4x4),  and returns velocity .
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
    if ( cell_pos_x <= 0 || cell_pos_y <= 0 || cell_pos_x >= u.size() -2 || cell_pos_y >= u.size() -2 ) {
        throw std::invalid_argument( "cell position does not respect padding" );
    }
    
    std::array<std::array<float, 3>, 4> sub_u;
    std::array<std::array<float, 4>, 3> sub_v;

    for (int x = 0; x < 4; x++){
        for (int y = 0; y < 3; y++){
            sub_u[x][y] = u[x -1 +cell_pos_x][y -1 +cell_pos_y];
            sub_v[y][x] = v[y -1 +cell_pos_y][x -1 +cell_pos_x];    //x and y are called wrong, but this lets write sub_u and sub_v in a single loop accomodating the assimetry (just an indexing trick)
        }
    }

    return psis_from_velocity(sub_u, sub_v, dist);
}


