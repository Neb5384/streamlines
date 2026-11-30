#include <array>


std::array<float, 4> catmull_rom_weights(const float p[4]){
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
    float hor_p[4];
    float ver_p[4];
    for (int i = 0; i < 4; i++){
        std::array<float, 4> weights = catmull_rom_weights(psis[i].data());

        hor_p[i] = catmull_rom_deriv(beta, weights, dist);
        ver_p[i] = catmull_rom(beta, weights); 
    };

    float u = catmull_rom(alpha, catmull_rom_weights(hor_p));
    float v = - catmull_rom_deriv(alpha, catmull_rom_weights(ver_p), dist);

    return std::array<float, 2> {u,v};
}


std::array<std::array<float, 4>, 4> psis_from_velocity(const float u[4][3], const float v[3][4], float dist = 1.0f){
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


