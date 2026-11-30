#include <array>


float catmull_rom(float t, float p[4]){
    //cubic-hermite that forces the tangent to be the slope between previous and next point
    // guarantees C1 continuity on the edges
    float a = -0.5 * p[0] +1.5 * p[1] -1.5 * p[2] +0.5 * p[3];
    float b = +1.0 * p[0] -2.5 * p[1] +2.0 * p[2] -0.5 * p[3];
    float c = -0.5 * p[0]             +0.5 * p[2]            ;
    float d =             +1.0 * p[1]                        ;
    return t * (t * (t * a + b) + c) + d;
}

float catmull_rom_deriv(float t, float p[4], float dist = 1.0){
    // derivative of the interpolation
    //only guarantees C0 continuity (tradeoff for 0 divergence)
    float a = -0.5 * p[0] +1.5 * p[1] -1.5 * p[2] +0.5 * p[3];
    float b = +1.0 * p[0] -2.5 * p[1] +2.0 * p[2] -0.5 * p[3];
    float c = -0.5 * p[0]             +0.5 * p[2]            ;
    return (t * (t * 3 * a + 2 * b) + c) / dist;
}

std::array<float, 2> interpolate_streamfunc(float alpha, float beta, std::array<std::array<float, 4>, 4> psis, float dist = 1.0){
    //bicubic interpolation, C0 continuity and no divergence, takes streamFunction grid values (4x4) and returns velocity array (2).
    float hor_p[4];
    float ver_p[4];
    for (int i = 0; i < 4; i++){
        float psis_col[4];   //relevant column
        for (int j = 0; j < 4; j++){
            psis_col[j] = psis[j][i];
        };

        hor_p[i] = catmull_rom(alpha, psis_col);
        ver_p[i] = catmull_rom(beta, psis[i].data()); 
    };

    float u = catmull_rom_deriv(beta, hor_p, dist);
    float v = - catmull_rom_deriv(alpha, ver_p, dist);

    return std::array<float, 2> {u,v};
}


std::array<std::array<float, 4>, 4> psis_from_velocity(float u[4][3], float v[3][4], float dist = 1.0){
    //gives a continuous psi field by discretising on u and v. (u = dpsi / dy, v =  - dpsi / dx)
    //this assumes a MAC grid with equal spacing on both axes. d is the spacing length.
    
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


