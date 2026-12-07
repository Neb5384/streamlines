#include <array>
#include "structs.h"

std::array<int, 2> find_cell(float x_pos, float y_pos, int domain_start_x, int domain_start_y, float dist = 1.0f){
    //find the cell to which a position belongs
    int cell_x = static_cast<int>(std::floor(x_pos / dist)) - domain_start_x -1;
    int cell_y = static_cast<int>(std::floor(y_pos / dist)) - domain_start_y -1;
    return std::array<int, 2>{cell_x, cell_y};
}

std::array<ParticleState, 2> check_domain(float x_pos, float y_pos, const std::array<int,4> domain, int grid_size_x, int grid_size_y, float dist = 1.0f, int border = 1, int ghost_cells = 1){
    //check if the particle is in the right domain, or if it needs to be moved and how.
    //it has a state for x and a separate state for y, only for the rare case of diagonal movement.

    int padding = border + ghost_cells;
    std::array<int,2> cell = find_cell(x_pos, y_pos, 0, 0, dist);

    ParticleState particlestatex;
    ParticleState particlestatey; 

    if(cell[0] - padding < domain[0]){  //if outside of domain on the left
        if(cell[0] - padding < 0){  //if we are on the ghost cell that is at the very border
            return {ParticleState::terminate, ParticleState::terminate};    
        }else{
            particlestatex = ParticleState::outside_left;
        }
    }else if(cell[0] + padding > domain[1]){//if outside of domain on the right
        if(cell[0] + padding > grid_size_x - 1){
            return {ParticleState::terminate, ParticleState::terminate};
        }else{
            particlestatex = ParticleState::outside_right;
        }
    }else{                  //if inside the domain (x-axis only)
        particlestatex = ParticleState::inside;
    }

    if(cell[1] - padding < domain[2]){
        if(cell[1] - padding < 0){
            return {ParticleState::terminate, ParticleState::terminate};
        }else{
            particlestatey = ParticleState::outside_down;
        }
    }else if(cell[1] + padding > domain[3]){
        if(cell[1] + padding > grid_size_y - 1){
            return {ParticleState::terminate, ParticleState::terminate};
        }else{
            particlestatey = ParticleState::outside_up;
        }
    }else{
        particlestatey = ParticleState::inside;
    }

    return {particlestatex, particlestatey};
}