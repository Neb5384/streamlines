#include <vector>
#include <array>
#include <cmath>

#include "structs.h"


std::vector<std::array<int,4>> decompose_cartesian_block(int rank, int sub_x, int sub_y, int effective_size_x, int effective_size_y, int padding){
    //subdivides into sub_x on x axis and sub_y on y axis = sub_x * sub_y domains.
    //the border is needed for cubic interpolation
    //the ghost cell is needed to go from one domain to the other
    //returns left, right, bottom, top indices.

    int subcell_x = rank % sub_x;
    int subcell_y = rank / sub_x;


    int left = (subcell_x * effective_size_x) / sub_x;  // + padding - padding
    int right = ((subcell_x + 1) * effective_size_x) / sub_x + 2 * padding -1;  //so the range is inclusive
    int bottom = (subcell_y * effective_size_y) / sub_y;
    int top = ((subcell_y + 1) * effective_size_y) / sub_y + 2 * padding -1;

    return std::vector<std::array<int,4>>{{left,right,bottom,top}};
}

std::array<int,2> best_cartesian_blcok_subdivision(int world_size){
    //automatically gives subdivision in the most equitable way possible for a given world size.
    //obviously this works badly for prime numbers
    //subdivides x more than y since x has longer size.

    int sub_x;
    int sub_y;

    for(int i = std::sqrt(world_size); i >= 1; i--){
        if (world_size % i == 0){
            sub_y = i;
            sub_x = world_size / i;
            break;
        }
    };

    return {sub_x, sub_y};
}

std::array<int,2> get_rank_idx_cartesian_block(ParticleState particlestatex, ParticleState particlestatey, int current_rank, int sub_x){
    //get the rank and the subdomain index of a particle moving between subdomains for a cartesian block decomposition
    //returns rank, subdomain index

    int rank = current_rank;

    if (particlestatex == ParticleState::outside_left){
        rank -= 1;
    }else if (particlestatex == ParticleState::outside_right){
        rank += 1;
    }

    if (particlestatey == ParticleState::outside_down){
        rank -= sub_x;  //because rank 0 is at the top but cell 0 is at the bottom
    }else if (particlestatey == ParticleState::outside_up){
        rank += sub_x;
    }

    return {rank,0};
}

std::array<int,2> uninterleave_bits(int index){
    //does the mapping from flat to grid
    int grid_x = 0;
    int grid_y = 0;

    int pointer = 0;

    while(index > 0){
        grid_x += (index & 1) << pointer;
        index >>= 1;
        grid_y += (index & 1) << pointer;
        index >>= 1;
        pointer += 1;
    }
    return std::array<int,2>{grid_x, grid_y};
}

int interleave_bits(std::array<int,2> cell){
    //maps from the grid back to the flat index
    int index = 0;

    int pointer = 0;
    while(cell[0] > 0 or cell[1] > 0){
        index += (cell[0] & 1) << pointer;
        cell[0] >>= 1;
        pointer += 1;
        index += (cell[1] & 1) << pointer;
        cell[1] >>=1;
        pointer += 1;
    }
    return index;
}

std::vector<std::array<int,4>> decompose_z_order_curve(int rank, int world_size, int morton_depth_x, int morton_depth_y, int effective_size_x, int effective_size_y, int padding){
    //subdivides by flattening the 2d grid into a 1d array that tries to preserve locality (recursive z).
    //subdivisions are done in order on the array and remapped to the position on the grid.
    //morton depth: basically, how many times we divide in 2 (determines smallest block size)

    int sub_x = pow(2, morton_depth_x);
    int sub_y = pow(2, morton_depth_y);

    std::vector<std::array<int,4>> subdomains;
    int num_blocks = pow(2, morton_depth_x + morton_depth_y);
    int start = (num_blocks * rank) / world_size;
    int stop = (num_blocks * (rank + 1)) / world_size;

    for (int i = start; i < stop; i ++){
        std::array<int,2> cell = uninterleave_bits(i);
        int left = (cell[0] * effective_size_x) / sub_x;  // + padding - padding
        int right = ((cell[0] + 1) * effective_size_x) / sub_x + 2 * padding -1;  //so the range is inclusive
        int bottom = (cell[1] * effective_size_y) / sub_y;
        int top = ((cell[1] + 1) * effective_size_y) / sub_y + 2 * padding -1;
        subdomains.push_back(std::array<int,4>{left,right,bottom,top});
    }
    return subdomains;
}

std::array<int,2> get_rank_idx_z_order_curve(ParticleState particlestatex, ParticleState particlestatey, int current_rank, int world_size, int current_subdomain, int sub_x, int sub_y){
    //get the rank and the subdomain index of a particle moving between subdomains for a z-order decomposition
    //returns rank, subdomain index
    //first, get our cell position and update it accordingly to the particlestate
    //then, reflatten it to a flat index to find to which rank and which subdomain it must go.

    int num_blocks = sub_x * sub_y;

    int global_index = current_subdomain + current_rank * num_blocks / world_size; //global flattened index

    std::array<int,2> cell = uninterleave_bits(global_index);

    if (particlestatex == ParticleState::outside_left){
        cell[0] -= 1;
    }else if (particlestatex == ParticleState::outside_right){
        cell[0] += 1;
    }
    if (particlestatey == ParticleState::outside_down){
        cell[1] -= 1;
    }else if (particlestatey == ParticleState::outside_up){
        cell[1] += 1;
    }

    int next_index = interleave_bits(cell);
    int rank = ((next_index + 1) * world_size - 1) / num_blocks;
    int subdomain = next_index - ((num_blocks * rank) / world_size);

    return {rank,subdomain};
}


std::vector<std::array<int,4>> decompose_block_cyclic(int rank, int world_size, int sub_x, int sub_y, int effective_size_x, int effective_size_y, int padding){
    //little blocks dealt out with round-robin on each axis.
    //absolutely destroys locality (much more transfers)
    //however, the laods should be probalistically greatly balanced.

    int start = rank;
    int stop = sub_x * sub_y;
    int step = world_size;

    std::vector<std::array<int,4>> subdomains;

    for (int i = start; i < stop; i += step){ 
        int subcell_x = i % sub_x;
        int subcell_y = i / sub_x;

        int left = (subcell_x * effective_size_x) / sub_x;  // + padding - padding
        int right = ((subcell_x + 1) * effective_size_x) / sub_x + 2 * padding -1;  //so the range is inclusive
        int bottom = (subcell_y * effective_size_y) / sub_y;
        int top = ((subcell_y + 1) * effective_size_y) / sub_y + 2 * padding -1;

        subdomains.push_back(std::array<int,4>{left,right,bottom,top});
    }

    return subdomains;
}

std::array<int,2> get_rank_idx_block_cyclic(ParticleState particlestatex, ParticleState particlestatey, int current_rank, int world_size, int current_subdomain, int sub_x, int sub_y){
    //get the rank and the subdomain index of a particle moving between subdomains for a block-cyclic decomposition.
    //as simple as finding the current cell, applying the movement
    //re-indexing the cell and finding the corresponding rank and subdomain.

    int index = current_subdomain * world_size + current_rank;

    int cell_x = index % sub_x;
    int cell_y = index / sub_x;

    if (particlestatex == ParticleState::outside_left){
        cell_x -= 1;
    }else if (particlestatex == ParticleState::outside_right){
        cell_x += 1;
    }
    if (particlestatey == ParticleState::outside_down){
        cell_y -= 1;
    }else if (particlestatey == ParticleState::outside_up){
        cell_y += 1;
    }

    int new_index = cell_y * sub_x + cell_x;

    int subdomain = new_index / world_size;
    int rank = new_index % world_size;

    return {rank,subdomain};
}



std::vector<std::array<int,4>> decompose(std::string decomposition, int rank, int world_size, int size_x, int size_y, std::array<int,2>& subdivisions, int border = 1, int ghost_cells = 1){
    //general decompose. choses the decomposition.
    //modifies subdivisions, as it is needed in other functions later

    int padding = border + ghost_cells;

    int effective_size_x = size_x - padding * 2;
    int effective_size_y = size_y - padding * 2;

    if(decomposition == "cartesian"){
        subdivisions = best_cartesian_blcok_subdivision(world_size);
        return decompose_cartesian_block(rank, subdivisions[0], subdivisions[1], effective_size_x, effective_size_y, padding);

    }else if (decomposition == "zorder"){
        int morton_depth_x = 5; //block size is defined here because I don't know where else to put it
        int morton_depth_y = 4;
        subdivisions = {(1 << morton_depth_x),(1 << morton_depth_y)};
        return decompose_z_order_curve(rank, world_size, morton_depth_x, morton_depth_y, effective_size_x, effective_size_y, padding);
        
    }else{
        throw std::invalid_argument("decompose must take cartesian or zorder as decomposition");
    }
}


std::array<int,2> get_rank_idx(std::string decomposition, ParticleState particlestatex, ParticleState particlestatey, int current_rank, int world_size, int current_subdomain, int sub_x, int sub_y){
    //general get rank and index. choses for the particular decomposition.
    if(decomposition == "cartesian"){;
        return get_rank_idx_cartesian_block(particlestatex, particlestatey, current_rank, sub_x);
    }else if (decomposition == "zorder"){
        return get_rank_idx_z_order_curve(particlestatex, particlestatey, current_rank, world_size, current_subdomain, sub_x, sub_y);
    }else{
        throw std::invalid_argument("decompose must take cartesian or zorder as decomposition");
    }
}
