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


std::vector<std::array<int,4>> decompose_block_cyclic(int rank, int world_size, int sub_x, int sub_y, int block_sub_x, int block_sub_y, int effective_size_x, int effective_size_y, int padding){
    //little blocks dealt out with round-robin on each axis.
    //absolutely destroys locality (much more transfers)
    //however, the laods should be probalistically greatly balanced.
    //block_sub_x and block_sub_y are the subdivisions inside of a block.
    std::vector<std::array<int,4>> subdomains;
    int start_x = rank % block_sub_x;
    int start_y = rank / block_sub_x;

    for (int subcell_y = start_y; subcell_y < sub_y; subcell_y += block_sub_y){
        for (int subcell_x = start_x; subcell_x < sub_x; subcell_x += block_sub_x){
  
            int left = (subcell_x * effective_size_x) / sub_x;  // + padding - padding
            int right = ((subcell_x + 1) * effective_size_x) / sub_x + 2 * padding -1;  //so the range is inclusive
            int bottom = (subcell_y * effective_size_y) / sub_y;
            int top = ((subcell_y + 1) * effective_size_y) / sub_y + 2 * padding -1;

            subdomains.push_back(std::array<int,4>{left,right,bottom,top});
        }
    }
    return subdomains;
}

std::array<int,2> get_rank_idx_block_cyclic(ParticleState particlestatex, ParticleState particlestatey, int current_rank, int world_size, int current_subdomain, int sub_x, int sub_y, int block_sub_x, int block_sub_y){
    //get the rank and the subdomain index of a particle moving between subdomains for a block-cyclic decomposition.
    //index into block cells and subcells for easier calculations (with wraparound and to not care about x_size)
    //recalculate x_size for the block cell and subcell we've fallen into, and get rank and subdomain. easy (no)

    int sub_cell_x = current_rank % block_sub_x;    //sub cell is the cell inside of a block, determines the rank.
    int sub_cell_y = current_rank / block_sub_x;
    int x_size = sub_x / block_sub_x;   //how many times does our rank repeat on x before advancing on y.
    if(sub_x % block_sub_x > sub_cell_x){x_size += 1;}   //adjustement for the first ranks when they are repeated one more time
    int block_cell_x = current_subdomain % x_size;  //block cell is the cell where the block is in, determines the subdomain.
    int block_cell_y = current_subdomain / x_size;


    if (particlestatex == ParticleState::outside_left){
        if (sub_cell_x == 0){
            block_cell_x -= 1; //if we're on the left of the block and go left,we change block
            sub_cell_x = block_sub_x -1;  // -1 but wrap around
        }
        else {
            sub_cell_x -= 1;
        }
    }else if (particlestatex == ParticleState::outside_right){
        if (sub_cell_x == block_sub_x -1){
            block_cell_x += 1;
            sub_cell_x = 0;     //wrap around
        }
        else {
            sub_cell_x += 1;
        }
    }
    if (particlestatey == ParticleState::outside_down){
        if (sub_cell_y == 0){
            block_cell_y -= 1;
            sub_cell_y = block_sub_y -1;    
        }
        else {
           sub_cell_y -= 1;
        }
    }else if (particlestatey == ParticleState::outside_up){
        if (sub_cell_y == block_sub_y -1){
            block_cell_y += 1;
            sub_cell_y = 0;     //wrap around
        }
        else {
            sub_cell_y += 1;
        }
    }

    int rank = sub_cell_x + sub_cell_y * block_sub_x;

    x_size = sub_x / block_sub_x;   //re-calculate x size as it can change depending on rank (I know this is weird but didnt find better)
    if(sub_x % block_sub_x > sub_cell_x){x_size += 1;} 
    int subdomain = block_cell_y * x_size + block_cell_x;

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

    }else if (decomposition == "xstrips"){
        subdivisions =  std::array<int,2>{1, world_size}; // because strip decomposition is just the 1D case of cartesian blocks.
        return decompose_cartesian_block(rank, subdivisions[0], subdivisions[1], effective_size_x, effective_size_y, padding);

    }else if (decomposition == "ystrips"){
        subdivisions =  std::array<int,2>{world_size,1};
        return decompose_cartesian_block(rank, subdivisions[0], subdivisions[1], effective_size_x, effective_size_y, padding);

    }else if (decomposition == "zorder"){
        int morton_depth_x = 5; //block size is defined here because I don't know where else to put it
        int morton_depth_y = 4;
        subdivisions = {(1 << morton_depth_x),(1 << morton_depth_y)};
        return decompose_z_order_curve(rank, world_size, morton_depth_x, morton_depth_y, effective_size_x, effective_size_y, padding);

    }else if (decomposition == "cyclic"){
        int sub_x = 64;
        int sub_y = 32; //defines block size, again.
        subdivisions =  best_cartesian_blcok_subdivision(world_size); // these are the subdivisions that subdivide the ranks, not to confuse (there are two different subdivisions for block-cyclic)
        return decompose_block_cyclic(rank, world_size, sub_x, sub_y, subdivisions[0], subdivisions[1], effective_size_x, effective_size_y, padding);
        
    }else{
        throw std::invalid_argument("decompose must take cartesian, zorder, cyclic, xstrips or ystrips as decomposition");
    }
}


std::array<int,2> get_rank_idx(std::string decomposition, ParticleState particlestatex, ParticleState particlestatey, int current_rank, int world_size, int current_subdomain, int sub_x, int sub_y){
    //general get rank and index. choses for the particular decomposition.
    if(decomposition == "cartesian" or decomposition == "xstrips" or decomposition == "ystrips"){;
        return get_rank_idx_cartesian_block(particlestatex, particlestatey, current_rank, sub_x);
    }else if (decomposition == "zorder"){
        return get_rank_idx_z_order_curve(particlestatex, particlestatey, current_rank, world_size, current_subdomain, sub_x, sub_y);
    }else if (decomposition == "cyclic"){
        int big_sub_x = 64;
        int big_sub_y = 32; //defines block size, again.
        return get_rank_idx_block_cyclic(particlestatex, particlestatey, current_rank, world_size, current_subdomain, big_sub_x, big_sub_y, sub_x, sub_y);   // I tried to make this not confusing..
    }else{
        throw std::invalid_argument("decompose must take cartesian, zorder, cyclic, xstrips or ystrips as decomposition");
    }
}
