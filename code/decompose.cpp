#include <vector>
#include <array>
#include <cmath>

# include "structs.h"


std::vector<std::array<int,4>> decompose_cartesian_block(int rank, int sub_x, int sub_y, int size_x, int size_y, int border = 1, int ghost_cells = 1){
    //subdivides into sub_x on x axis and sub_y on y axis = sub_x * sub_y domains.
    //the border is needed for cubic interpolation
    //the ghost cell is needed to go from one domain to the other
    //returns left, right, bottom, top indices.

    int padding = border + ghost_cells;

    int effective_size_x = size_x - padding * 2;
    int effective_size_y = size_y - padding * 2;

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
