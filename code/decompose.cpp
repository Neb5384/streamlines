#include <vector>
#include <array>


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
    int right = ((subcell_x + 1) * effective_size_x) / sub_x + 2 * padding;
    int bottom = (subcell_y * effective_size_y) / sub_y;
    int top = ((subcell_y + 1) * effective_size_y) / sub_y + 2 * padding;

    return std::vector<std::array<int,4>>{{left,right,bottom,top}};
}

std::vector<std::array<int,4>> decompose_cartesian_block_auto(int rank, int world_size, int size_x, int size_y, int border = 1, int ghost_cells = 1){
    //automatically subdivides the most equitably possible for a given world size.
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

    return decompose_cartesian_block(rank,sub_x,sub_y,size_x,size_y,border,ghost_cells);
}