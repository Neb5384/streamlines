#include <array>

std::array<int, 2> find_cell(float x_pos, float y_pos, float dist = 1.0f){
    //find the cell to which a position belongs
    int cell_x = static_cast<int>(x_pos / dist);
    int cell_y = static_cast<int>(y_pos / dist);
    return std::array<int, 2>{cell_x, cell_y};
}
