#include <iostream>

#include "integrate.cpp"
#include "dataloader.cpp"

//not actual foolproof tests, more like a playground to check things.

void interpolation_test() {
    //testing interpolation function
    std::array<std::array<float, 3>, 4> u = {{
    {1, 1, 1},
    {1, 1, 1},
    {1, 1, 1},
    {1, 1, 1}
    }};

    std::array<std::array<float, 4>, 3> v = {{
    {0, 0, 0, 0},
    {1, 1, 1, 1},
    {2, 2, 2, 2}
    }};

    std::array<std::array<float, 4>, 4> psis = psis_from_velocity(u,v,5.0);

    std::array<float, 2> velocity = interpolate_streamfunc(0.5, 0.5, psis,5.0);

    std::cout << "u: " << velocity[0] << "  v: " << velocity[1] << "\n";

}

void integration_test() {
    //testing RK-4
    double x = 1.5;
    double y = 1.5;

    std::vector<std::vector<float>> u_field = {{
    {1, 1, 1, 1},
    {1, 1, 1, 1},
    {1, 1, 1, 1},
    {1, 1, 1, 1},
    {1, 1, 1, 1}
    }};

    std::vector<std::vector<float>> v_field = {{
    {0, 0, 0, 0, 0},
    {1, 1, 1, 1, 1},
    {2, 2, 2, 2, 2},
    {3, 3, 3, 3, 3},
    }};
    std::array<double, 2> pos = Rugne_Kutta_4(x, y, u_field, v_field, 0.3);

    std::cout << "x: " << pos[0] << "  y: " << pos[1] << "\n";

}

void dataloading_test() {
    //testing data loading from vti file
    std::string cells_path = "../VonKarman/re20/cells.vti";

    std::array<int, 2> dimensions = get_data_dimensions(cells_path);
    std::cout << "width: " << dimensions[0] << "  height: " << dimensions[1] << "\n";


    std::string u_path = "../VonKarman/re20/faces_x.vti"; 
    std::string v_path = "../VonKarman/re20/faces_y.vti"; 

    std::array<int, 2> u_dimensions = get_data_dimensions(u_path);
    std::cout << "u_width: " << u_dimensions[0] << "  u_height: " << u_dimensions[1] << "\n";


    std::vector<std::vector<float>> subgrid_u = load_data(u_path,0,100,0,100);
    std::cout << "u[0][0]: " << subgrid_u[0][0] << "  u[100][100]: " << subgrid_u[100][100] << "\n";

    std::vector<std::vector<float>> subgrid_v = load_data(v_path,0,100,0,100);
    std::cout << "v[0][0]: " << subgrid_v[0][0] << "  v[100][100]: " << subgrid_v[100][100] << "\n";
}


int main(int argc, char *argv []) {
    interpolation_test();
    integration_test();
    dataloading_test();
}

