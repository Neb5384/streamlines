#include <iostream>

#include "integrate.cpp"
#include "dataloader.cpp"
#include "decompose.cpp"
#include "seed.cpp"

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

    float spacing = get_data_spacing(cells_path);
    std::cout << "spacing: " << spacing << "\n";


    std::string u_path = "../VonKarman/re20/faces_x.vti"; 
    std::string v_path = "../VonKarman/re20/faces_y.vti"; 

    std::array<int, 2> u_dimensions = get_data_dimensions(u_path);
    std::cout << "u_width: " << u_dimensions[0] << "  u_height: " << u_dimensions[1] << "\n";


    std::vector<std::vector<double>> subgrid_u = load_data(u_path,0,100,0,100);
    std::cout << "u[0][0]: " << subgrid_u[0][0] << "  u[100][100]: " << subgrid_u[100][100] << "\n";

    std::vector<std::vector<double>> subgrid_v = load_data(v_path,0,100,0,100);
    std::cout << "v[0][0]: " << subgrid_v[0][0] << "  v[100][100]: " << subgrid_v[100][100] << "\n";

    float max_u = get_max_data_value(u_path);
    std::cout << "max u: " << max_u << "\n";

    float max_v = get_max_data_value(v_path);
    std::cout << "max u: " << max_v << "\n";

    
}

void decomposing_test() {
    //testing domain decomposers

    std::vector<std::array<int,4>> subdomains = decompose_cartesian_block(0,3,2,2048,1024);
    std::cout << "sub_left: " << subdomains[0][0] << "  sub_right: " << subdomains[0][1] << "  sub_bottom: " << subdomains[0][2] << "  sub_top: " << subdomains[0][3] << "\n";

    std::array<int,2> rankidx = get_rank_idx_cartesian_block(ParticleState::outside_right, ParticleState::outside_down, 0, 3);
    std::cout << "new rank: " << rankidx[0] << "\n";
}

void seeding_test() {
    //testing if seedings
    std::vector<std::array<int,4>> subdomains = decompose_cartesian_block(0,3,2,2048,1024);
    std::vector<std::array<double,2>> seeds = per_process_seeding(subdomains,1,4,50);
    std::cout << "first seed: " << seeds[0][0] << ", " << seeds[0][1] << "\n";
    std::cout << "last seed: " << seeds[12][0] << ", " << seeds[12][1] << "\n";
}

void domain_check_test() {
    std::vector<std::array<int,4>> subdomains = decompose_cartesian_block(0,3,2,2048,1024);
    std::array<int,2> cell = {subdomains[0][1] - 1,subdomains[0][3] - 1}; //inside a diagonal ghost block
    std::array<ParticleState, 2> particlestate = check_domain(subdomains[0], cell, 2048, 1024);
    std::cout << "particle state x: " << static_cast<int>(particlestate[0]) << "  particle state y: " <<  static_cast<int>(particlestate[1]) << "\n";
    std::array<ParticleState, 2> particlestate2 = check_domain(subdomains[0], {0,subdomains[0][3] - 2}, 2048, 1024);
    std::cout << "particle state x: " << static_cast<int>(particlestate2[0]) << "  particle state y: " <<  static_cast<int>(particlestate2[1]) << "\n";
    std::array<ParticleState, 2> particlestate3 = check_domain(subdomains[0], {2,subdomains[0][3] - 2}, 2048, 1024);
    std::cout << "particle state x: " << static_cast<int>(particlestate3[0]) << "  particle state y: " <<  static_cast<int>(particlestate3[1]) << "\n";
}



int main(int argc, char *argv []) {
    interpolation_test();
    integration_test();
    dataloading_test();
    decomposing_test();
    seeding_test();
    domain_check_test();
}

