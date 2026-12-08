#include <iostream>
#include <cassert>

#include "integrate.cpp"
#include "dataloader.cpp"
#include "decompose.cpp"
#include "seed.cpp"
#include "reconstruct.cpp"
#include "visualise.cpp"
#include "flatten.cpp"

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
    double x = 2.5;
    double y = 2.5;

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
    std::array<double, 2> pos = Rugne_Kutta_4(x, y, true, 0, 0, u_field, v_field, 0.3);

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

    std::array<int, 2> v_dimensions = get_data_dimensions(v_path);
    std::cout << "v_width: " << v_dimensions[0] << "  v_height: " << v_dimensions[1] << "\n";


    std::vector<std::vector<float>> subgrid_u = load_data(u_path,0,100,0,100);
    std::cout << "u[0][0]: " << subgrid_u[0][0] << "  u[100][100]: " << subgrid_u[100][100] << "\n";

    std::vector<std::vector<float>> subgrid_v = load_data(v_path,0,100,0,100);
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
    std::vector<std::vector<StreamSeed>> seeds = per_process_seeding(subdomains,1,4,50);
    std::cout << "first seed: " << seeds[0][0].position[0] << ", " << seeds[0][0].position[1] << "\n";
    std::cout << "last seed: " << seeds[0][12].position[0] << ", " << seeds[0][12].position[1] << "\n";
}

void domain_check_test() {
    std::vector<std::array<int,4>> subdomains = decompose_cartesian_block(0,3,2,2048,1024);
    std::array<double,2> pos = {subdomains[0][1] + 0.5,subdomains[0][3] + 0.5}; //inside a diagonal ghost block
    std::array<ParticleState, 2> particlestate = check_domain(pos[0], pos[1], subdomains[0], 2048, 1024);
    std::cout << "particle state x: " << static_cast<int>(particlestate[0]) << "  particle state y: " <<  static_cast<int>(particlestate[1]) << "\n";

}

void reconstructing_test() {
    StreamSection streamsection_0 = StreamSection{0,-1,{{0,0},{1,1},{2,2}}};
    StreamSection streamsection_1 = StreamSection{0,0,{{2,2},{3,3},{4,4}}};
    StreamSection streamsection_2 = StreamSection{0,1,{{4,4},{5,5},{6,6}}};

    std::vector<StreamSection> streamsections = {streamsection_1, streamsection_2, streamsection_0};

    std::vector<std::vector<std::array<double, 2>>> reconstructed = reconstruct_lines_from_sections(streamsections,1);

    std::cout << "reconstructed streamline xs" <<  reconstructed[0][0][0] << "," <<  reconstructed[0][1][0] << "," <<  reconstructed[0][2][0] << "," <<  reconstructed[0][3][0] << "," <<  reconstructed[0][4][0] << "," <<  reconstructed[0][5][0] << "," <<  reconstructed[0][6][0] << "\n";
}

void tocurv_test() {
    std::vector<std::vector<std::array<double, 2>>> streamlines = {{{0,1},{1,1}},{{6,7},{8,9},{11,12}}};
    save_to_curv("../out/streamlines.curve",streamlines);
}

void flatten_test() {
    StreamSection streamsection_0 = StreamSection{0,-1,{{0,0},{1,1},{2,2}}};
    StreamSection streamsection_1 = StreamSection{0,0,{{2,2},{3,3},{4,4}}};
    StreamSection streamsection_2 = StreamSection{0,1,{{4,4},{5,5},{6,6}}};

    std::vector<StreamSection> streamsections = {streamsection_0, streamsection_1, streamsection_2};

    auto [metadata, flattened_streamsections] = flatten_streamsections(streamsections);

    std::vector<StreamSection> reconstructed_streamsections = unflatten_streamsections(metadata, flattened_streamsections);


    assert(reconstructed_streamsections[1].points == streamsection_1.points);
    assert(reconstructed_streamsections[1].id == streamsection_1.id);
    assert(reconstructed_streamsections[1].section == streamsection_1.section);
    std::cout << "streamsection flattened and reconstructed succesfully" << "\n";
}

int main(int argc, char *argv []) {
    interpolation_test();
    integration_test();
    dataloading_test();
    decomposing_test();
    seeding_test();
    domain_check_test();
    reconstructing_test();
    tocurv_test();
    flatten_test();
}

