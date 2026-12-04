#include <vector>
#include <array>
#include <random>

std::vector<std::array<double,2>> per_process_seeding(std::vector<std::array<int,4>> sub_domains, int rank, int world_size, int total_seeds, float dist = 1.0){
    //distribute total seeds equally across processes, geometrically randomly inside a process, aligned to a cell.

    int num_seeds = total_seeds / world_size;
    if(rank < world_size % total_seeds){
        num_seeds += 1;
    };

    std::vector<std::array<double,2>> seeds (num_seeds);

    for (int i = 0; i < num_seeds; i++){
        int sub_domain = std::rand() % sub_domains.size();
        double pos_x = (sub_domains[sub_domain][0] + std::rand() % (sub_domains[sub_domain][1] - sub_domains[sub_domain][0])) * dist + 0.5 * dist;
        double pos_y = (sub_domains[sub_domain][2] + std::rand() % (sub_domains[sub_domain][3] - sub_domains[sub_domain][2])) * dist + 0.5 * dist;

        seeds[i] = {pos_x, pos_y};
    };

    return seeds;
}
