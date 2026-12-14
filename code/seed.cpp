#include <vector>
#include <array>
#include <random>

#include "structs.h"


std::vector<std::vector<StreamSeed>> per_process_seeding(const std::vector<std::array<int,4>> sub_domains, int run, int rank, int world_size, int total_seeds, int padding = 2, float dist = 1.0){
    //distribute total seeds equally across processes, geometrically randomly inside a process, aligned to a cell.

    std::srand(run * world_size + rank); //use run and rank as seed

    int num_seeds = total_seeds / world_size;
    int rest = total_seeds % world_size;
    if(rank < rest){
        num_seeds += 1; //give the rest of the seeds that cannot be subdivided to the first ranks
    };
    int id_base = rank * (total_seeds / world_size) + std::min(rank, rest); //rank times seeds per rank plus the extra seeds in the first ranks (all previous ranks until we filled rest)

    std::vector<std::vector<StreamSeed>> streamline_seeds(sub_domains.size());

    for (int i = 0; i < num_seeds; i++){
        int sub_domain = std::rand() % sub_domains.size();
        double pos_x = (sub_domains[sub_domain][0] + padding + std::rand() % (sub_domains[sub_domain][1] - sub_domains[sub_domain][0] - 2 * padding)) * dist + 0.5 * dist;
        double pos_y = (sub_domains[sub_domain][2] + padding + std::rand() % (sub_domains[sub_domain][3] - sub_domains[sub_domain][2] - 2 * padding)) * dist + 0.5 * dist;

        streamline_seeds[sub_domain].push_back(StreamSeed{-1, id_base + i, 0, 0, {pos_x, pos_y}});
        streamline_seeds[sub_domain].push_back(StreamSeed{-1, id_base + i, -1, 0, {pos_x, pos_y}});    //2nd streamline starting from the same point, but going backwards.
    };

    return streamline_seeds;
}



