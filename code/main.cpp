#include <iostream>
#include <mpi.h>

#include "structs.h"

#include "decompose.cpp"
#include "seed.cpp"
#include "dataloader.cpp"
#include "integrate.cpp"



int main(int argc, char *argv []) {
    //vars----------------------------------
    std::string root_path = "../VonKarman/";
    std::string re_path = "Re20/";
    std::string cell_path = "cells.vti";
    std::string u_path = "faces_x.vti";
    std::string v_path = "faces_y.vti";

    int num_streamlines = 50;

    float alpha = 0.4;  //max cell-relative advancement in a step
    int max_steps = 5000;

    int exclusion_ring = 1; //for each cell to have all its corresponding faces.
    int border = 1;
    int ghost_cells = 1;


    //MPI init----------------------------------
    MPI_Init(NULL, NULL);

    int world_size;
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    int world_rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);

    MPI_Request requests[world_size];       //initialising requests array to keep track of all the requests we sent
    for(int i = 0; i < world_size; i++){requests[i] = MPI_REQUEST_NULL;};

    //general info getters----------------------
    std::array<int, 2> grid_dimensions = get_data_dimensions(root_path + re_path + cell_path);
    int x_cells = grid_dimensions[0] - 2 * exclusion_ring;
    int y_cells = grid_dimensions[1] - 2 * exclusion_ring;
    float cell_spacing = get_data_spacing(root_path + re_path + cell_path);

    //domain decomposing-----------------------
    std::array<int,2> subdivisions = best_cartesian_blcok_subdivision(world_size);
    std::vector<std::array<int,4>> sub_domains = decompose_cartesian_block(world_rank, subdivisions[0], subdivisions[1], x_cells, y_cells, border, ghost_cells);    

    //seeding----------------------------------
    std::vector<std::vector<StreamSeed>> streamseeds = per_process_seeding(sub_domains, world_rank, world_size, num_streamlines, border + ghost_cells, cell_spacing); //sub_domain > multiple streamseeds

    //data loading-----------------------------
    std::vector<std::vector<std::vector<float>>> data_u(sub_domains.size());    //sub_domain > grid data
    std::vector<std::vector<std::vector<float>>> data_v(sub_domains.size());    //sub_domain > grid data

    for(int i = 0; i < sub_domains.size(); i++){    //load data, block by block
        data_u[i] = load_data(root_path + re_path + u_path, sub_domains[i][0],  sub_domains[i][1] + 1,  sub_domains[i][2] + exclusion_ring, sub_domains[i][3] + exclusion_ring);   //   +1 on x axis to get last cell border
        data_v[i] = load_data(root_path + re_path + v_path, sub_domains[i][0] + exclusion_ring,  sub_domains[i][1] + exclusion_ring,  sub_domains[i][2], sub_domains[i][3] + 1);    //   same logic, other way around     
    };

    //getting delta t---------------------------
    float delta_t = find_delta_t(data_u, data_v, alpha, cell_spacing);

    //perparing vectors--------------------------------------------------------
    std::vector<std::vector<StreamSection>> streamsections(sub_domains.size()); // sub_domain > multiple streamsections
    std::vector<std::vector<StreamSeed>> to_send_streamseeds(world_size);   // destination rank > multiple streamseeds
    std::vector<std::vector<StreamSeed>> in_flight_streamseeds(world_size);  //must NOT be touched during a communication
    std::vector<StreamSection> finished_streamsections; //streamsections that have been terminated

    //main intregration loop--------------------------------------------------------

    for (int step = 0; step < max_steps; step++){
        //MPI receive streamseeds if any
        for(int rank = 0; rank < to_send_streamseeds.size(); rank++){
            if (rank == world_rank){continue;}
            int something_sent;
            MPI_Status status;
            MPI_Iprobe( //have we something to receive?
                rank,    //source
                MPI_ANY_TAG,
                MPI_COMM_WORLD,
                &something_sent,
                &status);
            if(something_sent){ //if we have something to receive
                int count;
                MPI_Get_count(&status, MPI_BYTE, &count);
                std::vector<StreamSeed> recv_seeds(count / sizeof(StreamSeed)); // receiving vector of the correct size
                MPI_Recv(
                    recv_seeds.data(),  //receive Bytes into the actual data of the vector
                    count,
                    MPI_BYTE,
                    rank,
                    MPI_ANY_TAG,
                    MPI_COMM_WORLD,
                    MPI_STATUS_IGNORE);

                for (int i = 0; i < recv_seeds.size(); i ++){
                    streamseeds[recv_seeds[i].subdomain].push_back(recv_seeds[i]);  //putting the seed in the right subdomain directly
                }
            }  
        }


        //Convert streamseeds to streamlines
        for(int i = 0; i < sub_domains.size(); i++){
            for(int j = 0; j < streamseeds[i].size(); j++){
                streamsections[i].push_back(StreamSection{streamseeds[i][j].id, streamseeds[i][j].section, {streamseeds[i][j].position}}); //adds streamseed as streamsection to the right domain
            }
        }
        streamseeds.assign(sub_domains.size(), {});


        //Advect streamlines
        for(int subd = 0; subd < sub_domains.size(); subd++){    //for each subdomain
            for(int strm = 0; strm < streamsections[subd].size();){    //for each streamsection in that subdomain
                //advancing with RK-4
                std::array<double,2> new_pos = Rugne_Kutta_4(streamsections[subd][strm].points.back()[0], streamsections[subd][strm].points.back()[1], streamsections[subd][strm].direction(), sub_domains[subd][0], sub_domains[subd][2], data_u[subd], data_v[subd], delta_t, cell_spacing);
                streamsections[subd][strm].points.push_back(new_pos);

                //deciding what to d with the particle (has left subdomain ?)
                std::array<ParticleState, 2> particlestate = check_domain(new_pos[0], new_pos[1], sub_domains[subd], x_cells, y_cells, cell_spacing);

                if(particlestate[0] != ParticleState::inside or particlestate[1] != ParticleState::inside){//if particle did not remain in its subdomain
                    if(particlestate[0] == ParticleState::terminate){ //the streamsection has hit a border, save it and remove it
                        finished_streamsections.push_back(std::move(streamsections[subd][strm])); // saving the streamsection
                    }else{  
                        auto [rank, subdomain] = get_rank_idx_cartesian_block(particlestate[0], particlestate[1], world_rank, subdivisions[0]);//the streamline has moved rank or subdomain
                        if(rank == world_rank){ // the streamline has moved subdomain
                            streamsections[subdomain].push_back(std::move((streamsections[subd][strm]))); //moving streamsection into its right subdomain
                        }else{ // the streamline has moved rank
                            //save the streamsection, make a new streamseed out of its end to send
                            StreamSeed to_send_streamseed = new_streamseed_from_section(streamsections[subd][strm], subdomain);
                            to_send_streamseeds[rank].push_back(to_send_streamseed);
                            finished_streamsections.push_back(std::move(streamsections[subd][strm]));
                        }
                    }
                    std::swap(streamsections[subd][strm], streamsections[subd].back());  //swapping it to the end for delete
                    streamsections[subd].pop_back();   //delete
                }else{
                    strm++; //incrementing the counter only when we haven't remove a streamsection so we go over all streamsecrtions.
                }
            }
        }

        //MPI sending streamseeds (non-blocking until next send)
        for(int rank = 0; rank < to_send_streamseeds.size(); rank++){
            if(to_send_streamseeds[rank].size() != 0 and rank != world_rank){  //only if we have something to send.
                int prev_received;
                MPI_Test(&requests[rank], &prev_received, MPI_STATUS_IGNORE); //check that receiver has received our PREVIOUS seeds (necessary safeguard)
                if (prev_received){
                    in_flight_streamseeds[rank] = to_send_streamseeds[rank]; // now we can modify in_flight_streamseeds[rank] without risk (only moment we can assume they are not)
                    to_send_streamseeds[rank] = {};
                    MPI_Isend(in_flight_streamseeds[rank].data(),   //send without waiting (non-blocking)
                            sizeof(StreamSeed) * in_flight_streamseeds[rank].size(), 
                            MPI_BYTE,       //Streamseeds sent as raw Bytes
                            rank,               //destination
                            0, 
                            MPI_COMM_WORLD, 
                            &requests[rank]);
                }   //else: continue, will be tried at the next loop
            }
        }
    }

    //collecting all the streamsections to rank 0
    int counts[world_size]; //count for each rank
    int count = finished_streamsections.size();
    MPI_Gather(&count,1,MPI_INT,counts,1,MPI_INT,0,MPI_COMM_WORLD);

    std::vector<StreamSection> all_streamsections; //collected streamsections of all ranks
    MPI_Gatherv(finished_streamsections.data(), count, MPI_BYTE, all_streamsections.data(), counts, 0, MPI_BYTE, 0, MPI_COMM_WORLD);






    //MPI finalize-------------------------
    MPI_Finalize();
}


