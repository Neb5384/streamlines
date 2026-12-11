#include <iostream>
#include <mpi.h>

#include "structs.h"

#include "decompose.cpp"
#include "seed.cpp"
#include "dataloader.cpp"
#include "integrate.cpp"
#include "flatten.cpp"
#include "reconstruct.cpp"
#include "save.cpp"



int main(int argc, char *argv []) {
    //get arguments-------------------------
    if (argc != 7){
        std::cerr << "Usage: mpirun -np <num_processes(int)> ./streamlines <re(Re20 / Re100 / Re5000)> <decomposition(cartesian)< <streamlines(int)> <run(int)> <overwrite(0/1)> <save_streamlines(0/1)>\n";
        return 1;
    }
    std::string re = argv[1];
    std::string decomposition = argv[2];
    int num_streamlines = atoi(argv[3]);
    int run = atoi(argv[4]);
    bool overwrite = atoi(argv[5]);
    bool save_streamlines = atoi(argv[6]);

    //vars----------------------------------
    std::string root_path = "../VonKarman/";
    std::string cell_path = "/cells.vti";
    std::string u_path = "/faces_x.vti";
    std::string v_path = "/faces_y.vti";

    std::string save_file = "../out/streamlines.curve";
    std::string metric_loads_file = "../out/loads.csv";
    std::string metric_transfers_file = "../out/transfers.csv";
    std::string metric_time_file = "../out/time.csv";


    float alpha = 0.4;  //max cell-relative advancement in a step
    int max_steps = 15000;

    int exclusion_ring = 1; //for each cell to have all its corresponding faces.
    int border = 1;
    int ghost_cells = 1;


    //MPI init----------------------------------
    MPI_Init(NULL, NULL);
    double metric_total_time_start = MPI_Wtime(); //calculated time starts now !!

    int world_size;
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    int world_rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);

    MPI_Request send_requests[world_size];       //initialising requests array to keep track of the sends we have done for streamseeds
    for(int i = 0; i < world_size; i++){send_requests[i] = MPI_REQUEST_NULL;};

    MPI_Request reduce_request = MPI_REQUEST_NULL;      //keep track of our reduce operation for termination

    bool global_work = true;    //is there any work left globally
    int global_work_todo = num_streamlines * 2; // * 2 because we advect in 2 directions.
    int global_work_done = 0;
    int local_work_done = 0;
    int in_flight_local_work_done; //do not touch during communication

    //metrics trackers-------------------------
    double metric_time_section; //reused to time sections
    float metric_total_time;
    float metric_load_time;
    float metric_integration_time;
    float metric_collection_time;
    float metric_reconstruction_time;
    float metric_saving_time;

    int metric_transfers = 0; // number of streamseeds sent to other ranks
    int metric_all_transfers; //total number of streamseeds sent between ranks.

    std::vector<int> metric_loads; // number of particles on this rank over time
    std::vector<int> metric_all_loads;   //loads on all ranks over time
    float metric_load_dt = 0.01; //each how much time do  we want to update the loads. this is important as a process can do a lot more steps than another in the same time.

    //general info getters----------------------
    std::array<int, 2> grid_dimensions = get_data_dimensions(root_path + re + cell_path);
    int x_cells = grid_dimensions[0] - 2 * exclusion_ring;
    int y_cells = grid_dimensions[1] - 2 * exclusion_ring;
    float cell_spacing = get_data_spacing(root_path + re + cell_path);

    //domain decomposing-----------------------
    std::array<int,2> subdivisions = best_cartesian_blcok_subdivision(world_size);
    std::vector<std::array<int,4>> sub_domains = decompose_cartesian_block(world_rank, subdivisions[0], subdivisions[1], x_cells, y_cells, border, ghost_cells);    

    //seeding----------------------------------
    std::vector<std::vector<StreamSeed>> streamseeds = per_process_seeding(sub_domains, world_rank, world_size, num_streamlines, border + ghost_cells, cell_spacing); //sub_domain > multiple streamseeds

    //data loading-----------------------------
    metric_time_section = MPI_Wtime();
    std::vector<std::vector<std::vector<float>>> data_u(sub_domains.size());    //sub_domain > grid data
    std::vector<std::vector<std::vector<float>>> data_v(sub_domains.size());    //sub_domain > grid data

    for(int i = 0; i < sub_domains.size(); i++){    //load data, block by block
        data_u[i] = load_data(root_path + re + u_path, sub_domains[i][0],  sub_domains[i][1] + 1,  sub_domains[i][2] + exclusion_ring, sub_domains[i][3] + exclusion_ring);   //   +1 on x axis to get last cell border
        data_v[i] = load_data(root_path + re + v_path, sub_domains[i][0] + exclusion_ring,  sub_domains[i][1] + exclusion_ring,  sub_domains[i][2], sub_domains[i][3] + 1);    //   same logic, other way around     
    };
    metric_load_time = MPI_Wtime() - metric_time_section;

    //getting delta t---------------------------
    float delta_t = find_delta_t(data_u, data_v, alpha, cell_spacing);

    //perparing vectors--------------------------------------------------------
    std::vector<std::vector<StreamSection>> streamsections(sub_domains.size()); // sub_domain > multiple streamsections
    std::vector<std::vector<StreamSeed>> to_send_streamseeds(world_size);   // destination rank > multiple streamseeds
    std::vector<std::vector<StreamSeed>> in_flight_streamseeds(world_size);  //must NOT be touched during a communication
    std::vector<StreamSection> finished_streamsections; //streamsections that have been terminated

    //setting clock----------------------------
    MPI_Barrier(MPI_COMM_WORLD); //so that load measurements are a little more aligned.
    double loadclock = MPI_Wtime();
    double metric_integration_time_start = MPI_Wtime();

    //main intregration loop--------------------------------------------------------------

    while (global_work){

        //MPI receive streamseeds if any----------------------------------------------------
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

        //Convert streamseeds to streamlines--------------------------------------------------
        for(int i = 0; i < sub_domains.size(); i++){
            for(int j = 0; j < streamseeds[i].size(); j++){
                streamsections[i].push_back(StreamSection{streamseeds[i][j].id, streamseeds[i][j].section, streamseeds[i][j].age, {streamseeds[i][j].position}}); //adds streamseed as streamsection to the right domain
            }
        }
        streamseeds.assign(sub_domains.size(), {});

        //Termination check---------------------------------------------------------------------
        bool local_work = false;
        for (int i = 0; i < streamsections.size(); i++){
            if (streamsections[i].size() != 0){
                local_work = true;
                break;
            }
        }
        if (not local_work){    //if we have no local work
            int prev_done;  
            MPI_Test(&reduce_request, &prev_done, MPI_STATUS_IGNORE); //has the previous reduce been done
            if (prev_done){
                if (global_work_done == global_work_todo){  //if we have done everything
                    global_work = false;    //no global work left
                }else{
                    in_flight_local_work_done = local_work_done; // only moment this is safe to modify
                    MPI_Iallreduce(&in_flight_local_work_done, &global_work_done, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD, &reduce_request);
                }
            }
        }

        //keep track of load---------------------------------------------------------
        if((MPI_Wtime() - loadclock) > metric_load_dt){ //have we passed dt time ("logging interval")
            metric_loads.push_back(0);
            for(int subd = 0; subd < sub_domains.size(); subd++){
                metric_loads.back() += streamsections[subd].size();
            }
            loadclock += metric_load_dt;   
        }

        //Advect streamlines--------------------------------------------------------------------
        for(int subd = 0; subd < sub_domains.size(); subd++){    //for each subdomain

            for(int strm = 0; strm < streamsections[subd].size();){    //for each streamsection in that subdomain
                //advancing with RK-4
                std::array<double,2> new_pos = Rugne_Kutta_4(streamsections[subd][strm].points.back()[0], streamsections[subd][strm].points.back()[1], streamsections[subd][strm].direction(), sub_domains[subd][0], sub_domains[subd][2], data_u[subd], data_v[subd], delta_t, cell_spacing);
                streamsections[subd][strm].points.push_back(new_pos);
                streamsections[subd][strm].age += 1;

                //terminating to old particles
                if (streamsections[subd][strm].age > max_steps){
                    finished_streamsections.push_back(std::move(streamsections[subd][strm])); // saving the streamsection
                    local_work_done += 1; //count streamline as finished only in this case.

                    std::swap(streamsections[subd][strm], streamsections[subd].back());  //swapping it to the end for delete
                    streamsections[subd].pop_back();   //delete
                }
                else {

                    //deciding what to d with the particle (has left subdomain ?)
                    std::array<ParticleState, 2> particlestate = check_domain(new_pos[0], new_pos[1], sub_domains[subd], x_cells, y_cells, cell_spacing);

                    if(particlestate[0] != ParticleState::inside or particlestate[1] != ParticleState::inside){//if particle did not remain in its subdomain
                        if(particlestate[0] == ParticleState::terminate){ //the streamsection has hit a border, save it and remove it
                            finished_streamsections.push_back(std::move(streamsections[subd][strm])); // saving the streamsection
                            local_work_done += 1; //count streamline as finished only in this case.
                        }else{  
                            auto [rank, subdomain] = get_rank_idx_cartesian_block(particlestate[0], particlestate[1], world_rank, subdivisions[0]);//the streamline has moved rank or subdomain
                            if(rank == world_rank){ // the streamline has moved subdomain
                                streamsections[subdomain].push_back(std::move((streamsections[subd][strm]))); //moving streamsection into its right subdomain
                            }else{ // the streamline has moved rank
                                //save the streamsection, make a new streamseed out of its end to send
                                StreamSeed to_send_streamseed = new_streamseed_from_section(streamsections[subd][strm], subdomain);
                                to_send_streamseeds[rank].push_back(to_send_streamseed);
                                finished_streamsections.push_back(std::move(streamsections[subd][strm]));
                                metric_transfers += 1;
                            }
                        }
                        std::swap(streamsections[subd][strm], streamsections[subd].back());  //swapping it to the end for delete
                        streamsections[subd].pop_back();   //delete
                    }else{
                        strm++; //incrementing the counter only when we haven't remove a streamsection so we go over all streamsecrtions.
                    }
                }
            }
        }

        //MPI sending streamseeds (non-blocking)-----------------------------------------------------------------
        for(int rank = 0; rank < to_send_streamseeds.size(); rank++){
            if(to_send_streamseeds[rank].size() != 0 and rank != world_rank){  //only if we have something to send.
                int prev_received;
                MPI_Test(&send_requests[rank], &prev_received, MPI_STATUS_IGNORE); //check that receiver has received our PREVIOUS seeds (necessary safeguard)
                if (prev_received){
                    in_flight_streamseeds[rank] = to_send_streamseeds[rank]; // now we can modify in_flight_streamseeds[rank] without risk (only moment we can assume they are not)
                    to_send_streamseeds[rank] = {};
                    MPI_Isend(in_flight_streamseeds[rank].data(),   //send without waiting (non-blocking)
                            sizeof(StreamSeed) * in_flight_streamseeds[rank].size(), 
                            MPI_BYTE,       //Streamseeds sent as raw Bytes
                            rank,               //destination
                            0, 
                            MPI_COMM_WORLD, 
                            &send_requests[rank]);
                }   //else: continue, will be tried at the next loop
            }
        }
    }
    metric_integration_time =  MPI_Wtime() - metric_integration_time_start;

    //collecting all the streamsections-------------------------------------------------------------------
    metric_time_section = MPI_Wtime();

    //first, flatten into metadata and points
    auto [metadata, flat_streamsections] = flatten_streamsections(finished_streamsections);    

    //then, get the counts and displacements for the metadata of each rank
    std::vector<int> meta_counts(world_size); 
    std::vector<int> meta_displacements(world_size); 
    int meta_count = metadata.size() * 3;
    int meta_size;  //size = length of the receiving vector

    MPI_Gather(&meta_count, 1, MPI_INT, meta_counts.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);

    if (world_rank == 0){   //calculate the displacements and the total vector size from the gathered counts
        int displacement = 0;
        for (int i = 0; i < world_size; i++){
            meta_displacements[i] = displacement;
            displacement += meta_counts[i];
        }
        meta_size = displacement / 3;
    }

    //load all the metadata
    std::vector<std::array<int,3>> all_metadata;
    if (world_rank == 0){
        all_metadata.resize(meta_size);
    }
    MPI_Gatherv(metadata.data(), meta_count, MPI_INT, all_metadata.data(), meta_counts.data(), meta_displacements.data(), MPI_INT, 0, MPI_COMM_WORLD);

    //get separate counts and displacements for the points of each rank
    std::vector<int> point_counts(world_size); 
    std::vector<int> point_displacements(world_size); 
    int point_count = flat_streamsections.size() * 2;
    int point_size; //size = length of the receiving vector

    MPI_Gather(&point_count,1,MPI_INT,point_counts.data(),1,MPI_INT,0,MPI_COMM_WORLD);

    if (world_rank == 0){
        int displacement = 0;
        for (int i = 0; i < world_size; i++){
            point_displacements[i] = displacement;
            displacement += point_counts[i];
        }
        point_size =  displacement / 2;
    }

    //load all the points
    std::vector<std::array<double,2>> all_flat_streamsections;
        if (world_rank == 0){
        all_flat_streamsections.resize(point_size);
    }
    MPI_Gatherv(flat_streamsections.data(), point_count, MPI_DOUBLE, all_flat_streamsections.data(), point_counts.data(), point_displacements.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);


    //unflattening, reconstructing, and saving streamlines as curv-----------------------
    if (world_rank == 0){
        std::vector<StreamSection> unflattened_streamsections = unflatten_streamsections(all_metadata, all_flat_streamsections);
        metric_collection_time = MPI_Wtime() - metric_time_section;
        metric_time_section = MPI_Wtime();
        std::vector<std::vector<std::array<double, 2>>> reconstructed_streamlines = reconstruct_lines_from_sections(unflattened_streamsections, num_streamlines);
        metric_reconstruction_time = MPI_Wtime() - metric_time_section;
        metric_time_section = MPI_Wtime();
        if(save_streamlines){save_to_curv(save_file, reconstructed_streamlines);}
        metric_saving_time = MPI_Wtime() - metric_time_section;
    }

    //collecting the metrics----------------------------------------------------------------------
    metric_total_time = MPI_Wtime() - metric_total_time_start;  //and total counted time stops now !

    MPI_Reduce(&metric_transfers, &metric_all_transfers, 1, MPI_INT, MPI_SUM, 0, MPI_COMM_WORLD); //sum on the transfers

    //because the loads are counted every dt time without a real synchronisation, the size of the vector can vary by 1.
    //the easiest solution is to just truncate to min loads size (load count would have been 0 anyway)
    int local_load_count = metric_loads.size();
    int load_count;
    MPI_Allreduce(&local_load_count, &load_count, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    
    metric_all_loads.resize(load_count * world_size);
    MPI_Gather(metric_loads.data(), load_count, MPI_INT, metric_all_loads.data(), load_count, MPI_INT, 0, MPI_COMM_WORLD);

    if (world_rank == 0){
        save_time(overwrite, world_size, num_streamlines, re, decomposition, run, metric_time_file, metric_total_time, metric_load_time, metric_integration_time, metric_collection_time, metric_reconstruction_time, metric_saving_time);
        save_transfers(overwrite, world_size, num_streamlines, re, decomposition, run, metric_transfers_file, metric_all_transfers);
        save_loads(overwrite, world_size, num_streamlines, re, decomposition, run, metric_loads_file, metric_all_loads, load_count);
    }


    

    //MPI finalize-------------------------
    MPI_Finalize();
}


