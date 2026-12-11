#include <iostream>
#include <fstream>

void save_to_curv(std::string filename, const std::vector<std::vector<std::array<double, 2>>>& streamlines){
    //save array of streamlines to curv.

    std::string contents;

    for (int i = 0; i < streamlines.size(); i++){
        contents += "#streamline " + std::to_string(i) + "\n";

        for (int j = 0; j < streamlines[i].size(); j++){
            contents += std::to_string(streamlines[i][j][0]) + " " + std::to_string(streamlines[i][j][1]) + "\n";
        }
    }

    std::ofstream MyFile(filename);
    MyFile << contents;
    MyFile.close();
}

//the following save functions may save to much data for some, but i've taken the approach to save everything in doubt, and then filter on the csv later.
//there's virtually no cost to this and saves headaches.

void save_time(bool overwrite, int world_size, int streamlines, std::string re, std::string decomposition, int run, std::string filename, float total_time, float load_time, float integration_time, float collection_time, float reconstruction_time, float save_time){
    std::string contents;
    if (overwrite){ contents += "processes, streamlines, re, decomposition, run, total, load, integration, collection, reconstruction, saving \n"; }
    contents += std::to_string(world_size) + ", " + std::to_string(streamlines) + ", " + re + ", " + decomposition + ", " + std::to_string(run) + ", " + std::to_string(total_time) + ", "  + std::to_string(load_time) + ", " + std::to_string(integration_time) + ", "  + std::to_string(collection_time)+ ", "  + std::to_string(reconstruction_time)+ ", "  + std::to_string(save_time) + "\n";

    if (overwrite){
        std::ofstream MyFile(filename);
        MyFile << contents;
        MyFile.close();
    }else{
        std::ofstream MyFile(filename, std::ios::app);
        MyFile << contents;
        MyFile.close();
    }

}

void save_transfers(bool overwrite, int world_size, int streamlines, std::string re, std::string decomposition, int run, std::string filename, int transfers){
    std::string contents;

    if (overwrite){ contents += "processes, streamlines, re, decomposition, run, transfers \n"; }
    contents += std::to_string(world_size) + ", " + std::to_string(streamlines) + ", " + re + ", " + decomposition + ", " + std::to_string(run) + ", " + std::to_string(transfers) + "\n";

    if (overwrite){
        std::ofstream MyFile(filename);
        MyFile << contents;
        MyFile.close();
    }else{
        std::ofstream MyFile(filename, std::ios::app);
        MyFile << contents;
        MyFile.close();
    }
}

void save_loads(bool overwrite, int world_size, int streamlines, std::string re, std::string decomposition, int run, std::string filename, const std::vector<int>& loads, int load_count){
    std::string contents;
    
    if (overwrite){ contents += "processes, streamlines, re, decomposition, run, rank, loads \n"; }

    for (int i = 0; i < world_size; i++){
        contents += std::to_string(world_size) + ", "  + std::to_string(streamlines) + ", " + re + ", " + decomposition + ", " + std::to_string(run) + ", " + std::to_string(i) + ", (";
        for (int j = 0; j < load_count; j++){
            int idx = i * load_count + j;
            contents += std::to_string(loads[idx]) + ", ";
        }
        contents += ") \n";
    }

    if (overwrite){
        std::ofstream MyFile(filename);
        MyFile << contents;
        MyFile.close();
    }else{
        std::ofstream MyFile(filename, std::ios::app);
        MyFile << contents;
        MyFile.close();
    }
}