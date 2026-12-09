#include "structs.h"

#include <vector>
#include <tuple>

std::tuple<std::vector<std::array<int,3>>,std::vector<std::array<double,2>>> flatten_streamsections(const std::vector<StreamSection>& streamsections){
    //converts a vector of streamsections of multiple vectors of values, for sending with MPI.
    //the first vector is metadata: id, section, and size of each stremsection. the second vector is the positions of all streamsections, concatenated.

    std::vector<std::array<int,3>> metadata(streamsections.size());
    std::vector<std::array<double,2>> positions;

    for (int i = 0; i < streamsections.size(); i++){
        metadata[i] = {streamsections[i].id, streamsections[i].section, static_cast<int>(streamsections[i].points.size())}; //we don't care about age anymore 
        positions.insert(positions.end(),streamsections[i].points.begin(),streamsections[i].points.end());
    }
    return {metadata, positions};
}

std::vector<StreamSection> unflatten_streamsections(const std::vector<std::array<int,3>> metadata, const std::vector<std::array<double,2>>& flattened_streamsections){
    //reconverts multiple flattened streamsections and their metadata to a vector of streamsections
    std::vector<StreamSection> streamsections(metadata.size());

    int start_index = 0;
    int end_index;

    for (int i = 0; i < metadata.size(); i++){
        end_index = start_index + metadata[i][2];
        streamsections[i] = StreamSection{
            metadata[i][0],
            metadata[i][1],
            0,  //placeholder age
            std::vector<std::array<double,2>> (flattened_streamsections.begin() + start_index, flattened_streamsections.begin() + end_index)
        };
        start_index = end_index;
    };

    return streamsections;
}