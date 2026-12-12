#include "structs.h"

#include <climits>


std::vector<std::vector<std::array<double, 2>>> reconstruct_lines_from_sections(std::vector<StreamSection>& streamsections, int num_streamlines){
    //sorts the streamsections and flattens it into streamlines. O(n) speed
    //destroys the streamsections array for the benefit of less copying

    std::vector<std::vector<std::array<double, 2>>> reconstructed_streamlines(num_streamlines);    //vector containing streamlines which are vectors containing (x,y)s

    std::vector<std::vector<StreamSection>> streamsections_by_lines(num_streamlines); //first, organise them all into their own streamline, and invert the ones done backward.
    for(int i = 0; i < streamsections.size(); i++){
        StreamSection& streamsection = streamsections[i];   //&: reference instead of copy
        if (streamsection.section < 0){
            std::reverse(streamsection.points.begin(), streamsection.points.end());
        }
        streamsections_by_lines[streamsection.id].push_back(std::move(streamsection)); //std::move: avoid copy (transfer ownership)
    }

    std::vector<std::vector<StreamSection>> ordered_streamsections_by_lines(num_streamlines);   //then, order them
    for(int i = 0; i < num_streamlines; i++){   //for each streamline
        int size = streamsections_by_lines[i].size();
        std::vector<StreamSection> ordered_streamsections(size);

        int min_section = INT_MAX;  //find the smallest section
        for (int j = 0; j < size; j++){ //for each section in a streamline
            if(min_section > streamsections_by_lines[i][j].section){
                min_section = streamsections_by_lines[i][j].section;
            }
        }

        for (int j = 0; j < size; j++){ //now we can access by indices
            StreamSection& streamsection = streamsections_by_lines[i][j];
            ordered_streamsections[streamsection.section - min_section] = std::move(streamsection);    //put them in, in the right order by section
        }

        ordered_streamsections_by_lines[i] = std::move(ordered_streamsections);
    }  

    for(int i = 0; i < num_streamlines; i++){
        if (ordered_streamsections_by_lines[i].empty()){continue;}  //if the streamline is empty (should not happen)

        size_t total = 1;   //compute streamline size to preallocate
        for (int j = 0; j < ordered_streamsections_by_lines[i].size(); j++){
            total += ordered_streamsections_by_lines[i][j].points.size() - 1; // -1 because points get remove on the ends.
        }
        reconstructed_streamlines[i].reserve(total);

        reconstructed_streamlines[i].push_back(ordered_streamsections_by_lines[i][0].points[0]);    //the very first point of a streamsection is pushed here as it will be ignored onn later stremsections to remove doubles.
        for (int j = 0; j < ordered_streamsections_by_lines[i].size(); j++){
            for (int k = 1; k < ordered_streamsections_by_lines[i][j].points.size(); k++){
                reconstructed_streamlines[i].push_back(ordered_streamsections_by_lines[i][j].points[k]);    //kind of like a flatten
            }
        }
    }

    return reconstructed_streamlines;
}