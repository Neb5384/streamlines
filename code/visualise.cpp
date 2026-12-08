#include <iostream>
#include <fstream>

void save_to_curv(std::string filename, const std::vector<std::vector<std::array<double, 2>>> streamlines){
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