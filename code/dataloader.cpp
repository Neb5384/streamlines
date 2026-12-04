#include <vtkNew.h>
#include <vtkXMLImageDataReader.h>
#include <vtkImageData.h>
#include <vtkPointData.h>

#include <iostream>
#include <vector>
#include <array>



std::array<int, 2> get_data_dimensions(std::string filename){
    //get width and height of the vti grid
    //! the currently stored grids have more cells than faces (we only have faces between cells)

    vtkNew<vtkXMLImageDataReader> reader;
    reader->SetFileName(filename.c_str());
    reader->Update();

    vtkImageData* imageData = reader->GetOutput();

    int dims[3];
    imageData->GetDimensions(dims);
    
    return std::array<int, 2>{dims[0], dims[1]};
}



float get_max_data_value(std::string filename){
    //get the max value accross the datagrid

    float max = 0;
    
    vtkNew<vtkXMLImageDataReader> reader;
    reader->SetFileName(filename.c_str());
    reader->Update();

    vtkImageData* imageData = reader->GetOutput();

    const int* dims = imageData->GetDimensions();

    vtkPointData* pointData = imageData->GetPointData();
    const char* name = pointData->GetArrayName(0);
    pointData->SetActiveScalars(name);  //set the active scalar for easy access
    
    for (int y = 0; y < dims[1]; y++)
    {
        for (int x = 0; x < dims[0]; x++)
        {
        double* point =
            static_cast<double*>(imageData->GetScalarPointer(x, y, 0));
        if (std::abs(point[0]) > max){
            max = std::abs(point[0]);
        }
        }
    }

    return max;
}



std::vector<std::vector<double>> load_data(std::string filename, int left, int right, int bottom, int top){
    //load a specific subpart of the vti grid. the grid must be 2d. the left right bottom and up parts are included.

    std::vector<std::vector<double>> grid((right - left + 1), std::vector<double>((top - bottom + 1), 0));    //initialises a 2d vector to the right size
    
    vtkNew<vtkXMLImageDataReader> reader;
    reader->SetFileName(filename.c_str());

    reader->UpdateInformation();
    int extent[6] = { left, right, bottom, top, 0, 0 };
    reader->UpdatePiece(0, 1, 0, extent);   // update only the part we need to read

    vtkImageData* imageData = reader->GetOutput();

    vtkPointData* pointData = imageData->GetPointData();
    const char* name = pointData->GetArrayName(0);
    pointData->SetActiveScalars(name);  //set the active scalar for easy access
    
    for (int y = 0; y <= top - bottom; y++)
    {
        for (int x = 0; x <= right - left; x++)
        {
        double* point =
            static_cast<double*>(imageData->GetScalarPointer(x + left, y + bottom, 0));
        grid[x][y] = static_cast<float>(point[0]);
        }
    }

    return grid;
}


