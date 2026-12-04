#include <vtkNew.h>
#include <vtkXMLImageDataReader.h>
#include <vtkImageData.h>
#include <vtkPointData.h>
#include <vtkInformation.h>
#include <vtkStreamingDemandDrivenPipeline.h>

#include <iostream>
#include <vector>
#include <array>


std::array<int, 2> get_data_dimensions(std::string filename){
    //get width and height of the vti grid
    //! the currently stored grids have more cells than faces (we only have faces between cells)

    vtkNew<vtkXMLImageDataReader> reader;
    reader->SetFileName(filename.c_str());
    reader->UpdateInformation();

    vtkInformation* info = reader->GetOutputInformation(0);

    int extent[6];

    info->Get(vtkStreamingDemandDrivenPipeline::WHOLE_EXTENT(), extent);

    return std::array<int, 2>{extent[1] - extent[0] + 1, extent[3] - extent[2] + 1};
}

float get_data_spacing(std::string filename){
    //get spacing between the cells
    //I can't get it to work..

    vtkNew<vtkXMLImageDataReader> reader;
    reader->SetFileName(filename.c_str());
    reader->UpdateInformation();

    vtkInformation* info = reader->GetOutputInformation(0);

    double spacing[3];

    info->Get(vtkDataObject::SPACING(), spacing);

    return static_cast<float>(spacing[0]);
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



std::vector<std::vector<float>> load_data(std::string filename, int left, int right, int bottom, int top){
    //load a specific subpart of the vti grid. the grid must be 2d. the left right bottom and up parts are included.

    std::vector<std::vector<float>> grid((right - left + 1), std::vector<float>((top - bottom + 1), 0));    //initialises a 2d vector to the right size
    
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


