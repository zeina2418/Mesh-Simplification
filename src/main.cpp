#include "polyscope/polyscope.h"
#include "polyscope/surface_mesh.h"
#include "obj_reader.h"
#include <stdexcept>


void callback() {

    ImGui::PushItemWidth(100);
    ImGuiIO &io = ImGui::GetIO();
    if (ImGui::Button("cool geometry process"))
    {


    }

}

// exercice 2
// helper function 
void computeBoundingBox(const std::vector<glm::vec3>& points,glm::vec3& bmin, glm::vec3& bmax){
    if(points.empty()){ return; }
    bmin = points[0];
    bmax = points[0];

    for (const auto& point : points){ // note : auto = automatically deduce var type
        bmin = glm::min(point, bmin);
        bmax = glm::max(point, bmax);
    }

}

glm::ivec3 getGridCoordinates(const glm::vec3& p, const glm::vec3& bmin, float cellSize){ // note : ivec3 is a vector of integers 
    if(cellSize <= 0.0f){ throw std::invalid_argument("cell size <= 0"); } // avoiding division by zero
    glm::vec3 gridCoordinates = (p - bmin)/cellSize;
    return glm::floor(gridCoordinates); // note : glm::floor c'est pour avoir la valeur entiere inferieure
}


int main(int argc, char **argv) {

    // Options
    polyscope::options::autocenterStructures = true;
    polyscope::view::windowWidth = 1024;
    polyscope::view::windowHeight = 1024;

    // Initialize polyscope
    polyscope::init();


    std::vector<glm::vec3> vertices;
    std::vector<std::vector<int>> faces;

    readOBJ("../data/mesh/bunny.obj", vertices, faces);
    auto mesh = polyscope::registerSurfaceMesh("input mesh", vertices, faces);

    // ex1 + ex2
    glm::vec3 bMin,bMax;
    computeBoundingBox(vertices, bMin, bMax);
    glm::vec3 dimension = bMax - bMin;

    //ex 1 
    printf("Verteces : %zu\nFaces : %zu\nBouding Box Dimensions: %fx%fx%f\n", vertices.size(), faces.size(), dimension[0], dimension[1], dimension[2]);
    mesh->resetTransform();

    // Add the callback
    polyscope::state::userCallback = callback;

    // Show the gui
    polyscope::show();

    return 0;
}
