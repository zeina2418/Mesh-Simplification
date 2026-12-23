#include "polyscope/polyscope.h"
#include "polyscope/surface_mesh.h"
#include "obj_reader.h"
#include <stdexcept>
#include <algorithm> // for max_element
#include "polyscope/point_cloud.h" // pour la visualisation des points simplifiés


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


// ex3
//helper function
// on a besoin do transformer chaque coordonnee 3D de la grille en 1 index
// on va utiliser cette notion (x,y,z) -> (z*xMax*yMax) + (y*xMax) + x
int flatten(glm::ivec3 coordonnee_3d, int xMax, int yMax){
    int x = coordonnee_3d[0];
    int y = coordonnee_3d[1];
    int z = coordonnee_3d[2];
    return (z*xMax*yMax) + (y*xMax) + x;
}
// for each vertex belonging to the same grid coordinate they take the same index in the hashmap
void createClusters(std::vector<int>& vertexCluster, const std::vector<glm::vec3>& points, float cellSize){
    vertexCluster.resize(points.size());
    std::unordered_map<int, int> clusters; 
    glm::vec3 bmin;
    glm::vec3 bmax;
    computeBoundingBox(points, bmin , bmax);
    glm::ivec3 dim = getGridCoordinates(bmax, bmin, cellSize);

    int nextClusterId = 0;
    for(int i = 0; i < points.size(); i ++){
        glm::ivec3 c3d = getGridCoordinates(points[i], bmin, cellSize);
        int c = flatten(c3d, dim[0] + 1, dim[1] + 1);

        if(clusters.count(c) == 0){
            clusters[c] = nextClusterId;
            nextClusterId ++;
        }
        vertexCluster[i] = clusters[c];

    }

}

// ex4 helper function
// methode de la position moyenne
void computeRepresentatifsPoints(std::vector<glm::vec3>& newRepPoints, const std::vector<glm::vec3>& points, const std::vector<int>& vertexClusters){
    if(vertexClusters.empty() || points.empty()){ return; }
    auto numClusters = *std::max_element(vertexClusters.begin(), vertexClusters.end()) + 1;  // le nombre de cellules c l'index maximal dans vertexCluster

    auto nbPoints = points.size();
    newRepPoints.resize(numClusters);
    for(int i = 0; i < numClusters ; i++){
        glm::vec3 sum = glm::vec3(0,0,0);
        int elt = 0;
        for(int j = 0; j < nbPoints; j ++){
            if(vertexClusters[j] == i){
                sum += points[j];
                elt ++;
            }
        }
        if(elt == 0) { continue; }
        newRepPoints[i] = sum / (float)elt;
    }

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

    // ex3
    std::vector<int> vertexCluster;
    createClusters(vertexCluster, vertices, dimension[0] / 20.0f);
    mesh->addVertexScalarQuantity("clusterID", vertexCluster)->setEnabled(true);

    // ex4
    std::vector<glm::vec3> simplifiedPoints;
    computeRepresentatifsPoints(simplifiedPoints, vertices, vertexCluster);

    polyscope::registerPointCloud("cluster centers", simplifiedPoints);

    mesh->resetTransform();

    // Add the callback
    polyscope::state::userCallback = callback;

    // Show the gui
    polyscope::show();

    return 0;
}
