#include "polyscope/polyscope.h"
#include "polyscope/surface_mesh.h"
#include "obj_reader.h"
#include <stdexcept>
#include <algorithm> // for max_element
#include "polyscope/point_cloud.h" // pour la visualisation des points simplifiés
#include <set>
#include <unordered_map>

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

// ex5 QEM helper functions
// compute the distance between plane and the world origine (0,0,0)
// computes the 4x4 matrix associated with each triangle
void computeDistancestoPlane(std::vector<glm::mat4>& kp, const std::vector<glm::vec3>& points, const std::vector<std::vector<int>>& triangles){
    std::vector<float> distances(triangles.size());
    int nbTriangles = triangles.size();
    kp.resize(triangles.size());
    for(int i = 0; i < nbTriangles; i ++){
        glm::vec3 u = points[triangles[i][1]] - points[triangles[i][0]];
        glm::vec3 v = points[triangles[i][2]] - points[triangles[i][0]];

        glm::vec3 n = glm::normalize(glm::cross(u,v));
        float dist = glm::dot(-n,  points[triangles[i][0]]);

        distances[i] = dist;
        glm::vec4 p(n[0],n[1],n[2],dist);
        kp[i] = glm::outerProduct(p, p); // this is equivalent to p* p.transpose
    }
}

// calcule de l'erreur quadratique moyen
void computingQEM(std::vector<glm::vec3>& simplifiedPoints, const std::vector<glm::mat4>& kp, const std::vector<int>& vertexClusters, const std::vector<std::vector<int>>& triangles, float cellSize){
    int nbClusters = simplifiedPoints.size();
    // calculating Q 
    std::vector<glm::mat4> Q(nbClusters, glm::mat4(0.0f));
    int len = triangles.size();
    for(int i = 0; i < len; i++){ // loop over the triangles
        int c0 = vertexClusters[triangles[i][0]];
        int c1 = vertexClusters[triangles[i][1]];
        int c2 = vertexClusters[triangles[i][2]];

        Q[c0] += kp[i];
        if(c1 != c0){ Q[c1] += kp[i]; }
        if(c2 != c0 && c1 != c2){ Q[c2] += kp[i];}
    }
    for(int i = 0; i < nbClusters; i++){
        // splitting the matrix
        glm::mat3 A(Q[i]); // 3x3 haut a gauche
        glm::vec3 b(Q[i][3]); // 3x1 colone droite

        // check inversibilité de A
        if (std::abs(glm::determinant(A)) > 1e-6f){ // if inversible
            // fixing outlaying point
            glm::vec3 vStar =  glm::inverse(A) * (-b);
            if(glm::distance(vStar, simplifiedPoints[i]) <= cellSize){
                simplifiedPoints[i] = vStar; 
            }
            
        }
    } 
}

void removeDegenerateTriangles(std::vector<std::vector<int>>& simplifiedTriangles, const std::vector<int>& vertexClusters, const std::vector<std::vector<int>>& triangles){
    int len = triangles.size();
    
    std::set<std::vector<int>> faceUnique;
    for(int i = 0; i < len; i ++){
        int c0 = vertexClusters[triangles[i][0]];
        int c1 = vertexClusters[triangles[i][1]];
        int c2 = vertexClusters[triangles[i][2]];

        if(c2 != c0 && c1 != c2 && c1 != c0){ 
            std::vector<int> sortedTri = {c0, c1, c2};
            std::sort(sortedTri.begin(), sortedTri.end());

            // .second is true only if sortedTri was NOT already in the set
            if (faceUnique.insert(sortedTri).second) {
                simplifiedTriangles.push_back({c0, c1, c2});
            }
        }
    }
}

std::vector<glm::vec3> vertices;
std::vector<std::vector<int>> faces;
std::vector<glm::mat4> kP;
glm::vec3 dimension;
int resolution = 20;

void callback() {
    ImGui::PushItemWidth(100);
    ImGui::SliderInt("Resolution", &resolution, 2, 128);

    if (ImGui::Button("Simplify")) {
        float cellSize = dimension[0] / static_cast<float>(resolution);

        std::vector<int> vertexCluster;
        createClusters(vertexCluster, vertices, cellSize);

        std::vector<glm::vec3> simplifiedPoints;
        computeRepresentatifsPoints(simplifiedPoints, vertices, vertexCluster);
        computingQEM(simplifiedPoints, kP, vertexCluster, faces, cellSize);

        std::vector<std::vector<int>> simplifiedTriangles;
        removeDegenerateTriangles(simplifiedTriangles, vertexCluster, faces);

        // Overwrites the existing mesh in Polyscope automatically
        polyscope::registerSurfaceMesh("simplified mesh", simplifiedPoints, simplifiedTriangles);

        float rhoV = 1.0f - (static_cast<float>(simplifiedPoints.size()) / vertices.size());
        float rhoF = 1.0f - (static_cast<float>(simplifiedTriangles.size()) / faces.size());
        printf("R=%d | V: %zu -> %zu (rhoV=%.3f) | F: %zu -> %zu (rhoF=%.3f)\n",
               resolution, vertices.size(), simplifiedPoints.size(), rhoV,
               faces.size(), simplifiedTriangles.size(), rhoF);
    }
}

int main(int argc, char **argv) {

    // Options
    polyscope::options::autocenterStructures = true;
    polyscope::view::windowWidth = 1024;
    polyscope::view::windowHeight = 1024;

    // Initialize polyscope
    polyscope::init();

    //std::vector<glm::vec3> vertices;
    //std::vector<std::vector<int>> faces;

    readOBJ("../data/mesh/bunny.obj", vertices, faces);
    auto mesh = polyscope::registerSurfaceMesh("input mesh", vertices, faces);

    // ex1 + ex2
    glm::vec3 bMin,bMax;
    computeBoundingBox(vertices, bMin, bMax);
    dimension = bMax - bMin;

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

    // ex5 QEM
    //std::vector<glm::mat4> kP;
    computeDistancestoPlane(kP, vertices, faces);

    computingQEM(simplifiedPoints, kP, vertexCluster, faces, dimension[0] / 20.0f);

    std::vector<std::vector<int>> simplifiedTriangles;
    removeDegenerateTriangles(simplifiedTriangles, vertexCluster, faces);

    polyscope::registerSurfaceMesh("simplified mesh", simplifiedPoints, simplifiedTriangles);

    polyscope::registerPointCloud("QEM centers", simplifiedPoints);


    mesh->resetTransform();

    // Add the callback
    polyscope::state::userCallback = callback;

    // Show the gui
    polyscope::show();

    return 0;
}
